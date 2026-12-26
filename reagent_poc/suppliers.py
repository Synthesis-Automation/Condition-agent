"""Prepare offline, exact-graph supplier leads and separate product proposals.

Run `python -m reagent_poc.suppliers ranked.json --output suppliers.json`.
The ranked JSON may be an array of registry IDs or rows with substance_id,
optionally under a rows key. --proposals accepts a products.1 catalog, alone
or alongside ranked inputs. Keep these exports local under the source terms.
"""

from __future__ import annotations

import argparse
from collections import Counter
from collections.abc import Iterable
from contextlib import ExitStack, closing
from dataclasses import asdict
from datetime import date
import hashlib
import json
from pathlib import Path
import sqlite3
from typing import Any
from urllib.parse import urlsplit

from rdkit import Chem, rdBase

from cas_tools.stock_check import StockSources, stock_identity
from cas_tools.stock_portfolio import StockPortfolio
from condition_registry import condition_registry_definition_versions, get_registry

from .graph_checks import graph_warning
from .products import PRODUCTS_PATH, load_products

SCHEMA_VERSION = "supplier_enrichment.v1"
_POLICY = "rdkit_map_free_canonical_isomeric_smiles"
_OFFER_FIELDS = (
    "supplier",
    "supplier_record_id",
    "source_collection",
    "snapshot_date",
    "region",
    "source_url",
    "terms_url",
    "availability_status",
    "stock_evidence",
)


def product_proposals(path: Path, *, current: Path = PRODUCTS_PATH) -> list[dict]:
    """Validate candidate listings and flag existing keys without changing either file."""
    known = {
        (e.product.supplier.casefold(), e.product.code) for e in load_products(current)
    }
    return [
        {
            "product": asdict(e.product),
            "substance_id": e.substance_id,
            "status": e.status,
            "collision": (e.product.supplier.casefold(), e.product.code) in known,
        }
        for e in load_products(path)
    ]


def _offer(record: dict[str, str]) -> dict[str, str]:
    """Export the source's record ID and dated claim, without route policy fields."""
    offer = {key: record[key] for key in _OFFER_FIELDS}
    if not all(value.strip() for value in offer.values()):
        raise ValueError("Missing supplier provenance")
    date.fromisoformat(offer["snapshot_date"])
    for key in ("source_url", "terms_url"):
        url = urlsplit(offer[key])
        if url.scheme not in ("http", "https") or not url.hostname:
            raise ValueError("Missing supplier source or terms URL")
    return offer


def _open_portfolio(
    stack: ExitStack,
    path: Path,
) -> tuple[StockPortfolio | None, dict[str, Any]]:
    """Identify the exact local supplier database without exporting local paths."""
    try:
        db = stack.enter_context(StockPortfolio(path))
        meta = db.metadata()
        if meta["identity_policy"] != _POLICY:
            raise ValueError("Unsupported supplier identity policy")
        # StockPortfolio can also aggregate private offers. Its public lookup
        # limits results before filtering, so reject mixed indexes up front.
        with closing(
            sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)
        ) as index:
            levels = {
                r[0]
                for r in index.execute("SELECT DISTINCT evidence_level FROM sources")
            }
        if not levels or not levels <= {
            "supplier_in_stock",
            "catalog_listed",
            "make_on_demand",
        }:
            raise ValueError("Expected supplier evidence only")
        digest = hashlib.sha256()
        with path.open("rb") as stream:
            for block in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(block)
        return db, {
            "status": "available",
            "sha256": digest.hexdigest(),
            "schema_version": meta["schema_version"],
            "identity_policy": meta["identity_policy"],
            "source_count": meta["source_count"],
        }
    except FileNotFoundError:
        return None, {"status": "missing_index"}
    except (OSError, sqlite3.Error, KeyError, ValueError):
        return None, {"status": "index_error"}


def _material(
    sid: str,
    db: StockPortfolio | None,
    index_status: str,
    provenance_limit: int,
) -> dict[str, Any]:
    registry = get_registry()
    substance = registry.resolve_id(sid).substance
    row: dict[str, Any] = {
        "substance_id": sid,
        "name": substance.canonical_name if substance else None,
        "cas": substance.cas if substance else None,
        "canonical_smiles": None,
        "match_scope": "substance_graph_only",
        "offers": [],
        "offer_count": 0,
        "truncated": False,
    }
    if not substance:
        return dict(row, status="unknown_id")
    if not substance.smiles:
        return dict(row, status="missing_graph")
    if graph_warning(sid, substance.smiles) == "DISPUTED_REGISTRY_GRAPH":
        return dict(row, status="disputed_graph")
    identity, reason = stock_identity(substance.smiles)
    if identity is None:
        return dict(row, status="invalid_graph", reason=reason)
    row["canonical_smiles"] = identity.canonical_smiles
    molecule = Chem.MolFromSmiles(identity.canonical_smiles)
    if molecule is None:
        return dict(row, status="invalid_graph")
    if Chem.GetFormalCharge(molecule):
        return dict(row, status="incomplete_graph", reason="net_charged_material")
    # One 2D structure may represent several distinct registry identities.
    by_graph = registry.resolve_identifier(
        identity.canonical_smiles, identifier_type="smiles"
    )
    if not by_graph.substance or by_graph.substance.substance_id != sid:
        return dict(row, status="ambiguous_graph", candidates=list(by_graph.candidates))
    if db is None:
        return dict(row, status=index_status)
    try:
        match = db.lookup(identity, provenance_limit=provenance_limit)
        if match is None:
            return dict(row, status="no_match")
        offers = [_offer(record) for record in match.source_records]
        if not offers or match.canonical_smiles != identity.canonical_smiles:
            raise ValueError("Unverified supplier match")
    except (OSError, sqlite3.Error, KeyError, ValueError):
        return dict(row, status="index_error")
    return dict(
        row,
        status="matched",
        offers=offers,
        offer_count=match.occurrence_count,
        truncated=match.occurrence_count > len(offers),
    )


def enrich_suppliers(
    substance_ids: Iterable[str],
    *,
    portfolio: Path | None = None,
    provenance_limit: int = 5,
) -> dict[str, Any]:
    """Preserve input order and repeats. Count each registry ID once in coverage.

    Only the supplier portfolio is read. A matched record is evidence about
    the indexed graph at the source date. Form, SKU and live stock remain open.
    """
    if isinstance(substance_ids, (str, bytes, dict, set, frozenset)):
        raise ValueError("Supply an ordered sequence of registry IDs")
    ids = list(substance_ids)
    if any(
        not isinstance(sid, str) or not sid.strip() or sid != sid.strip() for sid in ids
    ):
        raise ValueError("Expected a nonempty registry ID for each row")
    if type(provenance_limit) is not int or provenance_limit < 1:
        raise ValueError("provenance_limit must be a positive integer")
    path = (
        Path(portfolio) if portfolio is not None else StockSources.configured().supplier
    )
    with ExitStack() as stack:
        db, meta = _open_portfolio(stack, path)
        distinct = {
            sid: _material(sid, db, meta["status"], provenance_limit)
            for sid in dict.fromkeys(ids)
        }
    counts = Counter(item["status"] for item in distinct.values())
    return {
        "schema_version": SCHEMA_VERSION,
        "registry_version": condition_registry_definition_versions()[
            "substances.v2.jsonl"
        ],
        "rdkit_version": rdBase.rdkitVersion,
        "portfolio": meta,
        "provenance_limit": provenance_limit,
        "rows": [dict(rank=i, **distinct[sid]) for i, sid in enumerate(ids, 1)],
        "summary": {
            "input_rows": len(ids),
            "distinct_ids": len(distinct),
            "matched_ids": counts["matched"],
            "status_counts": dict(sorted(counts.items())),
        },
    }


def _read_ids(path: Path) -> list[str]:
    data = json.loads(path.read_text(encoding="utf-8-sig"))
    rows = data.get("rows") if isinstance(data, dict) else data
    if not isinstance(rows, list):
        raise ValueError("Expected an array of registry IDs or ranked rows")
    return [row.get("substance_id") if isinstance(row, dict) else row for row in rows]


def main() -> None:
    """Write a deterministic JSON review input without modifying the source snapshots."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ranked", type=Path, nargs="?")
    parser.add_argument("--portfolio", type=Path)
    parser.add_argument("--provenance-limit", type=int, default=5)
    parser.add_argument("--proposals", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not args.ranked and not args.proposals:
        parser.error("Provide ranked IDs, a proposed catalog, or both")
    try:
        report: dict[str, Any] = {"schema_version": SCHEMA_VERSION}
        if args.ranked:
            report = enrich_suppliers(
                _read_ids(args.ranked),
                portfolio=args.portfolio,
                provenance_limit=args.provenance_limit,
            )
        if args.proposals:
            report["proposals"] = product_proposals(args.proposals)
        args.output.parent.mkdir(exist_ok=True, parents=True)
        with args.output.open("x", encoding="utf-8", newline="\n") as out:
            json.dump(report, out, sort_keys=True, indent=2, ensure_ascii=False)
            out.write("\n")
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
