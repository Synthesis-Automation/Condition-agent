"""Extract raw material demand from Roche wells and local precedent snapshots.

Run `python -m reagent_poc.demand` to rebuild the local review artifact. Scan
every observation once and retain every group unless a preview limit is given.
Claims remain grouped, typed and unnormalized. Source roles
are descriptive only. Counts do not establish an identity or a dosing quantity.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from collections.abc import Callable
from contextlib import closing
from dataclasses import dataclass, field
import json
from pathlib import Path
import sqlite3
import sys
from tempfile import NamedTemporaryFile
from typing import Any
import zlib

try:
    from orjson import loads
except ImportError:
    from json import loads

from .audit import FIELDS
from .library import ROCHE_SCOPE, source_marker
from .salt_demand import IonContexts
from .source import DEFAULT_SOURCE, SOURCE_SHA256, read_source


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "precedent_poc" / "data"
SCOPES = ("full", "expanded-conditions", "patent-routes")
OUTPUT = ROOT / "results/ai_native/reagent_v02/demand.json"
DEFAULT_LIMIT = None
Claims = tuple[tuple[str, str], ...]
Key = tuple[str, str, Claims]
Progress = Callable[[str], None]
ObservationVisitor = Callable[[str, tuple[str, str], frozenset[Key]], None]


@dataclass(slots=True)
class _Counts:
    mentions: int = 0
    occurrences: int = 0
    records: set[int] = field(default_factory=set)
    parents: set[int] = field(default_factory=set)
    examples: list[str] = field(default_factory=list)


class _Demand:
    """Keep distinct counts using integer keys, never storing complete source rows."""

    def __init__(
        self, scope: str, sha256: str, visit: ObservationVisitor | None = None,
    ) -> None:
        self.scope = scope
        self.sha256 = sha256
        self.visit = visit
        self.groups: dict[Key, _Counts] = {}
        self.records: dict[tuple[str, str], int] = {}
        self.parents: dict[tuple[str, str, str], int] = {}
        self.excluded: Counter[str] = Counter()
        self.corpora: Counter[str] = Counter()
        self.parent_basis: Counter[str] = Counter()
        self.scanned = 0

    def observe(
        self,
        corpus: str,
        record: str,
        basis: str,
        parent: str,
        ref: str,
        mentions: list[tuple[str, Claims]],
    ) -> None:
        record_no = self.records.setdefault((corpus, record), len(self.records))
        parent_no = self.parents.setdefault((corpus, basis, parent), len(self.parents))
        self.corpora[corpus] += 1
        self.parent_basis[basis] += 1
        observed: set[Key] = set()
        for role, claims in mentions:
            key = (corpus, role, claims)
            counts = self.groups.get(key)
            if counts is None:
                counts = self.groups[key] = _Counts()
            counts.mentions += 1
            if key in observed:
                continue
            observed.add(key)
            counts.occurrences += 1
            counts.records.add(record_no)
            if len(counts.examples) < 2 and parent_no not in counts.parents:
                counts.examples.append(ref)
            counts.parents.add(parent_no)
        if self.visit is not None:
            self.visit(corpus, (basis, parent), frozenset(observed))

    def export(self, limit: int | None) -> tuple[dict, list[dict]]:
        ordered = sorted(
            self.groups.items(),
            key=lambda item: (-item[1].occurrences, -len(item[1].parents), item[0]),
        )
        rows = [
            {
                "scope": self.scope,
                "corpus": corpus,
                "role": role,
                "identifiers": [
                    {"identifier_type": kind, "value": value} for kind, value in claims
                ],
                "occurrences": group.occurrences,
                "mentions": group.mentions,
                "records": len(group.records),
                "parents": len(group.parents),
                "examples": group.examples,
            }
            for (corpus, role, claims), group in ordered[:limit]
        ]
        return {
            "sha256": self.sha256,
            "scanned": self.scanned,
            "observations": sum(self.corpora.values()),
            "corpora": dict(self.corpora),
            "records": len(self.records),
            "parents": len(self.parents),
            "parent_basis": dict(self.parent_basis),
            "excluded": dict(self.excluded),
            "mentions": sum(c.mentions for c in self.groups.values()),
            "occurrences": sum(c.occurrences for c in self.groups.values()),
            "groups": len(ordered),
            "returned_groups": len(rows),
            "returned_occurrences": sum(row["occurrences"] for row in rows),
        }, rows


def _roche(
    path: Path, *, visit: ObservationVisitor | None = None,
) -> tuple[dict, list[dict]]:
    source = read_source(path)
    demand = _Demand(ROCHE_SCOPE, SOURCE_SHA256, visit)
    pairs: dict[str, Counter[str]] = defaultdict(Counter)
    columns = ("ELN_ID", "PLATENUMBER", "Coordinate", *FIELDS)
    for batch in source.select(columns).to_batches(max_chunksize=4096):
        for row in batch.to_pylist():
            demand.scanned += 1
            parent = row["ELN_ID"]
            ref = f"{parent}:{row['PLATENUMBER']}:{row['Coordinate']}"
            if not parent or (ROCHE_SCOPE, ref) in demand.records:
                raise ValueError(f"Missing ELN or duplicate Roche well {ref}")
            ligand, catalyst = row["Ligand"] or "", row["Catalyst"] or ""
            if not source_marker(ROCHE_SCOPE, ligand) and not source_marker(
                ROCHE_SCOPE, catalyst
            ):
                pairs[ligand][catalyst] += 1
            mentions = []
            for role in FIELDS:
                name = row[role] or ""
                marker = source_marker(ROCHE_SCOPE, name)
                if marker:
                    demand.excluded[marker if name.strip() else "empty"] += 1
                else:
                    mentions.append((role, (("name", name),)))
            demand.observe(ROCHE_SCOPE, ref, "ELN_ID", parent, ref, mentions)
    stats, rows = demand.export(None)
    for entry in rows:
        if entry["role"] == "Ligand":
            label = entry["identifiers"][0]["value"]
            entry["co_reported_catalysts"] = dict(sorted(pairs[label].items()))
    return stats, rows


def _parent(source: dict, record: str) -> tuple[str, str]:
    groups = source.get("source_groups") or {}
    for key in ("patent_id", "notebook_id", "route_id"):
        if groups.get(key):
            return key, groups[key]
    if source.get("reference"):
        return "reference", source["reference"]
    return "source_record_id", record


def _claims(component: dict) -> Claims:
    # Do not split salts, merge names, or discard unrecognized identifier types.
    return tuple(
        sorted(
            {
                (item["identifier_type"], item["value"])
                for item in component["identifiers"]
                if item.get("value") and item["value"].strip()
            }
        )
    )


def _snapshot(
    path: Path,
    scope: str,
    limit: int | None,
    seen: set[str],
    progress: Progress | None,
    contexts: IonContexts | None = None,
    *,
    visit: ObservationVisitor | None = None,
) -> tuple[dict, list[dict]]:
    with closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)) as db:
        db.execute("PRAGMA query_only=ON")
        db.execute("BEGIN")
        metadata = dict(db.execute("SELECT key, value FROM metadata"))
        if metadata["schema"] != "precedent_poc.v1":
            raise ValueError(f"Unsupported precedent schema for {scope}")
        expected = int(metadata["rows"])
        demand = _Demand(scope, metadata["sample_sha256"], visit)
        # Ingredient indexes flatten sibling claims or lose types. Read only the
        # compressed original rows, in primary-key order, without loading graphs.
        for (payload,) in db.execute("SELECT payload FROM originals ORDER BY n"):
            demand.scanned += 1
            if progress and demand.scanned % 100000 == 0:
                progress(f"{scope} {demand.scanned:,}/{expected:,}")
            row = loads(zlib.decompress(payload))
            if row["schema_version"] != "source_observation.v1":
                raise ValueError(f"Unsupported observation schema in {scope}")
            ref = row["observation_id"]
            if ref in seen:
                demand.excluded["duplicate_observation"] += 1
                continue
            # The final database enforces unique observation IDs itself.
            if scope != SCOPES[-1]:
                seen.add(ref)
            if contexts is not None:
                contexts.observe(scope, row)
            source = row["source"]
            record = source.get("source_record_id") or ref
            basis, parent = _parent(source, record)
            mentions = []
            for component in row["conditions"]["components"]:
                claims = _claims(component)
                if not claims:
                    demand.excluded["empty_component"] += 1
                    continue
                mentions.append((component.get("source_role_hint") or "", claims))
            demand.observe(source["corpus_id"], record, basis, parent, ref, mentions)
        if demand.scanned != expected:
            raise ValueError(
                f"Expected {expected} observations in {scope}, got {demand.scanned}"
            )
    return demand.export(limit)


def build_demand(
    *,
    limit: int | None = DEFAULT_LIMIT,
    data: Path = DATA,
    roche: Path = DEFAULT_SOURCE,
    progress: Progress | None = None,
) -> dict[str, Any]:
    """Build deterministic demand groups, preferring earlier snapshots on exact overlap."""
    if limit is not None and limit < 1:
        raise ValueError("Use a positive per-snapshot limit")
    stats, rows = _roche(roche)
    sources = {ROCHE_SCOPE: stats}
    contexts = IonContexts()
    seen: set[str] = set()
    for scope in SCOPES:
        stats, groups = _snapshot(
            data / scope / "precedents.sqlite", scope, limit, seen, progress, contexts
        )
        sources[scope] = stats
        rows.extend(groups)
        if progress:
            progress(f"{scope} complete: {stats['occurrences']:,} occurrences")
    return {
        "schema_version": "reagent_demand.v1",
        "limit_per_source": limit,
        "roche_fields": list(FIELDS),
        "method": {
            "unit": "One observation per corpus, source role and exact set of typed claims. Mentions include repeats.",
            "coverage": (
                "All Roche and precedent groups."
                if limit is None
                else "All Roche groups. Top precedent groups by occurrences, then parents, then lexical key."
            ),
            "overlap": "Keep the first occurrence of an observation ID across full, expanded-conditions and patent-routes. Other cross-corpus overlap may remain.",
            "parents": "ELN, patent, notebook, route, citation or source record. These are provenance groups, not independent experiments.",
            "examples": "Up to two distinct parents, in source order. Roche ELN:plate:coordinate or exact observation ID.",
        },
        "sources": sources,
        "ion_contexts": contexts.export(sources),
        "rows": rows,
    }


def main() -> None:
    """Rebuild the local artifact and print source totals."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=DEFAULT_LIMIT,
                        help="Preview only the busiest N groups per precedent snapshot. Default: all.")
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    if args.output.suffix.lower() != ".json":
        parser.error("Choose a JSON output path")
    result = build_demand(
        limit=args.limit, progress=lambda s: print(s, file=sys.stderr, flush=True)
    )
    args.output.parent.mkdir(exist_ok=True, parents=True)
    with NamedTemporaryFile(
        dir=args.output.parent, suffix=".tmp", delete=False, mode="w", encoding="utf-8"
    ) as stream:
        temp = Path(stream.name)
        json.dump(result, stream, ensure_ascii=False, sort_keys=True, allow_nan=False)
    temp.replace(args.output)
    print(json.dumps(result["sources"], indent=2))


if __name__ == "__main__":
    main()
