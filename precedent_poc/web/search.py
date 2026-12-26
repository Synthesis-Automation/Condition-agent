"""Small, read-only browser queries over an open precedent pilot snapshot."""

from __future__ import annotations

import csv
from dataclasses import asdict
from functools import lru_cache
import json
from pathlib import Path
import re
import sqlite3
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

from reactive_taxonomy.chemistry.reaction_smiles import split_reaction_fields

from .. import Database, Observation, Selection, checks
from ..checks.retention import site_query
from ..checks.site_access import _smarts
from ..checks.site_check import _questions
from ..database import _SHORT_REF, components
from ..graphs import DATA
from ..sites import _SiteQuery

_TITLES = {
    "C35": "Piperidine + aryl iodide",
    "C36": "2-Piperidone + aryl iodide",
    "C33": "Indoline + aryl bromide",
    "C34": "Oxindole + aryl bromide",
    "C37": "Pyrrolidine + 6-chloronicotinamide",
    "C38": "2-Pyrrolidone + 6-chloronicotinamide",
    "S13": "1-Bromo-3-iodobenzene",
    "S14": "5-Bromopyridin-2-amine",
    "S15": "2-Chloroanisole",
    "A11": "Mono-Boc-piperazine",
    "A12": "Ethanolamine",
    "A13": "4-Cyanoaniline",
}
_FAMILIES = {"C": "C–N coupling", "S": "Suzuki coupling", "A": "Amide formation"}
_Side = Literal["reactant", "product"]
_CITATION = re.compile(r"(?<!expanded:)(?<!patents:)\b" + _SHORT_REF.pattern + r"\b")


def library_paths() -> dict[str, Path]:
    """Only these published files may be added to a turn by the server."""
    return {
        "expanded": DATA / "expanded-conditions" / "precedents.sqlite",
        "patents": DATA / "patent-routes" / "precedents.sqlite",
    }


class Search(BaseModel):
    """Intersect supplied filters and return a bounded page in snapshot order."""

    model_config = ConfigDict(
        extra="forbid", strict=True, str_strip_whitespace=True, str_max_length=12_000
    )

    site: str | None = None
    formed_bond: str | None = None
    broken_bond: str | None = None
    reactant: str | None = None
    product: str | None = None
    ingredient: str | None = None
    substructure: str | None = None
    side: _Side = "reactant"
    reference: str | None = None
    single_stage: bool = False
    offset: int = Field(default=0, ge=0)
    limit: int = Field(default=8, ge=1, le=20)


def choose_path() -> Path:
    """Prefer the full literature library, then the 100k and mixed samples."""
    for folder in ("full", "scale"):
        path = DATA / folder / "precedents.sqlite"
        if path.is_file():
            return path
    return DATA / "precedents.sqlite"


@lru_cache(maxsize=1)
def _examples() -> list[dict]:
    # Use retention.panel's query builders without revalidating all earlier studies.
    items = {}
    for name in ("retention_cn.json", "retention_other.json"):
        data = json.loads(Path(checks.__file__).with_name(name).read_bytes())
        for q in _questions(data):
            case = data["cases"][q.key]
            controlled, _ = site_query(q, case["reaction"])
            items[q.key] = {
                "id": q.key,
                "title": _TITLES[q.key],
                "family": _FAMILIES[q.key[0]],
                "description": case["description"],
                "smiles": case["reaction"],
                "site": controlled,
                "broad": _smarts(q),
                "formed_bond": q.bond,
            }
    return [items[key] for key in _TITLES]


def examples() -> list[dict]:
    """Return editable copies of the twelve hypothetical targets and site queries."""
    return [dict(item) for item in _examples()]


def product_examples() -> list[dict[str, str]]:
    """Offer the original study structures if the optional example panel is present."""
    root = Path(__file__).resolve().parents[2]
    panel = root / "examples" / "retro_target_list_20261218" / "targets.csv"
    if not panel.is_file():
        return []
    with panel.open(encoding="utf-8-sig", newline="") as stream:
        return [
            {key: row[key] for key in ("id", "scaffold", "smiles")}
            for row in csv.DictReader(stream)
        ]


@lru_cache(maxsize=8)
def _select(
    db: Database,
    single_stage: bool,
    side: _Side,
    site: str | None,
    substructure: str | None,
    **filters: str,
) -> Selection:
    # The open Database instance is part of the key. Pages share ordered row IDs.
    if single_stage:
        rows = _select(db, False, side, site, substructure, **filters)
        return rows.filter(lambda row: row.stage_count == 1)
    rows = db.reactions(**filters)
    if substructure:
        rows = rows & db.substructure(substructure, side=side)
    if site:
        rows = rows.at_site(site)
    return rows


def clear_cache() -> None:
    """Release cached selections when closing the browser's database."""
    _select.cache_clear()


def matching_refs(db: Database, smiles: str) -> list[str]:
    """Return up to five resolved records matching both complete molecular sides.

    Compare stereo-aware component multisets independently of atom labels,
    input order and the optional agents field. This says nothing about whether
    the recorded conditions are complete, distinct or suitable.
    """
    fields = split_reaction_fields(smiles)
    if len(fields) != 3:
        return []
    reactants, products = components(fields[0]), components(fields[2])
    if not reactants or not products:
        return []
    refs = []
    for row in db.reactions(product=products[0]):
        recorded = split_reaction_fields(row.reaction_smiles)
        if (
            row.graph_status == "resolved"
            and len(recorded) == 3
            and components(recorded[2]) == products
            and components(recorded[0]) == reactants
        ):
            refs.append(row.ref)
            if len(refs) == 5:
                break
    return refs


def has_active_citations(text: str) -> bool:
    """Only unqualified references require a lookup on the active database."""
    return bool(_CITATION.search(text))


def citations(db: Database, text: str) -> dict:
    """Keep distinct identities, expanding only the first 20 for inline display."""
    refs = list(dict.fromkeys(match[0] for match in _CITATION.finditer(text)))
    sources = {}
    for ref in refs[:5000]:
        try:
            row = db.get(ref)
        except (KeyError, ValueError):
            continue
        if row.ref == ref:
            source = {"ref": ref, "id": row.observation_id}
            if len(sources) < 20:
                source.update(reference=row.reference, stages=row.stage_count)
            sources[ref] = source
    return {"sources": sources, "unresolved": len(refs) - len(sources)}


def _row(row: Observation, raw: dict) -> dict:
    evidence = row.conditions
    labels = raw["reaction"].get("source_labels") or {}
    fields = raw.get("raw_fields") or {}
    return {
        "ref": evidence.ref,
        "id": row.observation_id,
        "smiles": row.reaction_smiles,
        # Labels and ingredients correspond to the nonempty identifier groups.
        "ids": [list(group) for group in evidence.ids],
        "labels": list(row.ingredient_names),
        "ingredients": list(row.ingredients),
        "reference": row.reference,
        "title": fields.get("title") or labels.get("title") or "",
        "citation": evidence.citation,
        "stages": evidence.stages,
        "warnings": list(evidence.warnings),
        "source": row.source,
        "status": row.graph_status,
    }


def _filters(query: Search) -> dict[str, str]:
    fields = query.model_dump(
        exclude={"single_stage", "side", "offset", "limit", "site", "substructure"}
    )
    return {name: value for name, value in fields.items() if value}


def python_query(path: Path, query: Search) -> str:
    """Render a copyable, non-executing example over the same read-only selection."""
    root = Path(__file__).resolve().parents[2]
    path = path.resolve()
    display = path.relative_to(root) if path.is_relative_to(root) else path
    params = ", ".join(f"{key}={value!r}" for key, value in _filters(query).items())
    code = [
        "from precedent_poc import Database",
        "",
        f"with Database({display.as_posix()!r}) as db:",
        f"    hits = db.reactions({params})",
    ]
    if query.substructure:
        code.append(
            f"    hits = hits & db.substructure({query.substructure!r}, side={query.side!r})"
        )
    if query.single_stage:
        code.append("    hits = hits.filter(lambda row: row.stage_count == 1)")
    if query.site:
        code.extend(
            [
                f"    site = {query.site!r}",
                "    # Optional: print(hits.site_coverage(site))",
                "    # Optional: print(next(hits.site_matches(site), None))",
                "    hits = hits.at_site(site)",
            ]
        )
    code.extend(
        [
            "    print(len(hits))",
            f"    for row in hits[{query.offset}:{query.offset + query.limit}]:",
            "        print(row.conditions)",
            "        # Optional: print(row.ingredient_names)",
            "        # Optional: print(row.conditions.context)",
        ]
    )
    return "\n".join(code)


def search(db: Database, query: Search) -> dict:
    """Return the full hit count and one page of unranked observations."""
    filters = _filters(query)
    if not (filters or query.site or query.substructure or query.single_stage):
        raise ValueError("Provide at least one search filter.")
    rows = _select(
        db, query.single_stage, query.side, query.site, query.substructure, **filters
    )
    page = rows[query.offset : query.offset + query.limit]
    return {"total": len(rows), "rows": [_row(row, row.raw) for row in page]}


def coverage(db: Database, query: Search) -> dict[str, int]:
    """Audit the full selection after every other filter, ignoring pagination."""
    if not query.site:
        raise ValueError("Provide a site query to inspect coverage.")
    filters = _filters(query)
    # Reuse the cached search result. Both selections include all other filters.
    matched = _select(
        db, query.single_stage, query.side, query.site, query.substructure, **filters
    )
    rows = _select(
        db, query.single_stage, query.side, None, query.substructure, **filters
    )
    audit = rows._partition_sites(matched)
    return {
        "total": audit.total,
        "matched": len(audit.matched),
        "unmatched": len(audit.unmatched),
        "unresolved": len(audit.unresolved),
        "out_of_scope": len(audit.out_of_scope),
    }


def _bonds(row: Observation, site: str) -> list[dict]:
    """Show each physical bond once, even for symmetric query orientations."""
    bonds = []
    seen = set()
    copies = {
        c.component_index
        for c in row.graph.reactants
        if c.inferred_copy_of_component_index is not None
    }
    for match in row._site_matches(_SiteQuery.parse(site)):
        key = frozenset(match.product_atoms)
        if key in seen:
            continue
        seen.add(key)
        bonds.append(
            {
                "reactants": [
                    (a.element, a.component_index, a.atom_index)
                    for a in match.reactant_atoms
                ],
                "products": [
                    (a.element, a.component_index, a.atom_index)
                    for a in match.product_atoms
                ],
                "inferred_inputs": [
                    a.component_index
                    for a in match.reactant_atoms
                    if a.component_index in copies
                ],
                "evidence": match.edit.evidence,
            }
        )
    return bonds


@lru_cache(maxsize=2)
def _salt_store(home: Path | None):
    from reagent_poc.enrich import HOME, CatalogStore

    return CatalogStore(home or HOME)


def _salt_evidence(raw: dict, home: Path | None) -> dict:
    if raw["source"].get("adapter_id") != "higher_level_route_source.v1":
        return {}
    try:
        from reagent_poc.salts import assess_observation

        board = _salt_store(home).current()
        context = board.salt_context(raw) if board else assess_observation(raw)
    except (ImportError, KeyError, OSError, ValueError, sqlite3.Error):
        # A stale optional catalog cannot remove an original observation.
        return {}
    return {"salt_context": asdict(context)} if context else {}


def record(
    db: Database, ref: str, site: str | None = None, *, review_home: Path | None = None
) -> dict:
    """Fetch one verified observation with its reported evidence and caveats."""
    row = db.get(ref)
    raw = row.raw
    fields = raw.get("raw_fields") or {}
    conditions = raw["conditions"]
    return {
        **_row(row, raw),
        **_salt_evidence(raw, review_home),
        **({"bonds": _bonds(row, site)} if site else {}),
        "identifiers": [
            {
                **identifier,
                "component_key": component.get("component_key", ""),
                "source_role_hint": component.get("source_role_hint"),
            }
            for component in conditions["components"]
            for identifier in component["identifiers"]
        ],
        "annotations": {
            key: str(fields[key])
            for key in ("catalyst_amd", "reagent_amd", "solvent_amd")
            if fields.get(key)
        },
        "notes": fields.get("notes") or "",
        "procedure": conditions.get("procedure_text")
        or fields.get("experimental_procedure")
        or "",
        "outcomes": raw.get("outcomes", []),
        "graph_warnings": list(row.graph.warnings),
        "ingestion_status": row.ingestion_status,
        "source_record_id": raw["source"].get("source_record_id", ""),
    }
