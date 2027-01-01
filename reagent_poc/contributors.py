"""Audit material graphs on the reactant side, independent of condition coverage.

A retained endpoint means a component contributes an atom in the recorded
graph. It does not establish a function, formulation, or additional charge.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from contextlib import ExitStack
from dataclasses import asdict, dataclass
import json
from pathlib import Path
from typing import Iterator

from rdkit import Chem, rdBase

from condition_registry import get_registry
from condition_registry.loader import load_role_definitions
from condition_registry.models import Substance
from precedent_poc import Database, Observation
from precedent_poc.database import components
from reactive_taxonomy.reaction_models import ReactionAtomReference

from .demand import DATA, _parent
from .pipeline import digest
from .reaction_index import SCOPES, Assignments, _assignments, _manifest, _reported_inputs
from .workbench import ReviewBoard

PANEL = Path(__file__).with_name("contributors.v1.json")
SCHEMA = "reagent_contributors.v1"
_MISSING = "no_resolved_condition"
_PRESENT = "also_in_conditions"


def _panel(path: Path = PANEL) -> dict:
    panel = json.loads(path.read_text(encoding="utf-8"))
    vocabulary = {r["id"] for r in load_role_definitions()["roles"]}
    if (
        not isinstance(panel, dict)
        or set(panel) != {"schema_version", "roles"}
        or panel["schema_version"] != "reagent_contributor_panel.v1"
        or not isinstance(panel["roles"], list)
        or not panel["roles"]
        or not all(isinstance(r, str) and r in vocabulary for r in panel["roles"])
        or len(set(panel["roles"])) != len(panel["roles"])
    ):
        raise ValueError("Invalid contributor panel or unknown role")
    return panel


def _candidates(roles: list[str], ids: tuple[str, ...]) -> list[Substance]:
    registry = get_registry()
    entries = {}
    if ids:
        for sid in ids:
            item = registry.resolve_id(sid).substance
            if not item or item.status != "active":
                raise ValueError(f"Unknown or inactive substance ID {sid}")
            entries[sid] = item
    else:
        for role in roles:
            offset = 0
            while items := registry.search(role=role, limit=100, offset=offset):
                entries.update((i.substance_id, i) for i in items)
                offset += len(items)
    return [entries[key] for key in sorted(entries)]


def _component(board: ReviewBoard, item: Substance) -> tuple[str, str]:
    """Never split a registry salt, support, or adduct to obtain a search term."""
    if not item.smiles:
        return "", "missing_graph"
    parts = components(item.smiles)
    if len(parts) != 1:
        return "", "disconnected_or_invalid"
    mol = Chem.MolFromSmiles(parts[0])
    if not mol or mol.GetNumHeavyAtoms() < 2 or Chem.GetFormalCharge(mol) != 0:
        return "", "small_or_charged"
    report = board.library.lookup(smiles=parts[0])
    if (
        report.status != "resolved" or report.identity.substance_id != item.substance_id
        or not report.substance or not report.substance.smiles
    ):
        return "", "unconfirmed_graph"
    return parts[0], ""


@dataclass(frozen=True)
class _Bond:
    before: tuple[ReactionAtomReference, ReactionAtomReference]
    after: tuple[ReactionAtomReference, ReactionAtomReference]
    order: str
    evidence: str
    confidence: float
    mapped: bool


def _bonds(row: Observation, smiles: str) -> Iterator[_Bond]:
    """Orient retained bonds toward the exact component and preserve graph provenance."""
    g = row.graph
    sites = {p.component_index: p.atom_indices for p in g.partners}
    targets = {p.component_index for p in g.partners if components(p.smiles) == (smiles,)}
    if not targets:
        return
    products = {p.component_index: p for p in g.products}
    for match in row.retained_bonds():
        a, b = match.reactant_atoms
        u, v = match.product_atoms
        if not targets.intersection((a.component_index, b.component_index)):
            continue
        if any(t.atom_index not in sites.get(t.component_index, ()) for t in (a, b)):
            continue
        if a.component_index not in targets:
            a, b, u, v = b, a, v, u
        product = products[u.component_index].mol()
        bond = product.GetBondBetweenAtoms(u.atom_index, v.atom_index)
        if not bond or str(bond.GetBondType()) != match.edit.new_order:
            raise ValueError("Product bond disagrees with the stored edit")
        mapped = match.edit.evidence == "supplied_atom_mapping"
        for x, y in ((a, u), (b, v)):
            one, two = row.atom(x), product.GetAtomWithIdx(y.atom_index)
            if (
                x.element != y.element or y.element != two.GetSymbol()
                or two.GetFormalCharge() != y.formal_charge
                or one.GetIsotope() != two.GetIsotope()
                or one.GetAtomMapNum() != (x.atom_map_number or 0)
                or two.GetAtomMapNum() != (y.atom_map_number or 0)
                or (
                    x.atom_map_number and y.atom_map_number
                    and x.atom_map_number != y.atom_map_number
                )
            ):
                raise ValueError("Inconsistent atom provenance at a retained bond")
            mapped = mapped and bool(
                x.atom_map_number and x.atom_map_number == y.atom_map_number
            )
        yield _Bond(
            (a, b), (u, v), str(bond.GetBondType()), match.edit.evidence,
            match.edit.confidence, mapped and a.atom_map_number != b.atom_map_number,
        )


@dataclass(frozen=True)
class _Result:
    status: str
    bonds: tuple[_Bond, ...] = ()
    fields: tuple[str, ...] = ()
    parent: tuple[str, str] = ("", "")


def _classify(
    scope: str, row: Observation, keys: Assignments, sid: str, smiles: str,
) -> _Result:
    if row.graph_status != "resolved" or row.ingestion_status != "accepted":
        return _Result("unverified")
    raw = row.raw
    inputs = _reported_inputs(scope, row, raw, keys)
    if inputs is None:
        return _Result("multistage")
    g = row.graph
    if g.status != "resolved" or any("CONFLICT" in w for w in g.warnings):
        return _Result("conflict")
    if any(c.inferred_copy_of_component_index is not None for c in g.reactants):
        return _Result("inferred_copy")
    try:
        bonds = tuple(_bonds(row, smiles))
    except ValueError:
        return _Result("inconsistent_endpoints")
    if not bonds:
        return _Result("no_eligible_formed_bond")
    fields = tuple(sorted(field for key, field in inputs if key == sid))
    src = raw["source"]
    parent = _parent(src, src.get("source_record_id") or row.observation_id)
    return _Result(_PRESENT if fields else _MISSING, bonds, fields, parent)


def _count(
    databases: dict[str, Database], item: Substance, smiles: str, keys: Assignments,
    records: dict[str, set[str]], sources: dict[str, Counter[str]],
) -> dict:
    seen = {}
    counts: Counter[str] = Counter()
    evidence: dict[str, Counter[str]] = defaultdict(Counter)
    examples: dict[str, list[dict]] = defaultdict(list)
    parents: dict[str, set[tuple]] = defaultdict(set)
    sid = item.substance_id
    for scope, db in databases.items():
        for row in db.reactions(reactant=smiles):
            oid = row.observation_id
            claim = (row.source, row.reaction_smiles, row.ingredients, row.ingestion_status)
            if oid in seen:
                if seen[oid] != claim:
                    raise ValueError(f"Different records share observation ID {oid}")
                continue
            seen[oid] = claim
            records["candidates"].add(oid)
            result = _classify(scope, row, keys, sid, smiles)
            status = result.status
            counts[status] += 1
            sources[row.source][status] += 1
            if not result.bonds:
                continue
            records[status].add(oid)
            tier = "mapped" if all(b.mapped for b in result.bonds) else "inferred_or_mixed"
            evidence[status][tier] += 1
            if "REACTION_CORE_QUALITY_REVIEW" in row.graph.warnings:
                evidence[status]["quality_review"] += 1
            elif tier == "mapped":
                evidence[status]["mapped_without_quality_review"] += 1
            parent = (row.source, *result.parent)
            if parent not in parents[status] and len(examples[status]) < 3:
                examples[status].append({
                    "scope": scope, "corpus": row.source, "parent": result.parent,
                    "observation_id": oid, "fields": result.fields, "tier": tier,
                    "warnings": row.graph.warnings, "graph_schema": row.graph.schema_version,
                    "graph_definition": row.graph.definition_version,
                    "bonds": [asdict(b) for b in result.bonds],
                })
            parents[status].add(parent)
    return {
        "substance_id": sid, "name": item.canonical_name, "smiles": smiles,
        "possible_roles": sorted(r.role_id for r in item.roles), "counts": counts,
        "retained": {
            tag: {
                "pairs": counts[tag], "parents": len(parents[tag]),
                "mapped": evidence[tag]["mapped"],
                "inferred_or_mixed": evidence[tag]["inferred_or_mixed"],
                "quality_review": evidence[tag]["quality_review"],
                "mapped_without_quality_review": evidence[tag]["mapped_without_quality_review"],
                "examples": examples[tag],
            } for tag in (_MISSING, _PRESENT)
        },
    }


def build_contributors(
    board: ReviewBoard, *, data: Path = DATA, substance_ids: tuple[str, ...] = (),
) -> dict:
    """Compare exact contributing reactants with effective single-stage condition IDs.

    Count each material once per observation. Both row sets can overlap when
    different materials contribute to the same observation. No material is
    inserted into the condition records or into any recipe.
    """
    meta = _manifest(board)
    panel = _panel()
    items = _candidates(panel["roles"], substance_ids)
    keys = _assignments(board)
    records: dict[str, set[str]] = defaultdict(set)
    sources: dict[str, Counter[str]] = defaultdict(Counter)
    rows = []
    skipped = {}
    with ExitStack() as stack:
        databases = {}
        for scope in SCOPES:
            db = stack.enter_context(Database(data / scope / "precedents.sqlite"))
            if db.metadata["sample_sha256"] != meta[scope]:
                raise ValueError(f"{scope} differs from the published catalog.")
            databases[scope] = db
        for item in items:
            smi, reason = _component(board, item)
            if reason:
                skipped[item.substance_id] = reason
                continue
            rows.append(_count(databases, item, smi, keys, records, sources))
    rows.sort(key=lambda r: (-r["counts"][_MISSING], r["substance_id"]))
    counts: Counter[str] = Counter()
    for r in rows:
        counts.update(r["counts"])
    return {
        "schema_version": SCHEMA, "catalog_revision": board.revision,
        "sources": {s: meta[s] for s in SCOPES}, "chemistry": meta["chemistry"],
        "rdkit": rdBase.rdkitVersion, "panel": panel, "panel_sha256": digest(panel),
        "requested_ids": sorted(set(substance_ids)), "materials": rows, "skipped": skipped,
        "by_corpus": sources,
        "summary": {
            "selected": len(rows), "skipped": len(skipped), "pairs": sum(counts.values()),
            "outcomes": counts, "observations": len(records["candidates"]),
            "retained": {
                tag: {
                    "pairs": counts[tag], "records": len(records[tag]),
                    "materials": sum(bool(r["counts"][tag]) for r in rows),
                    **{
                        key: sum(r["retained"][tag][key] for r in rows)
                        for key in (
                            "mapped", "inferred_or_mixed", "quality_review",
                            "mapped_without_quality_review",
                        )
                    },
                } for tag in (_MISSING, _PRESENT)
            },
        },
    }
