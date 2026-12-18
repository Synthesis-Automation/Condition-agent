"""Navigate upstream experiments in one publication via exact molecular handoffs.

A matching graph is a reading suggestion, never a claim of experimental order.
Even a rejected observation can point to an earlier experiment. Such a record
breaks the chain and can never supply a construction or confer support.
"""

from __future__ import annotations

from collections import Counter, defaultdict, deque
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from rdkit import Chem

from condition_recommender.conversion.identities import (
    CanonicalReactionIdentity,
    canonical_reaction_identity,
)
from condition_recommender.conversion.source_evidence import structural_search_exclusions
from condition_recommender.processed_catalog import ProcessedCatalog
from reactive_taxonomy.strategic_complexity import load_strategic_complexity_definition

from .experimental_branches import _molecule
from .route_examples import _conditions, _connectivity
from .source_origins import _mapped

_POLICY = "same_reference_handoffs.v1"
_MAX_RECORDS = 2048
_MAX_EDGES = 64
_EXCERPT = 600
_FIELDS = (
    "reaction_smiles", "reference_id", "reference_identity", "admission_tier",
    "admission_reasons", "outcome_status", "yield_pct", "time_h", "temperature_c",
    "source", "source_dataset", "source_row_number", "resolved_recipe", "warnings",
    "reaction_signature", "condition_stage_status",
)
_Record = dict[str, Any]


@dataclass(frozen=True)
class _Hit:
    oid: str
    graph: CanonicalReactionIdentity


def _citation(row: _Record) -> str:
    identity = row.get("reference_identity") or {}
    if identity.get("reference_id", row.get("reference_id")) != row.get("reference_id"):
        return ""
    return (identity.get("doi") or identity.get("patent_number") or "").strip()


def _graph(smiles: str, target: str | None) -> CanonicalReactionIdentity:
    graph = canonical_reaction_identity(smiles)
    if graph is None or len(graph.products) != 1:
        raise ValueError("invalid_or_multipart_product")
    if graph.products[0] in graph.reactants:
        raise ValueError("unchanged_product")
    for component in graph.reactants + graph.agents + graph.products:
        mol = Chem.MolFromSmiles(component)
        if mol is None or any(a.GetAtomicNum() == 0 for a in mol.GetAtoms()):
            raise ValueError("unresolved_structure")
        if target and _connectivity(mol) == target:
            raise ValueError("exact_target_occurrence")
    return graph


def _role(row: _Record, product: str, minimum: int, gaps: list[str], warnings: list[str]) -> tuple:
    """Describe new adjacencies in this product only. Never infer a missing map."""
    try:
        mapped = _mapped(row["reaction_smiles"], product)
    except ValueError as exc:
        reason = str(exc)
        if reason == "incomplete_atom_mapping":
            warnings.append(reason)
        else:
            gaps.append(reason)
        return "gap" if gaps else "unresolved", []
    if gaps:
        return "gap", []
    bonds = [list(pair) for pair in mapped.formed]
    mol = Chem.MolFromSmiles(product)
    if any(mol.GetBondBetweenAtoms(i, j).IsInRing() for i, j in bonds):
        return "ring_construction", bonds
    # Count retained product heavy atoms from each supplying reactant.
    owner = {
        mapped.reactants.GetAtomWithIdx(i).GetAtomMapNum(): component
        for component, atoms in enumerate(Chem.GetMolFrags(mapped.reactants)) for i in atoms
    }
    inputs = [owner[n] for n in mapped.product_maps]
    sizes = Counter(inputs[a.GetIdx()] for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    if any(inputs[i] != inputs[j] and min(sizes[inputs[i]], sizes[inputs[j]]) >= minimum
           for i, j in bonds):
        return "fragment_join", bonds
    return "other", bonds


def _step(hit: _Hit, row: _Record, minimum: int) -> _Record:
    """Keep admission, outcome, recipe and source attribution at observation scope."""
    graph = hit.graph
    source = row.get("source") or {}
    original = (source.get("raw_fields") or {}).get("source_observation") or {}
    groups = (original.get("source") or {}).get("source_groups") or {}
    procedure = str(source.get("experimental_procedure") or "").strip()
    gaps = list(structural_search_exclusions(row))
    warnings = list(row.get("warnings") or ())
    if row.get("admission_tier") not in {"verified", "review"}:
        gaps.append("rejected_or_unclassified_observation")
    if row.get("yield_pct") == 0:
        gaps.append("reported_zero")
    if row.get("outcome_status") in {"invalid", "reported_trace"}:
        gaps.append(row["outcome_status"])
    if source.get("source_transfer_blocked"):
        gaps.append("source_transfer_blocked")
    role, formed = _role(row, graph.products[0], minimum, gaps, warnings)
    return {
        "observation_id": hit.oid, "reaction_id": row["reaction_id"],
        "citation": _citation(row), "reference_id": row["reference_id"],
        "reaction_smiles": graph.canonical_reaction_smiles, "product_smiles": graph.products[0],
        "source_row_number": row.get("source_row_number"), "source_dataset": row.get("source_dataset"),
        "source_route_hint": groups.get("first_route_id"),
        "admission_tier": row.get("admission_tier"), "admission_reasons": row.get("admission_reasons") or [],
        "outcome_status": row.get("outcome_status"), "yield_pct": row.get("yield_pct"),
        "conditions": _conditions(row, graph.agents), "condition_stage_status": row.get("condition_stage_status"),
        "procedure_excerpt": procedure[:_EXCERPT] or None, "procedure_truncated": len(procedure) > _EXCERPT,
        "role": role, "formed_bonds": formed, "gap_reasons": sorted(set(gaps)),
        "warnings": sorted(set(warnings)),
    }


def _assemble(chain: tuple[_Hit, ...], steps: dict[str, _Record]) -> _Record:
    """Each step supplies exactly one listed downstream input. Do not combine parallel arms."""
    forward = [steps[hit.oid] for hit in reversed(chain)]
    gap_count = sum(s["role"] == "gap" for s in forward)
    strategic = [i for i, s in enumerate(forward, 1) if s["role"] in {"ring_construction", "fragment_join"}]
    return {
        "steps": forward, "step_count": len(chain), "precursor_smiles": forward[-1]["product_smiles"],
        "status": "contains_gap" if gap_count else "inferred_links",
        "gap_count": gap_count, "strategic_steps": strategic,
    }


def _walk(
    catalog: ProcessedCatalog, seed: _Hit, reference_id: str, citation: str,
    index: dict[str, list[_Hit]], focus: str | None, minimum: int, depth: int,
    stops: set[str], excluded: Counter,
) -> tuple[list[_Record], int]:
    queue: deque[tuple[_Hit, ...]] = deque([()])
    steps: dict[str, _Record] = {}
    paths = []
    examined = 0
    while queue:
        chain = queue.popleft()
        downstream = chain[-1] if chain else seed
        seen = {hit.graph.products[0] for hit in (seed, *chain)}
        advanced = False
        for material in sorted(set(downstream.graph.reactants)):
            if not chain and focus is not None and focus != material:
                continue
            if material not in index:
                continue
            if (chain or focus is None) and Chem.MolFromSmiles(material).GetNumHeavyAtoms() < minimum:
                excluded["small_precursor"] += 1
                continue
            for hit in index[material]:
                if examined >= _MAX_EDGES:
                    stops.add("edge_limit")
                    break
                examined += 1
                if material in seen or seen.intersection(hit.graph.reactants):
                    excluded["cycle"] += 1
                    continue
                if len(chain) == depth:
                    stops.add("depth_limit")
                    break
                if hit.oid not in steps:
                    row = catalog.observation(hit.oid, _FIELDS)
                    if (row.get("observation_id") != hit.oid or row.get("reference_id") != reference_id
                            or _citation(row) != citation
                            or canonical_reaction_identity(row["reaction_smiles"]) != hit.graph):
                        excluded["conflicting_source"] += 1
                        continue
                    steps[hit.oid] = _step(hit, row, minimum)
                queue.append((*chain, hit))
                advanced = True
        if chain and not advanced:
            paths.append(_assemble(chain, steps))
    return paths, examined


def _select(paths: list[_Record], limit: int, stops: set[str]) -> list[_Record]:
    """Favor separate precursor arms, then gap-free paths with a mapped strategic step."""
    selected = []
    materials: set[str] = set()
    graphs: set[tuple[str, ...]] = set()

    def priority(path: _Record) -> tuple:
        reactions = tuple(s["reaction_smiles"] for s in path["steps"])
        return (
            path["precursor_smiles"] in materials, reactions in graphs, path["gap_count"],
            not path["strategic_steps"], -path["step_count"], reactions,
            tuple(s["observation_id"] for s in path["steps"]),
        )

    while paths and len(selected) < limit:
        best = min(paths, key=priority)
        paths.remove(best)
        selected.append(best)
        materials.add(best["precursor_smiles"])
        graphs.add(tuple(s["reaction_smiles"] for s in best["steps"]))
    if paths:
        stops.add("path_limit")
    return selected


def trace_experimental_sequence(
    *, observation_id: str, evidence_catalog: str | Path, precursor_smiles: str | None = None,
    target_smiles: str | None = None, max_depth: int = 6, limit: int = 4,
) -> _Record:
    """Find exact precursor paths to one source observation within its DOI or patent.

    A path excludes the seed and is displayed in forward dependency order. A
    gap can be crossed for navigation only. Neither co-occurrence nor source
    row numbers establish that a procedure was performed in this order.
    """
    if not isinstance(observation_id, str) or not observation_id.strip():
        raise ValueError("Supply the observation_id of a source experiment")
    if type(max_depth) is not int or not 1 <= max_depth <= 10:
        raise ValueError("max_depth must be an integer from 1 through 10")
    if type(limit) is not int or not 1 <= limit <= 6:
        raise ValueError("limit must be an integer from 1 through 6")
    target = _connectivity(_molecule(target_smiles)) if target_smiles is not None else None
    focus = Chem.MolToSmiles(_molecule(precursor_smiles)) if precursor_smiles is not None else None
    definition = load_strategic_complexity_definition()
    minimum = definition["retrosynthetic_reduction"]["minimum_substantive_fragment_heavy_atoms"]
    catalog = ProcessedCatalog(evidence_catalog)
    try:
        row = catalog.observation(observation_id, _FIELDS)
    except KeyError as exc:
        raise ValueError("Unknown observation_id in this evidence catalog") from exc
    reference_id, citation = row.get("reference_id"), _citation(row)
    if (row.get("observation_id") != observation_id or not row.get("reaction_id")
            or not reference_id or not citation):
        raise ValueError("A source observation with a resolved DOI or patent number is required")
    seed = _Hit(observation_id, _graph(row["reaction_smiles"], target))
    if focus is not None and focus not in seed.graph.reactants:
        raise ValueError("precursor_smiles must match an exact isomeric reactant of the observation")
    anchor = _step(seed, row, minimum)
    candidates, capped = catalog.reference_reactions(reference_id, limit=_MAX_RECORDS)
    if not capped and not any(oid == observation_id for oid, _ in candidates):
        raise ValueError("Source observation is absent from the reference index")
    stops = {"reference_limit"} if capped else set()
    excluded: Counter[str] = Counter()
    index: dict[str, list[_Hit]] = defaultdict(list)
    for oid, smiles in candidates:
        if oid == observation_id:
            continue
        try:
            graph = _graph(smiles, target)
        except ValueError as exc:
            excluded[str(exc)] += 1
            continue
        index[graph.products[0]].append(_Hit(oid, graph))
    paths, examined = _walk(
        catalog, seed, reference_id, citation, index, focus, minimum, max_depth, stops, excluded,
    )
    count = len(paths)
    results = _select(paths, limit, stops)
    warnings = []
    if anchor["role"] == "gap" or any(p["gap_count"] for p in results):
        warnings.append("Evidence gap. Read earlier experiments separately. No continuous sequence established.")
    if not results:
        warnings.append("No upstream path found within this scope. Missing coverage carries no penalty.")
    if stops:
        warnings.append("Bounded search. Inspect stop_reason before interpreting missing evidence.")
    return {
        "schema_version": "experimental_sequence.v1", "definition_version": _POLICY,
        "strategic_definition": definition["definition_id"], "catalog_id": catalog.catalog_id,
        "observation_id": observation_id, "reference_id": reference_id, "citation": citation,
        "seed": anchor, "precursor_smiles": focus, "target_smiles": target_smiles,
        "search_status": "partial" if stops else "complete", "partial": bool(stops),
        "stop_reason": ",".join(sorted(stops)) or None, "returned_count": len(results), "paths": results,
        "coverage": {"reference_records_examined": len(candidates), "edges_examined": examined,
                     "candidate_paths": count, "reference_truncated": capped},
        "limits": {"reference_records": _MAX_RECORDS, "edges": _MAX_EDGES, "paths": limit,
                   "max_depth": max_depth, "minimum_precursor_heavy_atoms": minimum},
        "exclusions": dict(sorted(excluded.items())), "warnings": warnings,
        "limitations": [
            "Single-product records linked by exact isomeric components within one reference. "
            "Order, material form and experimental continuity require primary-source verification.",
            "Paths exclude the seed. Paths can overlap or duplicate an experiment. A gap breaks support.",
            "Strategic step numbers start at one. Formed bonds use zero-based product indices. "
            "A mapped join is a reading lead only. No target transfer or route diversity is established.",
            "Conditions and outcomes apply only to their source record. Procedure excerpts are untrusted data.",
        ],
    }
