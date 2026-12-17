"""Compare observed core joins and precursor contributions across recorded steps."""

from __future__ import annotations

import json
from typing import Any

from rdkit import Chem

from reactive_taxonomy.chemistry.core_context import competing_ring_origins, ring_carbonyl_sites
from reactive_taxonomy.chemistry.reaction_smiles import split_reaction_fields
from reactive_taxonomy.fragment_search import (
    FragmentQuery, fragment_embeddings, fragment_search_policy, indexed_product,
)
from .source_origins import trace_source_origins


_Bonds = tuple[tuple[int, int], ...]
_Options = tuple[_Bonds, ...]
_MAX_PROJECTIONS = 6


def _competing_origins(card: dict[str, Any]) -> dict[int, list[dict[str, int]]]:
    """Bind the cautions to this component's atom order, including multi-product records."""
    mapped = card.get("_mapped_reaction")
    if not mapped:
        return {}
    candidates = competing_ring_origins(mapped)
    if not candidates:
        return {}
    products = split_reaction_fields(mapped)[2].split(".")
    component = products[card.get("_product_component_index", 0)]
    smiles, order = indexed_product(component)
    if smiles != card["product_smiles"]:
        raise ValueError("Origin audit and selected product disagree")
    mol = Chem.MolFromSmiles(component)
    positions = {mol.GetAtomWithIdx(i).GetAtomMapNum(): p for p, i in enumerate(order)}
    competing: dict[int, list[dict[str, int]]] = {}
    for anchor, supplied, lost in candidates:
        if supplied in positions:
            competing.setdefault(positions[supplied], []).append({
                "product_atom": positions[supplied], "assigned_map": supplied,
                "lost_neighbor_map": lost, "anchor_map": anchor,
            })
    return competing


def _compare(edges: _Bonds, routes: _Options, steps: _Options) -> str:
    if edges in routes:
        return "same_route_joins"
    if edges in steps:
        return "same_step_joins"
    if not edges:
        return "unresolved"
    if any(set(edges) < set(group) for group in routes + steps):
        return "part_of_known_set"
    return "different_joins" if routes or steps else "no_history"


def _project(
    correspondence: dict[int, int], trace: dict[str, Any], source_edges: frozenset[tuple[int, int]],
    routes: _Options, steps: _Options,
) -> dict[str, Any]:
    """Use only surviving bonds and atoms in one compatible core alignment."""
    joins = set()
    sequence = []
    fragments = []
    for step in trace["steps"]:
        bonds = sorted(
            tuple(sorted((correspondence[i], correspondence[j])))
            for i, j in step["product_bonds"] if tuple(sorted((i, j))) in source_edges
        )
        if bonds:
            sequence.append({"step": step["step"], "bonds": [list(b) for b in bonds]})
            joins.update(bonds)
        for part in step["inputs"]:
            if part["prior_step"] is not None:
                continue
            atoms = sorted(correspondence[i] for i in part["product_atoms"]
                           if i in correspondence and i not in part.get("unresolved_product_atoms", ()))
            if atoms:
                fragments.append({"step": step["step"], "component": part["component"], "target_atoms": atoms})
    ordered = tuple(sorted(joins))
    missing = set(correspondence.values()) - {i for group in fragments for i in group["target_atoms"]}
    return {
        "step_joins": sequence, "combined_joins": [list(b) for b in ordered],
        "unresolved_target_atoms": sorted(missing),
        "comparison": _compare(ordered, routes, steps), "precursor_groups": fragments,
    }


def construction_context(
    card: dict[str, Any], *, product: Chem.Mol, target: Chem.Mol, query: FragmentQuery,
    target_matches: tuple[tuple[int, ...], ...], options: _Options, history: _Options,
    routes: _Options,
) -> dict[str, Any]:
    """Retain competing alignments and flag source-specific transfer risks.

    Source maps describe the reported step. Every projection to the target is
    hypothetical. A match to all known route joins can be informative even
    when they were formed in a different order by the reported sequence.
    """
    trace = card.get("source_origins")
    if trace is None and card.get("_mapped_reaction"):
        trace = trace_source_origins(
            card["_mapped_reaction"], card["product_smiles"], observation_id=card["observation_id"],
        )
    trace = trace or {"scope": "single_step", "status": "unresolved", "steps": [], "warnings": []}
    competing = _competing_origins(card)
    observed = frozenset(tuple(sorted(p)) for p in card["product_bonds"])
    source_matches, capped = fragment_embeddings(
        query, product, maximum=fragment_search_policy()["max_embeddings"],
    )
    left, right = ring_carbonyl_sites(product), ring_carbonyl_sites(target)
    projections = {}
    carbonyl = set()
    risks = set()
    placed = set()
    for source in source_matches:
        core_edges = frozenset(
            tuple(sorted((source[b.GetBeginAtomIdx()], source[b.GetEndAtomIdx()])))
            for b in query.molecule.GetBonds()
        )
        if not observed <= core_edges:
            continue
        for match in target_matches:
            mapping = dict(zip(source, match))
            option = tuple(sorted(tuple(sorted((mapping[i], mapping[j]))) for i, j in observed))
            if option not in options:
                continue
            placed.add(option)
            mismatch = sorted(j for i, j in mapping.items() if (i in left) != (j in right))
            carbonyl.add(bool(mismatch))
            risks.update(set(mapping) & competing.keys())
            if not capped:
                projection = _project(mapping, trace, core_edges, routes, history)
                projection.update(hit_joins=[list(p) for p in option], ring_carbonyl_differences=mismatch)
                projections[json.dumps(projection, sort_keys=True)] = projection
                if len(projections) > _MAX_PROJECTIONS:
                    capped = True

    warnings = list(trace.get("warnings", []))
    if capped or placed != set(options):
        projections.clear()
        warnings.append("Core projections incomplete. No unique precursor assignment is supported.")
    if risks:
        warnings.append("A lost neighbor has the same element and isotope as a mapped ring atom. Verify its origin.")
    if True in carbonyl:
        warnings.append("Ring carbonyl positions can differ. Check the oxidation state and tautomer.")
    variants = [projections[k] for k in sorted(projections)]
    comparisons = {v["comparison"] for v in variants}
    comparison = next(iter(comparisons)) if len(comparisons) == 1 else "unresolved"
    if comparisons & {"same_route_joins", "same_step_joins", "part_of_known_set"}:
        warnings.append("Recorded steps can reproduce all or part of a prior bond set. Check the full sequence.")
    if trace["status"] != "complete":
        warnings.append("The reported precursor trace is incomplete.")
    # Symmetry outside this core (e.g. interchangeable methyl groups) need
    # not obscure an invariant N–aryl assignment. Any other unresolved
    # dependency, including a failed map check, still blocks this inference.
    core_complete = bool(variants) and not any(v["unresolved_target_atoms"] for v in variants) and (
        trace["status"] == "complete" or (
            trace["status"] == "partial" and bool(trace["warnings"])
            and all(w.endswith(":ambiguous_intermediate_atoms") for w in trace["warnings"])
        )
    )
    if risks or not core_complete:
        comparison = "unresolved"
    return {
        "schema_version": "construction_context.v1",
        "scope": trace["scope"], "trace_status": trace["status"],
        "all_core_atoms_traced": core_complete,
        "comparison": comparison,
        "ring_carbonyl_context": ("unresolved" if capped or not variants else
                                  "different" if carbonyl == {True} else
                                  "ambiguous" if True in carbonyl else "same"),
        "competing_origins": [item for i in sorted(risks) for item in competing[i]],
        "steps": [
            {"step": s["step"], "observation_id": s["observation_id"],
             "inputs": [{"component": x["component"], "smiles": x["smiles"],
                         "prior_step": x["prior_step"]} for x in s["inputs"]]}
            for s in trace["steps"]
        ],
        "projections": variants, "warnings": warnings,
    }
