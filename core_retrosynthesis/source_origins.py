"""Trace a mapped product back to reported inputs, without inferring atom maps.

Only identities inside a step come from atom-map numbers. Across steps a
precursor must be the same isomeric graph as a recorded upstream product.
Only correspondences invariant under all its alignments may be propagated.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from typing import Any, Callable

from rdkit import Chem

from reactive_taxonomy.chemistry.mapping_agreement import supplied_mapping_conflict
from reactive_taxonomy.chemistry.reaction_smiles import split_reaction_fields
from reactive_taxonomy.fragment_search import indexed_product

from .route_contract import MoleculeOccurrenceNode
from .route_curation import _canonical_unmapped_molecule, _validate_complete_mapping

_MAX_STEPS = 12
_MAX_ATOMS = 250
_MAX_ALIGNMENTS = 32
_Bond = tuple[int, int]


@dataclass(frozen=True)
class _Mapped:
    reactants: Chem.Mol
    product_maps: tuple[int, ...]
    formed: tuple[_Bond, ...]


def _mapped(reaction: str, product: str, *, allow_coproducts: bool = False) -> _Mapped:
    """Return origins and new adjacency in the card's canonical product order."""
    if not isinstance(reaction, str):
        raise ValueError("invalid_reaction_syntax")
    fields = split_reaction_fields(reaction)
    if len(fields) != 3:
        raise ValueError("invalid_reaction_syntax")
    left, agents, right = fields
    before, after = Chem.MolFromSmiles(left), Chem.MolFromSmiles(right)
    if before is None or after is None:
        raise ValueError("invalid_molecule")
    _validate_complete_mapping(before, after)
    origins = {a.GetAtomMapNum(): a.GetIdx() for a in before.GetAtoms()}
    if agents:
        auxiliary = Chem.MolFromSmiles(agents)
        if auxiliary is None:
            raise ValueError("invalid_agent")
        numbers = [a.GetAtomMapNum() for a in auxiliary.GetAtoms() if a.GetAtomMapNum()]
        if len(set(numbers)) != len(numbers) or origins.keys() & set(numbers):
            raise ValueError("conflicting_agent_map")
    if len(Chem.GetMolFrags(after)) != 1:
        if not allow_coproducts:
            raise ValueError("indexed_step_product_mismatch")
        components = [s for s in right.split(".") if indexed_product(s)[0] == product]
        if len(components) != 1:
            raise ValueError("missing_or_ambiguous_product_component")
        right, = components
        after = Chem.MolFromSmiles(right)
    canonical, order = indexed_product(right)
    if canonical != product:
        raise ValueError("indexed_step_product_mismatch")
    if supplied_mapping_conflict(reaction):
        raise ValueError("conflicting_map_center")
    maps = tuple(after.GetAtomWithIdx(i).GetAtomMapNum() for i in order)
    positions = {a: i for i, a in enumerate(order)}
    formed = []
    for bond in after.GetBonds():
        a, b = positions[bond.GetBeginAtomIdx()], positions[bond.GetEndAtomIdx()]
        if before.GetBondBetweenAtoms(origins[maps[a]], origins[maps[b]]) is None:
            formed.append(tuple(sorted((a, b))))
    return _Mapped(before, maps, tuple(sorted(formed)))


def _assignment_key(mapped: _Mapped) -> tuple[str, ...]:
    """Compare input assignments independently of component order and map labels."""
    positions = {number: i for i, number in enumerate(mapped.product_maps, 1)}
    graphs = []
    for mol in Chem.GetMolFrags(mapped.reactants, asMols=True):
        # Relabel only a private comparison graph with given product positions.
        copy = Chem.Mol(mol)
        for atom in copy.GetAtoms():
            atom.SetAtomMapNum(positions.get(atom.GetAtomMapNum(), 0))
        graphs.append(Chem.MolToSmiles(copy))
    return tuple(sorted(graphs))


def _align(
    precursor: Chem.Mol, canonical: str, to_root: dict[int, int],
) -> dict[int, int]:
    """Link only invariant sites, even if other sites on a symmetric input differ."""
    if precursor.GetNumAtoms() > _MAX_ATOMS:
        raise ValueError("intermediate_size_limit")
    graph = Chem.Mol(precursor)
    for atom in graph.GetAtoms():
        atom.SetAtomMapNum(0)
    # The caller grouped by exact canonical isomeric graph identity, including isotope.
    matches = graph.GetSubstructMatches(
        Chem.MolFromSmiles(canonical), useChirality=True, uniquify=False, maxMatches=_MAX_ALIGNMENTS + 1,
    )
    if not matches or len(matches) > _MAX_ALIGNMENTS:
        raise ValueError("alignment_limit" if matches else "unresolved_alignment")
    return {i: to_root[sites[0]] for i, sites in enumerate(zip(*matches))
            if len(set(sites)) == 1 and sites[0] in to_root}


def _trace(
    step: int, product: str, source: Callable[[int], tuple[str, str, str, dict[str, list[int]]]],
    *, route: bool,
) -> dict[str, Any]:
    """Visit contributing branches only and never bridge an unresolved link."""
    steps: list[dict[str, Any]] = []
    warnings: list[str] = []
    visited: set[int] = set()

    def visit(
        number: int, smiles: str, to_root: dict[int, int], retained: set[_Bond] | None,
    ) -> None:
        if number in visited or len(visited) >= _MAX_STEPS:
            warnings.append(f"step_{number}:step_or_cycle_limit")
            return
        visited.add(number)
        try:
            oid, reaction, joined, prior = source(number)
            if not oid:
                raise ValueError("missing_observation_id")
            mapped = _mapped(reaction, smiles, allow_coproducts=not route)
            if joined != reaction:
                supplied = _mapped(joined, smiles)
                if _assignment_key(supplied) != _assignment_key(mapped):
                    raise ValueError("conflicting_input_assignments")
            components = Chem.GetMolFrags(mapped.reactants, asMols=True)
            graphs = [_canonical_unmapped_molecule(mol) for mol in components]
            if set(prior).difference(graphs):
                raise ValueError("unmatched_prior_graph")
        except (KeyError, ValueError, RuntimeError) as exc:
            warnings.append(f"step_{number}:{str(exc) if isinstance(exc, ValueError) else 'unresolved_source'}")
            return
        joins = {tuple(sorted((to_root[a], to_root[b]))) for a, b in mapped.formed
                 if a in to_root and b in to_root}
        if retained is not None:
            joins.intersection_update(retained)
            remaining = retained - joins
        else:
            remaining = {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx())))
                         for b in Chem.MolFromSmiles(product).GetBonds()} - joins
        inputs = []
        steps.append({"step": number, "observation_id": oid,
                      "product_bonds": [list(x) for x in sorted(joins)], "inputs": inputs})
        destination = {mapped.product_maps[i]: v for i, v in to_root.items()}
        counts = Counter(graphs)
        for component, (mol, graph) in enumerate(zip(components, graphs)):
            transfer = {a.GetIdx(): destination[a.GetAtomMapNum()]
                        for a in mol.GetAtoms() if a.GetAtomMapNum() in destination}
            if not transfer:
                continue
            row = {"component": component, "smiles": graph, "product_atoms": sorted(transfer.values()),
                   "prior_step": None}
            inputs.append(row)
            if graph not in prior:
                continue
            if len(prior[graph]) != 1 or counts[graph] != 1:
                warnings.append(f"step_{number}:ambiguous_input_occurrence")
                row["unresolved_product_atoms"] = row["product_atoms"]
                continue
            child, = prior[graph]
            row["prior_step"] = child
            try:
                projected = _align(mol, graph, transfer)
            except ValueError as exc:
                warnings.append(f"step_{child}:{exc}")
                row["unresolved_product_atoms"] = row["product_atoms"]
                continue
            if len(projected) != len(transfer):
                row["unresolved_product_atoms"] = sorted(set(transfer.values()) - set(projected.values()))
                warnings.append(f"step_{child}:ambiguous_intermediate_atoms")
            if projected:
                visit(child, graph, projected, remaining)

    try:
        canonical, order = indexed_product(product)
        if len(order) > _MAX_ATOMS:
            raise ValueError("product_size_limit")
        if canonical == product:
            start = {i: i for i in range(len(order))}
        else:
            start = _align(Chem.MolFromSmiles(product), canonical, {i: i for i in range(len(order))})
            if len(start) != len(order):
                raise ValueError("ambiguous_product_order")
        visit(step, canonical, start, None)
    except ValueError as exc:
        warnings.append(f"step_{step}:{exc}")
    return {
        "schema_version": "source_origins.v1", "scope": "route" if route else "single_step",
        "status": "unresolved" if not steps else "partial" if warnings else "complete",
        "steps": steps, "warnings": list(dict.fromkeys(warnings)),
    }


def trace_source_origins(
    reaction_smiles: str, product_smiles: str, *, observation_id: str, step: int = 1,
) -> dict[str, Any]:
    """Attribute a single observed product to its mapped input components."""
    return _trace(step, product_smiles, lambda _: (observation_id, reaction_smiles, reaction_smiles, {}), route=False)


def trace_route_origins(
    occurrence: MoleculeOccurrenceNode, steps: list[dict[str, Any]], observation: Callable[[str], str],
) -> dict[str, Any]:
    """Trace the selected occurrence through the verified dependencies of a qualified tree."""
    by_id = {s["reaction_id"]: s for s in steps}
    by_step: dict[int, MoleculeOccurrenceNode] = {}
    pending = [occurrence]
    while pending:
        node = pending.pop()
        if node.reaction:
            number = by_id[node.reaction.evidence.source_reaction_id]["step"]
            by_step[number] = node
            pending.extend(node.reaction.children)

    def source(number: int) -> tuple[str, str, str, dict[str, list[int]]]:
        reaction = by_step[number].reaction
        row = by_id[reaction.evidence.source_reaction_id]
        oid = row["observation_id"]
        prior: dict[str, list[int]] = {}
        for dep in row["depends_on"]:
            prior.setdefault(by_step[dep].smiles, []).append(dep)
        return oid, reaction.reaction_smiles, observation(oid), prior

    root = by_id[occurrence.reaction.evidence.source_reaction_id]["step"]
    return _trace(root, occurrence.smiles, source, route=True)
