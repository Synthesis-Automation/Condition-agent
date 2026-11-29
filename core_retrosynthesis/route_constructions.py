"""Trace assessed bond formations through intermediates into the final target."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import lru_cache
from typing import Any, Mapping, Sequence

from rdkit import Chem

from reactive_taxonomy.chemistry.reaction_smiles import split_reaction_fields
from reactive_taxonomy.chemistry.molecule_components import canonical_molecule_components

from .chemistry import canonical_smiles, digest


CONSTRUCTION_REVIEW_VERSION = "2"


def shared_construction_coverage(inventories: Sequence[Mapping[str, Any]], shared_bonds: Sequence[Any]) -> str:
    """Qualify overlap in assessed routes, including older saved inventories."""
    if len(inventories) >= 2 and all(
        item.get("construction_coverage") == "complete" or (
            "construction_coverage" not in item and item.get("unresolved_construction_step_ids") == []
        ) for item in inventories
    ):
        return "complete"
    return "partial" if shared_bonds else "indeterminate"


def _marked_bonds(molecule: Chem.Mol) -> dict[int, str]:
    """Identify each bond by the isomeric graph with both endpoints marked.

    Symmetry-equivalent positions yield the same label. Marking the pair
    together preserves its relative position, including on a symmetric ring.
    """
    graph = Chem.Mol(molecule)
    for atom in graph.GetAtoms():
        atom.SetAtomMapNum(0)
    labels = {}
    for bond in graph.GetBonds():
        left, right = bond.GetBeginAtom(), bond.GetEndAtom()
        left.SetAtomMapNum(1)
        right.SetAtomMapNum(1)
        labels[bond.GetIdx()] = Chem.MolToSmiles(graph, isomericSmiles=True)
        left.SetAtomMapNum(0)
        right.SetAtomMapNum(0)
    return labels


def _atom_maps(bond: Chem.Bond) -> tuple[int, int]:
    return tuple(sorted((bond.GetBeginAtom().GetAtomMapNum(), bond.GetEndAtom().GetAtomMapNum())))


@dataclass
class _StepBonds:
    product: str
    formed: set[str]
    # For each bond on a precursor, a product bond label or None if its atoms separate.
    retained: dict[tuple[str, str], set[str | None]]
    local_only: bool = False


def _assessed_bonds(assessment: Mapping[str, Any]) -> _StepBonds | None:
    """Read only correspondences and formed edits verified by the saved assessment."""
    passed = {g["gate_id"] for g in assessment.get("gates", ()) if g["status"] == "pass"}
    required = {
        "input_structure", "reaction_side_consistency", "atom_correspondence",
        "reaction_completeness", "reaction_signature", "stereochemistry",
    }
    signature = assessment.get("reaction_signature") or {}
    reaction = assessment.get("normalized_mapped_reaction_smiles") or ""
    fields = split_reaction_fields(reaction)
    if not required <= passed or "edits" not in signature or len(fields) != 3:
        return None
    left, _, right = fields
    product = assessment["canonical_target_smiles"]
    if canonical_smiles(left) != assessment["canonical_precursor_smiles"] or canonical_smiles(right) != product:
        return None
    product_mol = Chem.MolFromSmiles(right)
    reactants = Chem.MolFromSmiles(left)
    precursor_maps = {atom.GetAtomMapNum() for atom in reactants.GetAtoms()}
    before = {_atom_maps(bond) for bond in reactants.GetBonds()}
    labels = _marked_bonds(product_mol)
    after = {_atom_maps(bond): labels[bond.GetIdx()] for bond in product_mol.GetBonds()}
    formed = set()
    for edit in signature["edits"]:
        if edit["edit_type"] == "formed":
            numbers = [(edit.get(key) or {}).get("atom_map_number") for key in ("atom_1", "atom_2")]
            if any(type(n) is not int or n <= 0 for n in numbers):
                return None
            pair = tuple(sorted(numbers))
            if pair not in after or pair in before or not precursor_maps.issuperset(pair):
                return None
            formed.add(after[pair])

    retained = defaultdict(set)
    for precursor in Chem.GetMolFrags(reactants, asMols=True):
        smiles = canonical_smiles(Chem.MolToSmiles(precursor))
        labels = _marked_bonds(precursor)
        for bond in precursor.GetBonds():
            retained[smiles, labels[bond.GetIdx()]].add(after.get(_atom_maps(bond)))
    return _StepBonds(product, formed, dict(retained))


def _local_bonds(smiles: str) -> list[tuple[str, str, str]]:
    """Index local bond graphs by canonical component and whole-component bond label.

    Include both endpoint neighborhoods and every perceived ring containing an
    endpoint. Explicit hydrogens, isotopes, charge and bond orders participate
    in equality. Abstain at stereo-marked sites because fragment truncation can
    discard a defining ligand. Each physical bond contributes one occurrence.
    """
    graph = Chem.MolFromSmiles(smiles)
    labels = _marked_bonds(graph)
    rings = graph.GetRingInfo().AtomRings()
    rows = []
    for bond in graph.GetBonds():
        ends = (bond.GetBeginAtom(), bond.GetEndAtom())
        center = {atom.GetIdx() for atom in ends}
        nodes = center | {neighbor.GetIdx() for atom in ends for neighbor in atom.GetNeighbors()}
        for ring in rings:
            if center.intersection(ring):
                nodes.update(ring)
        if any(graph.GetAtomWithIdx(i).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED or
               any(b.GetStereo() != Chem.BondStereo.STEREONONE for b in graph.GetAtomWithIdx(i).GetBonds())
               for i in nodes):
            continue
        for atom in ends:
            atom.SetAtomMapNum(1)
        local = Chem.MolFragmentToSmiles(graph, atomsToUse=sorted(nodes), allHsExplicit=True, isomericSmiles=True)
        for atom in ends:
            atom.SetAtomMapNum(0)
        rows.append((smiles, labels[bond.GetIdx()], local))
    return rows


def _local_retention(assessment: Mapping[str, Any]) -> _StepBonds | None:
    """Record unique unchanged neighborhoods across an explicitly unmapped step.

    These are local structural matches in the proposed graphs. They identify
    neither a new formation nor experimental atom lineage. Conflicting, failed
    and missing legacy assessments cannot supply this evidence.
    """
    gates = {g["gate_id"]: g["status"] for g in assessment.get("gates", ())}
    if (gates.get("input_structure") != "pass" or gates.get("reaction_side_consistency") != "pass"
            or gates.get("atom_correspondence") != "unresolved" or assessment.get("normalized_mapped_reaction_smiles")
            or assessment.get("reaction_signature") or "ATOM_CORRESPONDENCE_UNRESOLVED" not in assessment.get("warnings", ())):
        return None
    precursors, product = assessment["canonical_precursor_smiles"], assessment["canonical_target_smiles"]
    before = [row for component in precursors.split(".") for row in _local_bonds(component)]
    after = _local_bonds(product)
    before_counts = Counter(local for _, _, local in before)
    after_counts = Counter(local for _, _, local in after)
    destinations = {local: label for _, label, local in after if after_counts[local] == 1}
    retained = {(smiles, label): {destinations[local]} for smiles, label, local in before
                if before_counts[local] == 1 and local in destinations}
    return _StepBonds(product, set(), retained, local_only=True)


def construction_inventory(assessment: Mapping[str, Any]) -> dict[str, Any]:
    """List the proposed formed bonds that persist in the canonical target.

    Follow validated step mappings through all indistinguishable intermediate
    sites. Keep an unresolved step if the possibilities reach different target
    sites, include a lost bond, or encounter an unresolved gap. Across a step
    explicitly lacking a map, label unique unchanged local graphs separately.
    Indices are zero-based in the canonical target SMILES. Equal bond IDs
    identify one target site up to stereochemistry-preserving graph symmetry.
    """
    steps = assessment.get("step_assessments", ())
    step_ids = {item["external_step_id"] for item in steps}
    inventory = {
        "definition_version": CONSTRUCTION_REVIEW_VERSION,
        "key_constructions": [], "unresolved_construction_step_ids": sorted(step_ids),
        "construction_coverage": "indeterminate",
        "leaf_smiles": list(assessment.get("leaf_smiles", ())),
    }
    topology = {g["gate_id"] for g in assessment.get("topology_gates", ()) if g["status"] == "pass"}
    if not {"route_target", "step_identity", "product_ownership", "route_connectivity"} <= topology:
        return inventory
    target = assessment["canonical_target_smiles"]
    molecule = Chem.MolFromSmiles(target)
    if molecule is None:
        return inventory
    target_labels = _marked_bonds(molecule)
    sites = defaultdict(list)
    for bond in molecule.GetBonds():
        sites[target_labels[bond.GetIdx()]].append(sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())))

    by_step = {}
    parents = defaultdict(list)
    for item in steps:
        step = item["assessment"]
        mapped = _assessed_bonds(step) or _local_retention(step)
        by_step[item["external_step_id"]] = mapped
        for precursor in set(canonical_molecule_components(step.get("canonical_precursor_smiles") or "") or ()):
            parents[precursor].append((item["external_step_id"], mapped))

    # None denotes a known lost bond. An unknown correspondence stays distinct.
    unknown = "unresolved"

    @lru_cache(maxsize=None)
    def trace(product: str, bond: str) -> tuple[frozenset[str | None], frozenset[str]]:
        if product == target:
            return frozenset((bond if bond in sites else unknown,)), frozenset()
        possibilities = set()
        local_steps = set()
        for parent_id, parent in parents[product]:
            if parent is None or (product, bond) not in parent.retained:
                possibilities.add(unknown)
                continue
            for downstream in parent.retained[product, bond]:
                if downstream is None:
                    possibilities.add(None)
                else:
                    destinations, gaps = trace(parent.product, downstream)
                    possibilities.update(destinations)
                    local_steps.update(gaps)
                    if parent.local_only:
                        local_steps.add(parent_id)
        return frozenset(possibilities or {unknown}), frozenset(local_steps)

    unresolved = set()
    for step_id, step in sorted(by_step.items()):
        if step is None or step.local_only:
            unresolved.add(step_id)
            continue
        projected = defaultdict(set)
        for bond in step.formed:
            destinations, local_steps = trace(step.product, bond)
            if destinations == {None}:
                continue
            if len(destinations) != 1 or unknown in destinations:
                unresolved.add(step_id)
                continue
            for label in destinations:
                projected[label].update(local_steps)
        for label in sorted(projected):
            pairs = sorted(sites[label])
            i, j = pairs[0]
            inventory["key_constructions"].append({
                "step_id": step_id, "bond_id": digest("TARGETBOND1", target, label),
                "target_atom_indices": [i, j], "equivalent_target_atom_pairs": pairs,
                "elements": [molecule.GetAtomWithIdx(n).GetSymbol() for n in (i, j)],
                "bond_type": str(molecule.GetBondBetweenAtoms(i, j).GetBondType()),
                "projection_basis": "unique_local_environment" if projected[label] else "mapped_path",
                "locally_matched_step_ids": sorted(projected[label]),
            })
    inventory["unresolved_construction_step_ids"] = sorted(unresolved)
    if not unresolved:
        inventory["construction_coverage"] = "complete"
    elif inventory["key_constructions"]:
        inventory["construction_coverage"] = "partial"
    return inventory
