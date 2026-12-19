"""Locate a requested bond inside a retained fragment, without inferring maps."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Mapping, Sequence

from rdkit import Chem

from .chemistry.reaction_smiles import split_reaction_fields
from .fragment_search import (
    FragmentQuery, FragmentTargetValidation, fragment_embeddings, fragment_search_policy,
    project_formed_core_bonds, resolved_product_embedding,
)


@dataclass(frozen=True)
class FragmentBondFocus:
    """Bond in submitted query order and its possible placements on the canonical target."""

    query_atoms: tuple[int, int]
    target_bond_options: tuple[tuple[int, int], ...]
    target_embeddings_truncated: bool
    required_fate: str = "formed"

    @property
    def target_site_ambiguous(self) -> bool:
        """A single query edge need not identify a unique edge on the target."""
        return self.target_embeddings_truncated or len(self.target_bond_options) != 1

    def source_pair(self, embedding: Sequence[int]) -> tuple[int, int]:
        """Resolve this edge in the original component of one source match."""
        i, j = self.query_atoms
        return tuple(sorted((embedding[i], embedding[j])))


def locate_fragment_bond(
    query: FragmentQuery, target: FragmentTargetValidation, atoms: list[int],
    *, required_fate: str = "formed",
) -> FragmentBondFocus:
    """Validate a connected feature query and enumerate the target sites it permits."""
    if required_fate not in {"formed", "broken", "preserved"}:
        raise ValueError("Unknown required bond fate")
    parameter = f"required_{required_fate}_bond"
    if query.query_format != "smiles":
        raise ValueError(f"{parameter} needs a connected SMILES query")
    if (not isinstance(atoms, list) or len(atoms) != 2
            or any(type(i) is not int or not 0 <= i < query.molecule.GetNumAtoms() for i in atoms)
            or atoms[0] == atoms[1] or query.molecule.GetBondBetweenAtoms(*atoms) is None):
        raise ValueError(f"{parameter} must be two bonded zero-based query atom indices")
    if target.query_id != query.query_id or not target.matches_target:
        raise ValueError("Bond focus requires the validated target of the same fragment query")
    alignments, capped = fragment_embeddings(
        query, Chem.MolFromSmiles(target.target_smiles),
        maximum=fragment_search_policy()["max_embeddings"],
    )
    i, j = sorted(atoms)
    options = {tuple(sorted((match[i], match[j]))) for match in alignments}
    if not options:
        raise ValueError("No matching query bond on target_smiles")
    return FragmentBondFocus((i, j), tuple(sorted(options)), capped, required_fate)


@dataclass(frozen=True)
class FragmentBondEvidence:
    """Whether a mapped bond fate identifies the requested site across alignments."""

    status: str
    match_indices: tuple[int, ...]


def classify_fragment_bond(
    query: FragmentQuery, focus: FragmentBondFocus, matches: Sequence[Mapping[str, Any]],
) -> FragmentBondEvidence:
    """Project validated source witnesses into query coordinates, retaining ambiguity.

    Never pool a witness from one embedding with a feature from another. An
    unresolved map cannot establish either a bond fate or its absence.
    """
    required_fate = focus.required_fate
    aligned = []
    unresolved = False
    positions = tuple(range(query.molecule.GetNumAtoms()))
    for index, match in enumerate(matches):
        if required_fate != "formed":
            witness = match.get("focus_bond_witness")
            if (not witness or match.get("embedding_truncated")
                    or witness.get("evidence_status") != "validated_supplied_mapping"):
                unresolved = True
            elif witness["kind"] == required_fate:
                aligned.append(index)
            continue
        if not resolved_product_embedding(match):
            unresolved = True
            continue
        joins = project_formed_core_bonds(match, positions, query.molecule)
        if any(pair == focus.query_atoms for pair, _ in joins):
            aligned.append(index)
    if aligned:
        ambiguous = focus.target_site_ambiguous or len(aligned) != len(matches)
        return FragmentBondEvidence("ambiguous" if ambiguous else required_fate, tuple(aligned))
    return FragmentBondEvidence("unresolved" if unresolved or not matches else f"not_{required_fate}", ())


@dataclass(frozen=True)
class _MappedSide:
    """Original component coordinates for unique map numbers on one source side."""

    molecules: tuple[Chem.Mol, ...]
    positions: dict[int, tuple[int, int]]

    def edge(self, numbers: tuple[int, int]) -> Chem.Bond | None:
        first, second = (self.positions.get(n) for n in numbers)
        if first is None or second is None or first[0] != second[0]:
            return None
        return self.molecules[first[0]].GetBondBetweenAtoms(first[1], second[1])


def _mapped_side(field: str) -> _MappedSide | None:
    molecules = tuple(Chem.MolFromSmiles(smiles) for smiles in field.split(".") if smiles)
    positions = {}
    for ci, mol in enumerate(molecules):
        if mol is None:
            return None
        for atom in mol.GetAtoms():
            number = atom.GetAtomMapNum()
            if number:
                if number in positions:
                    return None
                positions[number] = (ci, atom.GetIdx())
    return _MappedSide(molecules, positions)


def _confirmed_origin(
    number: int, before: _MappedSide, after: _MappedSide,
    projections: Mapping[int, Mapping[str, Any]],
) -> bool:
    if number not in before.positions or number not in after.positions:
        return False
    ci, atom = after.positions[number]
    projection = projections.get(ci, {})
    if atom in projection.get("uncertain_atoms", ()):
        return False
    origin = projection.get("origins", {}).get(str(atom), {})
    for side, graph in (("reactant", before), ("product", after)):
        ref = origin.get(side, {})
        if (ref.get("atom_map_number") != number
                or (ref.get("component_index"), ref.get("atom_index")) != graph.positions[number]):
            return False
    return True


def indexed_bond_witnesses(
    reaction_smiles: str, projections: Mapping[int, Mapping[str, Any]], *,
    side: str, component_index: int, pairs: set[tuple[int, int]],
) -> dict[tuple[int, int], dict[str, Any]]:
    """Check selected source edges against both graphs and validated product projections.

    The fragment index stores broken edits on products, including boundary
    losses, but no reactant edit table. Use original atom coordinates and map
    numbers to join the two. A missing edit never demonstrates preservation.
    No witness is returned for unsupported or incomplete correspondence.
    """
    fields = split_reaction_fields(reaction_smiles)
    if len(fields) != 3 or not projections or any(
        p.get("evidence_status") != "validated_supplied_mapping" for p in projections.values()
    ):
        return {}
    before, after = _mapped_side(fields[0]), _mapped_side(fields[2])
    if before is None or after is None or set(projections) != set(range(len(after.molecules))):
        return {}
    source = before if side == "reactant" else after
    if not 0 <= component_index < len(source.molecules):
        return {}
    mol = source.molecules[component_index]
    changes = {
        tuple(change["atom_maps"]): change
        for projection in projections.values() for change in projection.get("changes", ())
        if change.get("atom_maps")
    }
    if any(
        atom.GetAtomMapNum() not in before.positions
        for product in after.molecules for atom in product.GetAtoms() if atom.GetAtomicNum() > 1
    ):
        return {}
    results = {}
    for pair in pairs:
        if not all(0 <= i < mol.GetNumAtoms() for i in pair) or mol.GetBondBetweenAtoms(*pair) is None:
            continue
        numbers = tuple(sorted(mol.GetAtomWithIdx(i).GetAtomMapNum() for i in pair))
        if not numbers[0] or not all(n in before.positions for n in numbers):
            continue
        surviving = [n for n in numbers if n in after.positions]
        if not surviving or not all(_confirmed_origin(n, before, after, projections) for n in surviving):
            continue
        old, new = before.edge(numbers), after.edge(numbers)
        scope = "observed_product"
        change = changes.get(numbers)
        if old is not None and new is not None:
            if old.GetBondType() != new.GetBondType():
                kind = "order_changed"
            elif change is not None:
                # Contradictory stored edits preclude a positive preservation claim.
                continue
            else:
                kind = "preserved"
        elif old is not None:
            if (not change or change.get("kind") != "broken"
                    or change.get("before", {}).get("order") != str(old.GetBondType())):
                continue
            if len(surviving) == 1:
                if change.get("after", {}).get("state_kind") != "endpoint_absent":
                    continue
                scope = "main_product_projection"
            kind = "broken"
        elif new is not None:
            kind = "formed"
        else:
            continue
        results[pair] = {
            "kind": kind, "observation_scope": scope, "evidence_status": "validated_supplied_mapping",
            "atom_maps": list(numbers),
            "reactant_positions": [before.positions[n] for n in numbers],
            "product_positions": [after.positions.get(n) for n in numbers],
            "before": str(old.GetBondType()) if old is not None else None,
            "after": str(new.GetBondType()) if new is not None else None,
            "bond_stereo_changed": old.GetStereo() != new.GetStereo() if kind == "preserved" else None,
        }
    return results
