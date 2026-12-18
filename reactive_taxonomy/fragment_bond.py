"""Locate a requested product bond inside a retained fragment, without inferring maps."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Mapping, Sequence

from rdkit import Chem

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

    @property
    def target_site_ambiguous(self) -> bool:
        """A single query edge need not identify a unique edge on the target."""
        return self.target_embeddings_truncated or len(self.target_bond_options) != 1

    def source_pair(self, embedding: Sequence[int]) -> tuple[int, int]:
        """Resolve this edge in the original product component of one source match."""
        i, j = self.query_atoms
        return tuple(sorted((embedding[i], embedding[j])))


def locate_fragment_bond(
    query: FragmentQuery, target: FragmentTargetValidation, atoms: list[int],
) -> FragmentBondFocus:
    """Validate a connected feature query and enumerate the target sites it permits."""
    if query.query_format != "smiles":
        raise ValueError("required_formed_bond needs a connected SMILES query")
    if (not isinstance(atoms, list) or len(atoms) != 2
            or any(type(i) is not int or not 0 <= i < query.molecule.GetNumAtoms() for i in atoms)
            or atoms[0] == atoms[1] or query.molecule.GetBondBetweenAtoms(*atoms) is None):
        raise ValueError("required_formed_bond must be two bonded zero-based query atom indices")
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
    return FragmentBondFocus((i, j), tuple(sorted(options)), capped)


@dataclass(frozen=True)
class FragmentBondEvidence:
    """Whether a mapped formation identifies the requested site across alignments."""

    status: str
    match_indices: tuple[int, ...]


def classify_fragment_bond(
    query: FragmentQuery, focus: FragmentBondFocus, matches: Sequence[Mapping[str, Any]],
) -> FragmentBondEvidence:
    """Project validated source witnesses into query coordinates, retaining ambiguity.

    Never pool a witness from one embedding with a feature from another. An
    unresolved map cannot establish either formation or absence of formation.
    """
    aligned = []
    unresolved = False
    positions = tuple(range(query.molecule.GetNumAtoms()))
    for index, match in enumerate(matches):
        if not resolved_product_embedding(match):
            unresolved = True
            continue
        joins = project_formed_core_bonds(match, positions, query.molecule)
        if any(pair == focus.query_atoms for pair, _ in joins):
            aligned.append(index)
    if aligned:
        ambiguous = focus.target_site_ambiguous or len(aligned) != len(matches)
        return FragmentBondEvidence("ambiguous" if ambiguous else "formed", tuple(aligned))
    return FragmentBondEvidence("unresolved" if unresolved or not matches else "not_formed", ())
