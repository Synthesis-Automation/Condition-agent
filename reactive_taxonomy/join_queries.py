"""Prepare focused, product-side precedent requests for proposed construction bonds."""

from __future__ import annotations

from typing import Any

from rdkit import Chem

from .fragment_bond import FragmentBondFocus, locate_fragment_bond
from .fragment_search import compile_fragment_query, indexed_product, validate_fragment_target
from .search_fragments import (
    _closure, _neighborhood, _ring_systems, search_fragment_policy, suggest_search_fragments,
)


def _validated_focus(
    target: str, selected: set[int], edge: tuple[int, int],
) -> tuple[str, FragmentBondFocus] | None:
    """Reindex the edge after fragment serialization and check the actual search semantics."""
    try:
        candidate, = suggest_search_fragments(target, selected_atom_ids=sorted(selected)).candidates
        query = compile_fragment_query(candidate.query)
        validation = validate_fragment_target(query, target)
        indices = [candidate.query_atom_target_ids.index(i) for i in edge]
        focus = locate_fragment_bond(query, validation, indices)
    except ValueError:
        # A cropped graph can lose stereo, or exceed the index query limits.
        return None
    if edge not in focus.target_bond_options:
        return None
    return candidate.query, focus


def _local_atoms(
    mol: Chem.Mol, edge: tuple[int, int], rings: tuple[frozenset[int], ...], radius: int,
) -> set[int]:
    """Retain the first shell and substituents on rings containing either endpoint."""
    ends = set(edge)
    selected = _neighborhood(mol, ends, radius)
    for ring in rings:
        if ends.intersection(ring):
            selected.update(ring)
            # Keep nearby handles without following every substituent into a remote ring.
            selected.update(n.GetIdx() for i in ring for n in mol.GetAtomWithIdx(i).GetNeighbors()
                            if not n.IsInRing())
    return _closure(mol, selected, rings)


def join_queries(product_smiles: str, product_bonds: list[list[int]]) -> list[dict[str, Any]]:
    """Suggest search_fragment_precedents arguments for proposed step-product joins.

    Indices refer to the parsed input product. A query must recover its intended
    edge. If cropping introduces alternative placements, keep the full product.
    Equivalent placements under whole-product symmetry remain ambiguous in the
    search. A shared lookup is a lead only and cannot establish multiple edits.
    Unsupported queries are omitted. No search is performed.
    """
    policy = search_fragment_policy()
    if not isinstance(product_smiles, str) or not isinstance(product_bonds, list):
        raise ValueError("Provide product SMILES and a list of product bonds")
    target, order = indexed_product(product_smiles)
    mol = Chem.MolFromSmiles(target)
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("Provide a connected step product")
    if mol.GetNumAtoms() > policy["max_target_atoms"]:
        return []
    positions = {source: i for i, source in enumerate(order)}
    rings = _ring_systems(mol)
    whole = set(positions)
    seen: set[tuple[int, int]] = set()
    requests = []
    for bond in product_bonds:
        if (not isinstance(bond, list) or len(bond) != 2
                or any(type(i) is not int or i not in positions for i in bond)):
            raise ValueError("Expected two zero-based product atom indices per bond")
        i, j = sorted(positions[n] for n in bond)
        if i == j or mol.GetBondBetweenAtoms(i, j) is None:
            raise ValueError("Product bond indices must identify bonded atoms")
        edge = (i, j)
        if edge in seen:
            continue
        atoms = _local_atoms(mol, edge, rings, policy["context_radius"])
        choice = _validated_focus(target, atoms, edge)
        if atoms != whole and (choice is None or choice[1].target_site_ambiguous):
            full = _validated_focus(target, whole, edge)
            if (choice is None or choice[1].target_embeddings_truncated or full is None
                    or choice[1].target_bond_options != full[1].target_bond_options):
                choice = full
        if choice is None:
            continue
        expression, focus = choice
        seen.update(focus.target_bond_options)
        requests.append({
            "target_smiles": target, "query": expression,
            "required_formed_bond": list(focus.query_atoms), "limit": 4,
        })
    return requests
