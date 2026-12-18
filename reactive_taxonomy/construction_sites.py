"""Compare strategic joins on one target while preserving their relative positions."""

from __future__ import annotations

from dataclasses import dataclass

from rdkit import Chem

from .strategic_complexity import load_strategic_complexity_definition

Bond = tuple[int, int]
Sites = frozenset[Bond]
_MAX_SYMMETRIES = 512


@dataclass(frozen=True)
class SiteDifference:
    """Only edges exclusive under every best joint alignment distinguish proposals."""

    relation: str
    left_only: Sites = frozenset()
    right_only: Sites = frozenset()
    shared: Sites = frozenset()
    ambiguous: bool = False


@dataclass(frozen=True)
class ConstructionSites:
    """Strategic sites and all symmetry-preserving permutations for a fixed target."""

    strategic: Sites
    symmetries: tuple[tuple[int, ...], ...]

    def compare(self, left: Sites, right: Sites) -> SiteDifference:
        """Align whole sets, abstaining on incomplete symmetry enumeration or nested scopes."""
        if not self.symmetries or not left or not right:
            return SiteDifference("indeterminate")
        # Work in each route's original target coordinates. Independent per-bond
        # canonicalization would collapse distinct placements in a symmetric ring.
        options: set[tuple[Sites, Sites]] = set()
        best = -1
        for match in self.symmetries:
            placement = {edge: tuple(sorted((match[edge[0]], match[edge[1]]))) for edge in right}
            common = left.intersection(placement.values())
            if len(common) > best:
                best = len(common)
                options.clear()
            if len(common) == best:
                options.add((left - common, frozenset(e for e, v in placement.items() if v not in common)))
        removed = frozenset.intersection(*(a for a, _ in options))
        added = frozenset.intersection(*(b for _, b in options))
        shared = left - frozenset.union(*(a for a, _ in options))
        if best == len(left) == len(right):
            relation = "same_construction"
        elif best == min(len(left), len(right)):
            relation = "nested_scope"
        elif removed and added:
            relation = "different_construction"
        else:
            relation = "indeterminate"
        return SiteDifference(relation, removed, added, shared, len(options) > 1)


def construction_sites(target_smiles: str) -> ConstructionSites:
    """Keep ring joins and splits yielding two substantive heavy-atom fragments."""
    molecule = Chem.MolFromSmiles(target_smiles)
    if molecule is None or not molecule.GetNumAtoms() or len(Chem.GetMolFrags(molecule)) != 1:
        raise ValueError("A single connected target is required")
    if molecule.GetNumAtoms() > 144 or any(a.GetAtomicNum() == 0 for a in molecule.GetAtoms()):
        raise ValueError("Supply a concrete target with at most 144 atoms")
    policy = load_strategic_complexity_definition()["retrosynthetic_reduction"]
    minimum = policy["minimum_substantive_fragment_heavy_atoms"]
    sites = set()
    for bond in molecule.GetBonds():
        i, j = sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
        if not bond.IsInRing():
            opened = Chem.RWMol(molecule)
            opened.RemoveBond(i, j)
            if any(sum(molecule.GetAtomWithIdx(n).GetAtomicNum() > 1 for n in group) < minimum
                   for group in Chem.GetMolFrags(opened)):
                continue
        sites.add((i, j))
    fits = molecule.GetSubstructMatches(
        molecule, useChirality=True, uniquify=False, maxMatches=_MAX_SYMMETRIES + 1,
    )
    return ConstructionSites(frozenset(sites), fits if len(fits) <= _MAX_SYMMETRIES else ())
