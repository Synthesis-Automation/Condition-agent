"""Choose a small set of exact, ring-preserving queries for analogue searches."""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from typing import Any

from rdkit import Chem

from .construction_sites import Bond, Sites, construction_sites
from .fragment_search import compile_fragment_query, fragment_embeddings, fragment_search_policy, indexed_product
from .search_fragments import (
    _closure, _identity, _materialize, _neighborhood, _ring_systems, _scaffold_atoms, search_fragment_policy,
)


@dataclass(frozen=True)
class AnalogueCore:
    """A search suggestion. Bond indices use the submitted target, draft positions start at zero."""

    core_smiles: str
    kind: str
    atom_count: int
    strategic_bonds: tuple[Bond, ...]
    covered_drafts: tuple[int, ...]
    alignment_count: int
    definition_version: str = "analogue_core_selection.v1"

    def to_dict(self) -> dict[str, Any]:
        """Serialize query coverage without making a claim about a synthetic route."""
        return {
            "core_smiles": self.core_smiles, "kind": self.kind, "atom_count": self.atom_count,
            "strategic_bonds": [list(edge) for edge in self.strategic_bonds],
            "covered_drafts": list(self.covered_drafts), "alignment_count": self.alignment_count,
            "definition_version": self.definition_version,
        }


def _drafts(mol: Chem.Mol, groups: Iterable[Iterable[Sequence[int]]]) -> tuple[Sites, ...]:
    """Accept empty histories and validate any provided target joins before projection."""
    if not isinstance(groups, Iterable) or isinstance(groups, (str, bytes)):
        raise ValueError("Provide draft joins grouped by route")
    result = []
    for group in groups:
        if not isinstance(group, Iterable) or isinstance(group, (str, bytes)):
            raise ValueError("Provide draft joins grouped by route")
        edges = set()
        for edge in group:
            if (not isinstance(edge, (tuple, list)) or len(edge) != 2 or edge[0] == edge[1]
                    or any(type(i) is not int or not 0 <= i < mol.GetNumAtoms() for i in edge)
                    or mol.GetBondBetweenAtoms(*edge) is None):
                raise ValueError("Each draft join must identify a bond in the submitted target")
            edges.add(tuple(sorted(edge)))
        result.append(frozenset(edges))
    return tuple(result)


def _regions(
    mol: Chem.Mol, rings: tuple[frozenset[int], ...], strategic: Sites, policy: dict[str, Any],
) -> Iterable[tuple[str, set[int]]]:
    """Avoid cropping either side of an acyclic join to a one-atom attachment."""
    for ring in rings:
        yield "ring_system", set(ring)
    scaffold = _scaffold_atoms(mol)
    if scaffold:
        yield "scaffold", scaffold
    for ring in rings:
        yield "core_with_context", _neighborhood(mol, set(ring), policy["context_radius"])
    for edge in sorted(strategic):
        if not mol.GetBondBetweenAtoms(*edge).IsInRing():
            yield "functional_region", _neighborhood(mol, set(edge), policy["region_radius"])
    yield "whole_target", set(range(mol.GetNumAtoms()))


def _complete(mol: Chem.Mol, atoms: set[int], rings: tuple[frozenset[int], ...]) -> set[int]:
    """Keep N substitution when cropping a pyrrolic ring would change valence."""
    while True:
        atoms = _closure(mol, atoms, rings)
        needed = {
            neighbor.GetIdx() for i in atoms
            if (atom := mol.GetAtomWithIdx(i)).GetIsAromatic() and atom.GetAtomicNum() == 7
            for neighbor in atom.GetNeighbors()
        }
        if needed <= atoms:
            return atoms
        atoms.update(needed)


def _project(expression: str, target: Chem.Mol, maximum: int) -> tuple[tuple[Bond, ...], int]:
    """An edge cannot be called substantial if another placement makes it peripheral."""
    query = compile_fragment_query(expression)
    matches, capped = fragment_embeddings(query, target, maximum=maximum)
    if capped or not matches:
        return (), 0
    strategic = construction_sites(expression).strategic
    usable, peripheral = set(), set()
    for bond in query.molecule.GetBonds():
        i, j = sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
        bucket = usable if (i, j) in strategic else peripheral
        bucket.update(tuple(sorted((m[i], m[j]))) for m in matches)
    return tuple(sorted(usable - peripheral)), len(matches)


def select_analogue_cores(
    target_smiles: str, *, limit: int = 4, draft_joins: Iterable[Iterable[Sequence[int]]] = (),
) -> tuple[AnalogueCore, ...]:
    """Choose up to four complementary queries, never relaxing stereo or ring topology.

    Optional joins are grouped by draft in submitted target atom coordinates.
    Coverage means that a query can examine at least one strategic join of a
    draft. It does not imply a unique placement, a complete history or a
    precedent. Structural priority affects query order only.
    """
    if type(limit) is not int or not 1 <= limit <= 4:
        raise ValueError("limit must be an integer from 1 through 4")
    if (not isinstance(target_smiles, str) or not target_smiles or len(target_smiles) > 4000
            or not target_smiles.isascii() or any(
                c.isspace() or not c.isprintable() or c in "|~" for c in target_smiles
            )):
        raise ValueError("Use plain target SMILES without a name or extended annotations")
    original = Chem.MolFromSmiles(target_smiles)
    if original is None or any(a.GetAtomMapNum() or a.GetNumRadicalElectrons() for a in original.GetAtoms()):
        raise ValueError("Use an unmapped, closed-shell target")
    canonical, _ = indexed_product(target_smiles)
    mol = Chem.MolFromSmiles(canonical)
    strategic = construction_sites(canonical).strategic
    history = _drafts(original, draft_joins)
    if not strategic:
        return ()
    prior = frozenset().union(*history)
    policy = search_fragment_policy()
    search = fragment_search_policy()
    rings = _ring_systems(mol)
    target_id = _identity("SFT1:", canonical)
    choices: dict[str, tuple[AnalogueCore, int]] = {}
    seen = set()
    for kind, seed in _regions(mol, rings, strategic, policy):
        selected = frozenset(_complete(mol, seed, rings))
        if selected in seen or len(selected) > search["max_query_atoms"]:
            continue
        if len(seen) == policy["max_proposals"]:
            break
        seen.add(selected)
        if len(selected) == mol.GetNumAtoms():
            kind = "whole_target"
        try:
            candidate = _materialize(mol, set(selected), kind, target_id, policy)
        except ValueError:
            # Cropping can erase a stereocenter by making two substituents equal.
            continue
        if candidate.query in choices:
            continue
        bonds, count = _project(candidate.query, original, search["max_embeddings"])
        if not bonds:
            continue
        covered = tuple(i for i, group in enumerate(history) if not group.isdisjoint(bonds))
        core = AnalogueCore(candidate.query, kind, len(selected), bonds, covered, count)
        choices[candidate.query] = core, candidate.structural_priority

    chosen: list[AnalogueCore] = []
    explored: set[Bond] = set()

    def priority(item: tuple[AnalogueCore, int]) -> tuple:
        core, specificity = item
        fresh = set(core.strategic_bonds) - prior - explored
        repeated = any(c.strategic_bonds == core.strategic_bonds for c in chosen)
        return (
            not fresh, repeated, -len(core.covered_drafts), core.kind == "whole_target",
            specificity == 0, policy["kind_order"].index(core.kind),
            core.alignment_count, core.atom_count, -specificity, core.core_smiles,
        )

    while choices and len(chosen) < limit:
        best, _ = min(choices.values(), key=priority)
        chosen.append(best)
        explored.update(best.strategic_bonds)
        del choices[best.core_smiles]
    return tuple(chosen)
