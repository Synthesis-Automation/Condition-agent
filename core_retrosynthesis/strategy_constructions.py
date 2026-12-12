"""Explore distinct mapped scaffold constructions without changing admission."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, replace
from typing import Any

from rdkit import Chem

from reactive_taxonomy import featurize_reaction
from reactive_taxonomy.disconnection_focus import (
    check_disconnection_bond,
    prepare_disconnection_focus,
)
from reactive_taxonomy.fragment_search import indexed_product
from reactive_taxonomy.strategic_complexity import load_strategic_complexity_definition

from .chemistry import canonical_smiles, digest, split_reaction_smiles
from .generic_models import GenericDisconnectionCandidate, StrategyProposal
from .route_constructions import _marked_bonds


@dataclass(frozen=True)
class _Construction:
    """Verified core edges of a single representative, in canonical target order."""

    status: str
    bond_ids: tuple[str, ...] = ()
    target_atom_pairs: tuple[tuple[int, int], ...] = ()


@dataclass(frozen=True)
class ConstructionDiversity:
    """Describe the selected strategies and any shortfall in distinct cuts."""

    selections: tuple[_Construction, ...]
    group_sizes: tuple[int, ...]
    goal: int
    considered: int

    @property
    def distinct_count(self) -> int:
        """Count only verified constructions, collapsing equivalent target sites."""
        return len({cut.bond_ids for cut in self.selections if cut.bond_ids})

    @property
    def complete(self) -> bool:
        """Stop when the baseline and all remaining slots have been filled."""
        return bool(self.selections) and self.distinct_count >= self.goal

    def to_dict(self) -> dict[str, Any]:
        """Report rank-aligned proposal evidence without inventing route support."""
        first_ranks = {}
        for rank, cut in enumerate(self.selections, 1):
            if cut.bond_ids:
                first_ranks.setdefault(cut.bond_ids, rank)
        return {
            "definition_version": "single_step_construction_diversity.v1",
            "atom_id_scope": "zero_based_canonical_smiles",
            "considered_strategy_count": self.considered,
            "distinct_construction_count": self.distinct_count,
            "construction_goal": self.goal,
            "stop_reason": "slots_filled" if self.complete else "bounded_search_exhausted",
            "selections": [
                {
                    "strategy_rank": rank,
                    "baseline": rank == 1,
                    "status": cut.status,
                    "construction_first_rank": first_ranks.get(cut.bond_ids),
                    "bond_ids": list(cut.bond_ids),
                    "target_atom_pairs": [list(pair) for pair in cut.target_atom_pairs],
                    "same_construction_strategy_count": count,
                }
                for rank, (cut, count) in enumerate(zip(self.selections, self.group_sizes), 1)
            ],
        }


def _verified_construction(
    candidate: GenericDisconnectionCandidate, minimum_atoms: int,
) -> _Construction:
    """Verify formed edges with the focused-search gates and the route bond identity.

    Count a ring closure or a join between two substantive contributors. A
    peripheral edit accompanying a scaffold join cannot create a new group.
    """
    unresolved = _Construction("unresolved")
    if "reject" in (candidate.precursor_compatibility_disposition,
                     candidate.reaction_compatibility_disposition):
        return _Construction("compatibility_rejected")
    trace = candidate.strategic_complexity
    if trace is None or trace.evidence != "mapped_atom_correspondence":
        return unresolved
    if trace.strategic_class not in {"ring_construction", "scaffold_split"}:
        return _Construction("non_core")
    reaction = candidate.condition_query_reaction_smiles
    sides = split_reaction_smiles(reaction)
    if not sides or canonical_smiles(sides[0]) != candidate.precursor_smiles:
        return unresolved
    left, right = sides
    if canonical_smiles(right) != candidate.target_smiles:
        return unresolved
    target, order = indexed_product(right)
    product = Chem.MolFromSmiles(right)
    maps = tuple(product.GetAtomWithIdx(i).GetAtomMapNum() for i in order)
    indices = {number: i for i, number in enumerate(maps)}
    observation = featurize_reaction(reaction).observation
    if observation is None or target != candidate.target_smiles:
        return unresolved
    contributors = {}
    for component in Chem.GetMolFrags(Chem.MolFromSmiles(left), asMols=True):
        retained = frozenset(a.GetAtomMapNum() for a in component.GetAtoms()
                             if a.GetAtomicNum() > 1 and a.GetAtomMapNum() in indices)
        for number in retained:
            contributors[number] = retained
    molecule = Chem.MolFromSmiles(target)
    labels = _marked_bonds(molecule)
    bonds = {}
    for edit in observation.edits:
        if edit.edit_type != "formed" or edit.atom_2 is None:
            continue
        a, b = edit.atom_1.atom_map_number, edit.atom_2.atom_map_number
        if a not in contributors or b not in contributors:
            return unresolved
        pair = tuple(sorted((indices[a], indices[b])))
        bond = molecule.GetBondBetweenAtoms(*pair)
        if bond is None:
            return unresolved
        if not bond.IsInRing() and (
            contributors[a] == contributors[b]
            or min(len(contributors[a]), len(contributors[b])) < minimum_atoms
        ):
            continue
        focus = prepare_disconnection_focus(target, pair, target)
        check = check_disconnection_bond(focus, reaction, maps, observation=observation)
        if check.status != "verified":
            return unresolved
        bonds[pair] = digest("TARGETBOND1", target, labels[bond.GetIdx()])
    if not bonds:
        return unresolved
    return _Construction("verified", tuple(sorted(set(bonds.values()))), tuple(sorted(bonds)))


class ConstructionSelector:
    """Keep the original best strategy and prefer distinct verified scaffold cuts."""

    def __init__(self) -> None:
        policy = load_strategic_complexity_definition()["retrosynthetic_reduction"]
        self._minimum_atoms = int(policy["minimum_substantive_fragment_heavy_atoms"])
        self._cuts: dict[str, tuple[GenericDisconnectionCandidate, _Construction]] = {}

    def select(
        self, baseline: tuple[StrategyProposal, ...], groups: tuple[StrategyProposal, ...],
        limit: int,
    ) -> tuple[tuple[StrategyProposal, ...], ConstructionDiversity]:
        """Use existing rank for representatives and for filling any spare slots."""
        ordered = {item.strategy_id: item for item in baseline}
        for group in groups:
            ordered.setdefault(group.strategy_id, group)
        selected = []
        remaining = []
        counts = Counter()
        for key, group in ordered.items():
            # STRAT1 deliberately omits precursor handles. Never let a new
            # representative inherit a different realization's mapped witness.
            representative = group.representative
            if key not in self._cuts or self._cuts[key][0] != representative:
                self._cuts[key] = (
                    representative, _verified_construction(representative, self._minimum_atoms)
                )
            cut = self._cuts[key][1].bond_ids
            if not selected or (cut and not counts[cut]):
                selected.append(group)
            else:
                remaining.append(group)
            if cut:
                counts[cut] += 1
        choices = tuple(
            replace(item, strategy_rank=i)
            for i, item in enumerate((selected + remaining)[:limit], 1)
        )
        cuts = tuple(self._cuts[choice.strategy_id][1] for choice in choices)
        goal = limit - int(bool(cuts) and not cuts[0].bond_ids)
        return choices, ConstructionDiversity(
            cuts, tuple(counts[cut.bond_ids] for cut in cuts), goal, len(ordered),
        )
