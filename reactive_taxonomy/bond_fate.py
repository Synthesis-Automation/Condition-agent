"""Trace one explicitly selected input bond through a recorded reaction graph."""

from __future__ import annotations

from dataclasses import asdict, dataclass, replace
from typing import Any, Literal

from rdkit import Chem

from .chemistry.rdkit_utils import parse_smiles
from .chemistry.reaction_smiles import split_reaction_fields
from .reaction_edits import (
    EditNormalizationResult,
    reaction_atom_reference,
    resolve_structural_evidence,
)
from .reaction_models import (
    BondStateKind,
    ConnectivityObservationScope,
    ReactionAtomReference,
    ReactionComponent,
    ReactionEdit,
)
from .reaction_parser import ParsedReaction, parse_reaction_smiles

_Position = tuple[int, int]
_Side = Literal["reactant", "product"]
_Status = Literal["formed", "broken", "order_changed", "preserved", "unresolved"]


@dataclass(frozen=True)
class BondFateState:
    """Endpoint slots retain the caller's order, even across components."""

    side: _Side
    atom_1: ReactionAtomReference | None = None
    atom_2: ReactionAtomReference | None = None
    bond_index: int | None = None
    order: str | None = None
    state_kind: BondStateKind = "unknown"


@dataclass(frozen=True)
class BondFate:
    """One local connectivity decision. Preservation concerns bond order, not stereo."""

    side: _Side
    component_index: int
    atom_indices: tuple[int, int]
    before: BondFateState
    after: BondFateState
    evidence: str
    warnings: tuple[str, ...]
    status: _Status = "unresolved"
    observation_scope: ConnectivityObservationScope = "unresolved"
    reason: str | None = None
    edit: ReactionEdit | None = None
    confidence: float = 0.0
    schema_version: str = "bond_fate.v1"
    definition_version: str = "bond_fate.v1@1.0"

    def to_dict(self) -> dict[str, Any]:
        """Return JSON-ready data including the original atom and bond references."""
        return asdict(self)


def _state(
    side: _Side, components: tuple[ReactionComponent, ...],
    first: _Position | None, second: _Position | None,
) -> BondFateState:
    """Read the actual edge on this side without interpreting absent endpoints."""
    def atom(key: _Position | None) -> ReactionAtomReference | None:
        return reaction_atom_reference(components[key[0]], key[1]) if key else None

    state = BondFateState(side, atom(first), atom(second))
    if first is None or second is None:
        return state
    if first[0] == second[0]:
        molecule = parse_smiles(components[first[0]].input_smiles)
        bond = molecule.GetBondBetweenAtoms(first[1], second[1])
        if bond is not None:
            return replace(
                state, bond_index=bond.GetIdx(), order=str(bond.GetBondType()).upper(),
                state_kind="bond",
            )
    return replace(state, state_kind="no_bond")


def _correspondence(
    parsed: ParsedReaction, evidence: EditNormalizationResult,
) -> dict[_Position, _Position] | None:
    """Accept only a bijection onto the observed product heavy atoms."""
    def atoms(components: tuple[ReactionComponent, ...]) -> dict[_Position, Chem.Atom]:
        return {
            (c.component_index, a.GetIdx()): a
            for c in components for a in parse_smiles(c.input_smiles).GetAtoms()
        }

    left, right = atoms(parsed.reactants), atoms(parsed.products)
    if evidence.evidence == "validated_atom_mapping":
        # Map numbers are identities across sides, never offsets into a molecule.
        index = {a.GetAtomMapNum(): pos for pos, a in left.items() if a.GetAtomMapNum()}
        mapping = {
            index[a.GetAtomMapNum()]: pos for pos, a in right.items()
            if a.GetAtomMapNum() in index
        }
    else:
        mapping = {(r, i): (p, j) for r, i, p, j in evidence.atom_correspondence}
    destinations = set(mapping.values())
    if len(destinations) != len(mapping) or any(
        p not in destinations for p, a in right.items() if a.GetAtomicNum() > 1
    ):
        return None
    for r, p in mapping.items():
        if (left[r].GetAtomicNum() != right[p].GetAtomicNum()
                or left[r].GetIsotope() != right[p].GetIsotope()):
            return None
    return mapping


def _ambiguous_endpoint(
    state: BondFateState, components: tuple[ReactionComponent, ...],
) -> bool:
    """Edit consensus can collapse symmetry without identifying the selected atom."""
    for atom in (state.atom_1, state.atom_2):
        if atom is None:
            continue
        component = components[atom.component_index]
        if sum(c.canonical_smiles == component.canonical_smiles for c in components) > 1:
            return True
        ranks = tuple(Chem.CanonicalRankAtoms(parse_smiles(component.input_smiles), breakTies=False))
        if ranks.count(ranks[atom.atom_index]) != 1:
            return True
    return False


def _classify(
    result: BondFate, evidence: EditNormalizationResult,
) -> BondFate:
    """Require agreement between both drawings, normalized edits and their scope."""
    before, after = result.before, result.after
    if before.atom_1 is None or before.atom_2 is None:
        return replace(result, reason="unresolved_reactant_endpoints")
    pair = {before.atom_1, before.atom_2}
    graph = evidence.connectivity_edit_graph
    if graph is None:
        return replace(result, reason="missing_connectivity_evidence")
    edits = [e for e in evidence.edits if {e.atom_1, e.atom_2} == pair]
    transitions = [t for t in graph.bond_transitions if {t.atom_1, t.atom_2} == pair]
    if before.order and before.order == after.order and not edits and not transitions:
        scope = ("observed_product" if evidence.evidence == "validated_atom_mapping"
                 else "correspondence_inference")
        return replace(
            result, status="preserved", observation_scope=scope, confidence=evidence.confidence,
        )
    if len(edits) != 1 or len(transitions) != 1:
        return replace(result, reason="missing_or_ambiguous_edit")
    edit, transition = edits[0], transitions[0]
    if (edit.edit_type == "broken" and transition.observation_scope == "main_product_projection"
            and (after.atom_1 is None) != (after.atom_2 is None)):
        after = replace(after, state_kind="endpoint_absent")
    if (
        transition.observation_scope == "unresolved"
        or (before.state_kind, after.state_kind) not in {
            "formed": {("no_bond", "bond")},
            "broken": {("bond", "no_bond"), ("bond", "endpoint_absent")},
            "order_changed": {("bond", "bond")},
        }.get(edit.edit_type, set())
        or before.order == after.order
        or (edit.old_order, edit.new_order) != (before.order, after.order)
        or (transition.before_state.state_kind, transition.before_state.order)
        != (before.state_kind, before.order)
        or (transition.after_state.state_kind, transition.after_state.order)
        != (after.state_kind, after.order)
    ):
        return replace(result, reason="inconsistent_bond_evidence")
    return replace(
        result, status=edit.edit_type, edit=edit, observation_scope=transition.observation_scope,
        confidence=transition.confidence, after=after,
    )


def bond_fate(
    reaction_smiles: str, *, side: str, component_index: int, atom_indices: tuple[int, int],
) -> BondFate:
    """Trace a drawn bond using zero-based RDKit indices in one original component.

    Invalid selections raise ValueError. Missing, ambiguous or contradictory
    chemistry returns unresolved. Projected loss only describes the reported
    product. No omitted byproduct, stoichiometric copy or atom map is invented.
    """
    if side not in ("reactant", "product"):
        raise ValueError("side must be reactant or product")
    if not isinstance(reaction_smiles, str) or any(
        part and not all(part.split(".")) for part in split_reaction_fields(reaction_smiles)
    ):
        raise ValueError("Expected reaction SMILES without empty components")
    parsed = parse_reaction_smiles(reaction_smiles, include_molecular_interpretation=False)
    if not parsed.valid:
        raise ValueError(parsed.error or "Invalid reaction SMILES")
    components = parsed.reactants if side == "reactant" else parsed.products
    if type(component_index) is not int or not 0 <= component_index < len(components):
        raise ValueError("component_index must identify an original component on this side")
    molecule = parse_smiles(components[component_index].input_smiles)
    if (
        not isinstance(atom_indices, (tuple, list)) or len(atom_indices) != 2
        or any(type(i) is not int or not 0 <= i < molecule.GetNumAtoms() for i in atom_indices)
        or atom_indices[0] == atom_indices[1]
        or molecule.GetBondBetweenAtoms(*atom_indices) is None
    ):
        raise ValueError("atom_indices must be two bonded zero-based component atom indices")
    first, second = ((component_index, i) for i in atom_indices)
    selected = _state(side, components, first, second)
    evidence = resolve_structural_evidence(parsed.reactants, parsed.products)
    result = BondFate(
        side, component_index, tuple(atom_indices),
        selected if side == "reactant" else BondFateState("reactant"),
        selected if side == "product" else BondFateState("product"),
        evidence.evidence, tuple(sorted(set(parsed.warnings + evidence.warnings))),
    )
    if not evidence.valid or not evidence.edits or evidence.edit_hypotheses:
        return replace(result, reason=evidence.evidence)
    mapping = _correspondence(parsed, evidence)
    if mapping is None:
        return replace(result, reason="incomplete_product_correspondence")
    if side == "reactant":
        other = _state("product", parsed.products, mapping.get(first), mapping.get(second))
        traced = replace(result, after=other)
    else:
        reverse = {p: r for r, p in mapping.items()}
        other = _state("reactant", parsed.reactants, reverse.get(first), reverse.get(second))
        traced = replace(result, before=other)
    if evidence.atom_correspondence and (
        _ambiguous_endpoint(traced.before, parsed.reactants)
        or _ambiguous_endpoint(traced.after, parsed.products)
    ):
        return replace(result, reason="ambiguous_endpoint_correspondence")
    return _classify(traced, evidence)
