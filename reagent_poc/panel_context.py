"""Discover and restrict Roche observations before scoring an HTE panel."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from typing import TYPE_CHECKING

from .behavior import ROCHE_ROLES, BehaviorIndex, ContextSupport
from .screens import Context

if TYPE_CHECKING:
    from condition_recommender.hte_context import ReactionHandles


@dataclass(frozen=True)
class CatalystSystem:
    """Literal catalyst and ligand labels from the same source wells."""

    catalyst: str
    ligand: str
    wells: int
    reference_wells: int


@dataclass(frozen=True)
class PanelContextChoice:
    """An observed partner pair and its optional fixed background systems."""

    reaction: str
    partners: tuple[str, str]
    wells: int
    reference_wells: int
    systems: tuple[CatalystSystem, ...]


@dataclass(frozen=True)
class PanelContexts:
    """Available labels in the verified screen, scoped by role and precursor."""

    available: bool
    reason: str
    choices: tuple[PanelContextChoice, ...]
    role: str
    precursor: str
    reference_id: str
    reaction_smiles: str
    handles: ReactionHandles | None
    source_sha256: str | None
    schema_version: str = "reagent_hte_contexts.v1"


@dataclass(frozen=True)
class PanelContext:
    """Requested evidence scope and actual source support, before ranking."""

    reaction_smiles: str
    reaction: str
    partners: tuple[str, ...]
    catalyst: str
    ligand: str
    handles: ReactionHandles | None
    matched_contexts: int
    matches: tuple[Context, ...]
    wells: int
    reference_wells: int
    schema_version: str = "reagent_hte_context.v1"


def _handles(smiles: str) -> ReactionHandles | None:
    if (
        not isinstance(smiles, str)
        or len(smiles) > 4096
        or (smiles and not smiles.strip())
    ):
        raise ValueError("Provide a reaction SMILES of at most 4096 characters.")
    if not smiles:
        return None
    from condition_recommender.hte_context import reaction_handles

    return reaction_handles(smiles.strip())


def _matching(
    index: BehaviorIndex | None,
    role: str,
    reference_id: str,
    precursor: str,
    handles: ReactionHandles | None,
) -> tuple[ContextSupport, ...]:
    if not index:
        return ()
    records = index.context_support(role, reference_id, precursor or None)
    if not handles:
        return records
    compatible = {
        pair
        for pair in {r.key.pair for r in records}
        if handles.matches(pair.reaction, pair.partners)
    }
    return tuple(r for r in records if r.key.pair in compatible)


def context_menu(
    index: BehaviorIndex | None,
    role: str,
    reference_id: str,
    precursor: str,
    reaction_smiles: str,
) -> PanelContexts:
    """List observed choices with and without reference support, strongest first."""
    handles = _handles(reaction_smiles)
    groups = defaultdict(list)
    for r in _matching(index, role, reference_id, precursor, handles):
        groups[r.key.pair].append(r)
    choices = []
    for pair, rows in groups.items():
        systems = tuple(
            sorted(
                (
                    CatalystSystem(
                        r.key.catalyst, r.key.ligand, r.wells, r.reference_wells
                    )
                    for r in rows
                    if r.key.catalyst
                ),
                key=lambda s: (-s.reference_wells, -s.wells, s.catalyst, s.ligand),
            )
        )
        choices.append(
            PanelContextChoice(
                pair.reaction,
                pair.partners,
                sum(r.wells for r in rows),
                sum(r.reference_wells for r in rows),
                systems,
            )
        )
    choices.sort(key=lambda c: (-c.reference_wells, -c.wells, c.reaction, c.partners))
    reason = ""
    if role == "ligand" and not precursor:
        reason = "Choose a precursor to compare reported complexes. Free ligands have no Roche evidence."
    elif role not in ROCHE_ROLES:
        reason = "No dedicated Roche field for this role. Only structural picks are available."
    elif index is None:
        reason = "The Roche screen is unavailable. Only structural picks are available."
    elif not choices:
        reason = "No matching Roche partner pairs. Only structural picks are available."
    return PanelContexts(
        index is not None,
        reason,
        tuple(choices),
        role,
        precursor,
        reference_id,
        reaction_smiles.strip(),
        handles,
        index.source_sha256 if index else None,
    )


def scope_evidence(
    index: BehaviorIndex | None,
    role: str,
    reference_id: str,
    precursor: str,
    *,
    reaction_smiles: str = "",
    reaction: str = "",
    partners: tuple[str, ...] = (),
    catalyst: str = "",
    ligand: str = "",
) -> tuple[BehaviorIndex | None, PanelContext | None]:
    """Apply the intersection of structural and reported filters, never a union."""
    if not all(
        isinstance(s, str) and (not s or s.strip())
        for s in (reaction, catalyst, ligand)
    ):
        raise ValueError("Provide the original nonblank Roche labels.")
    if (
        not isinstance(partners, (tuple, list))
        or len(partners) not in (0, 2)
        or not all(isinstance(p, str) and p.strip() for p in partners)
    ):
        raise ValueError("Supply both partner labels from a reported context.")
    if bool(reaction) != bool(partners):
        raise ValueError("Select the source reaction and both partner labels together.")
    if (catalyst or ligand) and (role == "ligand" or not catalyst or not reaction):
        raise ValueError(
            "Choose a reported catalyst system within a base, solvent, coupling reagent or additive context."
        )
    handles = _handles(reaction_smiles)
    if not reaction and not handles:
        return index, None
    pair = Context.of(reaction, *partners) if reaction else None
    if pair and handles and not handles.matches(pair.reaction, pair.partners):
        raise ValueError(
            "The reported partner labels conflict with the reaction graph or lack an exact mapping."
        )
    records = tuple(
        r
        for r in _matching(index, role, reference_id, precursor, handles)
        if (pair is None or r.key.pair == pair)
        and (not catalyst or (r.key.catalyst, r.key.ligand) == (catalyst, ligand))
    )
    if pair and not records:
        raise ValueError(
            "No such reported context for this role, precursor and catalyst system. Check the context menu."
        )
    matches = tuple(
        sorted({r.key.pair for r in records}, key=lambda p: (p.reaction, p.partners))
    )
    selected = PanelContext(
        reaction_smiles.strip(),
        pair.reaction if pair else "",
        pair.partners if pair else (),
        catalyst,
        ligand,
        handles,
        len(matches),
        matches,
        sum(r.wells for r in records),
        sum(r.reference_wells for r in records),
    )
    if index is not None:
        index = index.restrict(
            role, precursor or None, frozenset(r.key for r in records)
        )
    return index, selected
