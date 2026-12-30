"""Identify the proposed transformation with existing taxonomy and independent replay."""

from __future__ import annotations

from dataclasses import asdict, dataclass

from rdkit import Chem

from condition_recommender.conversion.identities import canonical_reaction_identity
from reactive_taxonomy import featurize_reaction
from reactive_taxonomy.chemistry.reaction_smiles import split_reaction_fields
from reactive_taxonomy.chemistry.source_mapping import assess_source_mapping

from .replay import replay
from .series import endpoints


@dataclass(frozen=True)
class Proposal:
    """A proposal can have exact structural evidence even outside the transfer domain."""

    reaction: str
    status: str
    edits: tuple[str, ...] = ()
    sites: tuple[str, ...] = ()
    warnings: tuple[str, ...] = ()
    origin: str = "inferred"


def analyze(reaction: str, mapped: str | None = None) -> Proposal:
    """Never use a conflicting or partial supplied assignment as an inferred one."""
    identity = canonical_reaction_identity(reaction)
    if not identity:
        return Proposal("", "invalid_structure")
    canonical = identity.canonical_reaction_smiles
    if any(product in identity.reactants for product in identity.products):
        return Proposal(canonical, "target_already_in_inputs")
    if identity.agents:
        return Proposal(canonical, "explicit_agents_require_review")
    if mapped is None and any(
        atom.GetAtomMapNum()
        for part in split_reaction_fields(reaction)
        if part
        for atom in Chem.MolFromSmiles(part).GetAtoms()
    ):
        mapped = reaction
    origin = "proposed_mapping" if mapped is not None else "inferred"
    if mapped is not None:
        issues = assess_source_mapping(canonical, mapped).issues
        if issues or canonical_reaction_identity(mapped) != identity:
            return Proposal(canonical, "mapping_conflict", warnings=issues, origin=origin)
    if len(identity.reactants) != 2 or len(identity.products) != 1:
        return Proposal(canonical, "outside_single_join", origin=origin)
    rxn = mapped or canonical
    analysis = featurize_reaction(rxn)
    core = analysis.reaction_core
    warnings = tuple(analysis.warnings)
    if not analysis.valid or not core or not analysis.reaction_signature:
        return Proposal(canonical, "unresolved", warnings=warnings, origin=origin)
    warnings += tuple(core.quality.review_reasons)
    if core.quality.blocking_reasons:
        return Proposal(
            canonical,
            "core_blocked",
            warnings=warnings + tuple(core.quality.blocking_reasons),
            origin=origin,
        )
    if mapped is not None and core.evidence != "validated_atom_mapping":
        return Proposal(canonical, "mapping_unverified", warnings=warnings, origin=origin)
    edits = tuple(sorted(core.edit_tokens))
    if core.event_count != 1 or sum(t.startswith("formed:") for t in edits) != 1:
        return Proposal(canonical, "outside_single_join", edits, warnings=warnings, origin=origin)
    try:
        anchors = endpoints(rxn, list(edits), [asdict(x) for x in core.atom_transitions])
        result = replay(dict(rxn=rxn, edits=edits, anchors=[(k, asdict(s)) for k, s in anchors]))
    except (ValueError, IndexError):
        return Proposal(canonical, "unresolved", edits, warnings=warnings, origin=origin)
    if result != "exact":
        return Proposal(canonical, "replay_" + result, edits, warnings=warnings, origin=origin)
    return Proposal(
        canonical, "replayed", edits, tuple(s.marked for _, s in anchors), warnings, origin
    )
