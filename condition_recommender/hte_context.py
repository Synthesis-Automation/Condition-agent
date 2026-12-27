"""Match two graph-bound reaction partners to exact screen-label signatures."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from functools import lru_cache
from hashlib import sha256
import json

from reactive_taxonomy import (
    SourceLabelMapping,
    featurize_reaction,
    load_contextual_source_label_mappings,
    load_source_label_mappings,
    resolve_source_label,
)
from reactive_taxonomy.reaction_graph import (
    ReactionGraphEdit,
    reaction_graph_from_analysis,
)
from reactive_taxonomy.reaction_models import ReactionHintParticipant


@lru_cache(maxsize=1)
def _crosswalk() -> tuple[tuple[SourceLabelMapping, ...], frozenset[str], str]:
    """Include contextual overrides and their source names in crosswalk provenance."""
    rows = {
        **{("", k): v for k, v in load_source_label_mappings().items()},
        **load_contextual_source_label_mappings(),
    }
    data = [(key, asdict(rows[key])) for key in sorted(rows)]
    digest = sha256(json.dumps(data, sort_keys=True).encode()).hexdigest()
    exact = tuple(m for m in rows.values() if m.signature_scope == "exact")
    branched = frozenset(m.canonical_signature for m in exact if m.alpha_branched)
    return exact, branched, "sha256:" + digest


def _matches(site: ReactionHintParticipant, label: SourceLabelMapping) -> bool:
    if (
        label.mapping_status == "unresolved"
        or label.signature_scope != "exact"
        or label.canonical_signature != site.canonical_signature
    ):
        return False
    if (
        label.center_substitution_class
        and label.center_substitution_class != site.center_substitution_class
    ):
        return False
    if (
        label.attachment_carbon_class
        and label.attachment_carbon_class not in site.attachment_carbon_classes
    ):
        return False
    branch = label.alpha_branched
    if branch is None and label.canonical_signature in _crosswalk()[1]:
        # Where the source distinguishes alpha-branching, keep the plain and
        # qualified bins disjoint. Unknown graph qualifiers cannot select either.
        branch = False
    return branch is None or branch is site.alpha_branched


@dataclass(frozen=True)
class ReactionHandles:
    """Observed graph change and partner sites. Names only disambiguate source labels."""

    signature_id: str
    participants: tuple[ReactionHintParticipant, ReactionHintParticipant]
    formed_bond: ReactionGraphEdit
    evidence_quality: str
    warnings: tuple[str, ...]
    definition_versions: tuple[tuple[str, str], ...]
    schema_version: str = "hte_reaction_handles.v1"

    @property
    def signatures(self) -> tuple[str, str]:
        """Return the sorted site signatures without dropping the stored qualifiers."""
        a, b = self.participants
        return a.canonical_signature, b.canonical_signature

    def matches(self, reaction: str, partners: tuple[str, str]) -> bool:
        """Require one-to-one site correspondence in either source-column order."""
        if len(partners) != 2 or not all(partners):
            return False
        a, b = self.participants
        x, y = (
            resolve_source_label(p, source_reaction_type=reaction) for p in partners
        )
        return (_matches(a, x) and _matches(b, y)) or (
            _matches(a, y) and _matches(b, x)
        )


def reaction_handles(reaction_smiles: str) -> ReactionHandles:
    """Project one supported intermolecular event without using a family name."""
    if not isinstance(reaction_smiles, str) or not reaction_smiles.strip():
        raise ValueError(
            "Provide a complete reaction SMILES with reactants and product."
        )
    analysis = featurize_reaction(reaction_smiles.strip())
    if not analysis.valid:
        raise ValueError(
            f"Check the reaction SMILES ({analysis.error or 'invalid input'})."
        )
    graph = reaction_graph_from_analysis(analysis)
    signature = analysis.reaction_signature
    if (
        graph.status != "resolved"
        or not signature
        or signature.completeness.status != "verified"
    ):
        raise ValueError(
            f"Cannot verify reaction edits ({analysis.evidence_quality}). "
            "Check missing reactants, ambiguous sites and conflicting atom maps."
        )
    formed = [(i, e) for i, e in enumerate(graph.edits) if e.edit_type == "formed"]
    if (
        signature.event_scope != "single_event"
        or signature.topology.reaction_scope != "intermolecular"
        or len(formed) != 1
        or len(graph.partners) != 2
    ):
        raise ValueError(
            "Choose one intermolecular reaction forming one bond between two partners."
        )
    index, bond = formed[0]
    endpoints = {
        a.component_index: a.atom_index
        for a in (bond.atom_1, bond.atom_2)
        if a and a.side == "reactant"
    }
    hints = (
        analysis.interpretation.reaction_type_hints if analysis.interpretation else ()
    )
    candidates = [
        h
        for h in hints
        if not h.warnings
        and index in h.matched_edit_indices
        and len(h.participants) == 2
        and len(endpoints) == 2
        and {p.component_index for p in h.participants} == endpoints.keys()
        and all(
            endpoints[p.component_index] in p.active_atom_indices
            for p in h.participants
        )
    ]
    # A specific graph pattern may expose a reactive site missed by a generic
    # net-coupling projection, for example a terminal C-H on an alkyne.
    typed = [h for h in candidates if all(p.role for p in h.participants)]
    pairs = {}
    for hint in typed or candidates:
        a, b = sorted(hint.participants, key=lambda p: p.canonical_signature)
        pairs.setdefault(
            frozenset((p.component_index, p.site_id) for p in (a, b)), (a, b)
        )
    if len(pairs) != 1:
        raise ValueError(
            "Reaction sites are unresolved or ambiguous. Supply one unambiguous transformation."
        )
    participants = next(iter(pairs.values()))
    labels, _, digest = _crosswalk()
    if not all(any(_matches(site, label) for label in labels) for site in participants):
        raise ValueError(
            "No exact screen-label mapping for these partner sites. Choose a supported reaction."
        )
    versions = {
        **signature.definition_versions,
        "reaction_signature_schema": signature.schema_version,
        "reaction_graph": graph.definition_version,
        "reaction_type_hints": candidates[0].definition_version,
        "source_label_crosswalk": digest,
    }
    return ReactionHandles(
        signature.signature_id,
        participants,
        bond,
        analysis.evidence_quality,
        graph.warnings,
        tuple(sorted(versions.items())),
    )
