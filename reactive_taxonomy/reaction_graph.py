"""Immutable views of observed edits and their input-order RDKit components.

Indices are zero-based and local to the original component on its own side.
Resolution refers to verified product accounting and retained edit anchors.
It does not imply a unique mechanism or a supplied atom map.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import asdict, dataclass, field
from typing import Any, Literal, Mapping

from rdkit import Chem

from .chemistry.rdkit_utils import parse_smiles
from .reaction_api import featurize_reaction
from .reaction_edits import reaction_atom_reference
from .reaction_models import (
    ReactionAnalysis,
    ReactionAtomReference,
    ReactionComponent,
    ReactionEdit,
)
from .step_precedent_context import _component_anchors, _edit_anchor, _rules


_SCHEMA_VERSION = "reaction_graph.v1"
_ENDPOINTS = ("atom_1", "atom_2", "product_atom_1", "product_atom_2")


@dataclass(frozen=True)
class ReactionComponentView:
    """One material, including the origin of any inferred stoichiometric copy."""

    component_index: int
    smiles: str
    inferred_copy_of_component_index: int | None = field(default=None, kw_only=True)

    def mol(self) -> Chem.Mol:
        """Return a fresh RDKit molecule in input atom order, with maps and stereo."""
        molecule = parse_smiles(self.smiles)
        if molecule is None:
            raise ValueError(f"Cannot parse component {self.component_index}")
        return molecule


@dataclass(frozen=True)
class ReactionPartner(ReactionComponentView):
    """A contributing reactant with retained, edited atoms and an unnumbered anchor."""

    atom_indices: tuple[int, ...]
    anchor: str
    unique_anchor: bool


@dataclass(frozen=True)
class ReactionGraphEdit(ReactionEdit):
    """An observed edit with corresponding product atoms where retained.

    atom_1 and atom_2 carry the original observation. A missing product endpoint
    gives no correspondence, for example for a departing halogen. Hydrogen
    changes have just one heavy-atom endpoint on each side.
    """

    product_atom_1: ReactionAtomReference | None
    product_atom_2: ReactionAtomReference | None


def _partners(
    reactants: tuple[ReactionComponentView, ...],
    sites: dict[int, tuple[tuple[int, ...], str]],
) -> tuple[ReactionPartner, ...]:
    counts = Counter(anchor for _, anchor in sites.values())
    return tuple(
        ReactionPartner(
            c.component_index, c.smiles, indices, anchor, counts[anchor] == 1,
            inferred_copy_of_component_index=c.inferred_copy_of_component_index,
        )
        for c in reactants if c.component_index in sites
        for indices, anchor in (sites[c.component_index],)
    )


@dataclass(frozen=True)
class ReactionGraph:
    """Inspectable molecular inputs and verified edit sites for one reaction."""

    status: Literal["resolved", "unresolved"]
    reactants: tuple[ReactionComponentView, ...]
    products: tuple[ReactionComponentView, ...]
    partners: tuple[ReactionPartner, ...]
    edits: tuple[ReactionGraphEdit, ...]
    warnings: tuple[str, ...]
    definition_version: str
    schema_version: str = _SCHEMA_VERSION

    def partner_for(self, query_partner: ReactionPartner) -> ReactionPartner | None:
        """Match an exact edit anchor only when unique in both reactions."""
        if self.status != "resolved" or not query_partner.unique_anchor:
            return None
        matches = [p for p in self.partners if p.anchor == query_partner.anchor]
        return matches[0] if len(matches) == 1 and matches[0].unique_anchor else None

    def to_dict(self) -> dict[str, Any]:
        """Store each edited atom once, even when it participates in many edits."""
        atoms: dict[ReactionAtomReference, int] = {}
        edits = []
        for edit in self.edits:
            row = vars(edit).copy()
            for name in _ENDPOINTS:
                atom = row[name]
                if atom is not None:
                    row[name] = atoms.setdefault(atom, len(atoms))
            edits.append(row)
        return {
            "schema_version": self.schema_version,
            "definition_version": self.definition_version,
            "status": self.status,
            "warnings": list(self.warnings),
            "reactants": [asdict(c) for c in self.reactants],
            "products": [asdict(c) for c in self.products],
            "partners": [
                {"component_index": p.component_index, "anchor": p.anchor,
                 "atom_indices": list(p.atom_indices)}
                for p in self.partners
            ],
            "atoms": [asdict(atom) for atom in atoms],
            "edits": edits,
        }

    @classmethod
    def from_dict(cls, payload: Mapping[str, Any]) -> ReactionGraph:
        """Restore a version-compatible graph without mapping or featurizing."""
        if (
            payload.get("schema_version") != _SCHEMA_VERSION
            or payload.get("definition_version") != _rules().version
        ):
            raise ValueError("Incompatible reaction graph version")
        reactants = tuple(ReactionComponentView(**c) for c in payload["reactants"])
        products = tuple(ReactionComponentView(**c) for c in payload["products"])
        sites = {
            p["component_index"]: (tuple(p["atom_indices"]), p["anchor"])
            for p in payload["partners"]
        }
        partners = _partners(reactants, sites)
        atoms = tuple(ReactionAtomReference(**atom) for atom in payload["atoms"])
        edits = []
        for values in payload["edits"]:
            row = dict(values)
            for name in _ENDPOINTS:
                index = row[name]
                if index is None and name != "atom_1":
                    continue
                if type(index) is not int or not 0 <= index < len(atoms):
                    raise ValueError("Invalid reaction graph atom reference")
                row[name] = atoms[index]
            edits.append(ReactionGraphEdit(**row))
        if (
            len(partners) != len(payload["partners"])
            or bool(partners) != bool(edits)
            or payload["status"] != ("resolved" if partners else "unresolved")
        ):
            raise ValueError("Inconsistent reaction graph evidence")
        return cls(
            payload["status"], reactants, products, partners, tuple(edits),
            tuple(payload["warnings"]), payload["definition_version"],
        )


def _component_view(component: ReactionComponent) -> ReactionComponentView:
    return ReactionComponentView(
        component.component_index, component.input_smiles,
        inferred_copy_of_component_index=component.inferred_copy_of_component_index,
    )


def _edits(analysis: ReactionAnalysis) -> tuple[ReactionGraphEdit, ...]:
    """Use core correspondence, retaining only maps present in the input SMILES."""
    assert analysis.reaction_core and analysis.observation
    products = {p.component_index: p for p in analysis.products}
    # Core transitions may carry synthetic map IDs for inferred correspondence.
    # Use their coordinates to obtain the original product's atom reference.
    retained = {}
    for transition in analysis.reaction_core.atom_transitions:
        before, after = transition.before_state, transition.after_state
        if before and after:
            retained[before.component_index, before.atom_index] = reaction_atom_reference(
                products[after.component_index], after.atom_index
            )

    def product(atom: ReactionAtomReference | None) -> ReactionAtomReference | None:
        if atom is None or atom.side != "reactant":
            return None
        return retained.get((atom.component_index, atom.atom_index))

    return tuple(
        ReactionGraphEdit(
            **vars(edit),
            product_atom_1=product(edit.atom_1),
            product_atom_2=product(edit.atom_2),
        )
        for edit in analysis.observation.edits
    )


def reaction_graph_from_analysis(analysis: ReactionAnalysis) -> ReactionGraph:
    """Project existing evidence without running correspondence or interpretation."""
    warnings = set(analysis.warnings)
    if analysis.error:
        warnings.add(analysis.error)
    observation = analysis.observation
    core = analysis.reaction_core
    if observation:
        warnings.update(observation.warnings)
        agreement = observation.mapping_agreement
        if agreement and agreement.status == "conflicting":
            warnings.add("SUPPLIED_MAP_CENTER_CONFLICT")
    if core:
        warnings.update(core.warnings)
    anchors = _component_anchors(analysis)
    if (
        observation is None
        or not observation.valid
        or "SUPPLIED_MAP_CENTER_CONFLICT" in warnings
        or observation.evidence_quality in {
            "invalid_atom_mapping", "conflicting_edit_evidence", "ambiguous_atom_correspondence"
        }
        or any("CONFLICT" in w for w in observation.warnings)
        or core is None
        or core.evidence_status == "hypothesis"
        or core.quality.status == "blocked"
        or any("CONFLICT" in w or "AMBIGU" in w for w in core.warnings)
    ):
        anchors = None
    if not anchors:
        warnings.add(
            "VERIFIED_EDIT_CONTEXT_UNAVAILABLE" if anchors is None
            else "RETAINED_EDIT_ANCHORS_UNAVAILABLE"
        )
    reactants = tuple(_component_view(c) for c in analysis.reactants)
    sites = {
        i: (tuple(sorted(atoms)), _edit_anchor(atoms))
        for i, atoms in (anchors or {}).items()
    }
    return ReactionGraph(
        "resolved" if anchors else "unresolved",
        reactants,
        tuple(_component_view(c) for c in analysis.products),
        _partners(reactants, sites),
        _edits(analysis) if anchors else (),
        tuple(sorted(warnings)),
        _rules().version,
    )


def build_reaction_graph(reaction_smiles: str) -> ReactionGraph:
    """Analyze the reaction once, then expose its components and verified edits."""
    return reaction_graph_from_analysis(featurize_reaction(reaction_smiles))


__all__ = [
    "ReactionComponentView",
    "ReactionGraph",
    "ReactionGraphEdit",
    "ReactionPartner",
    "build_reaction_graph",
    "reaction_graph_from_analysis",
]
