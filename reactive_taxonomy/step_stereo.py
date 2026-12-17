"""Determine the relevance of explicitly drawn stereochemistry to a proposed edit.

All outcomes refer to the drawings. Neither a retained center nor an unspecified
one establishes experimental selectivity. Atom indices are local to the original
component on each side, following the reaction observation.
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any

from rdkit import Chem

from .chemistry.molecule_components import canonical_molecule_components
from .chemistry.rdkit_utils import parse_smiles
from .chemistry.reaction_smiles import split_reaction_fields
from .reaction_api import featurize_reaction
from .reaction_edits import normalize_inferred_scaffold_edits
from .reaction_models import ReactionAnalysis, ReactionEdit


_DEFINITION = Path(__file__).with_name("definitions") / "step_stereo.v1.json"
_Key = tuple[int, int]
_Atoms = dict[_Key, Chem.Atom]
_HYDROGEN = (-1, -1)  # Virtual H occupies the last slot in RDKit tetrahedral order.
_TETRAHEDRAL = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)


@dataclass(frozen=True)
class _Rules:
    version: str
    near_edit_max_bonds: int
    allowed: tuple[str, ...]


@lru_cache(maxsize=1)
def _rules() -> _Rules:
    raw = json.loads(_DEFINITION.read_bytes())
    radius = raw["near_edit_max_bonds"]
    if (
        raw["schema_version"] != "1.0"
        or raw["definition_id"] != "step_stereo.v1"
        or not isinstance(raw["definition_version"], str)
        or not raw["definition_version"]
        or type(radius) is not int or not 1 <= radius <= 6
        or raw["analogue_transfer_statuses"] != ["unspecified", "remote_retained"]
    ):
        raise ValueError("Invalid step stereo definition")
    return _Rules(
        f"{raw['definition_id']}@{raw['definition_version']}",
        radius, tuple(raw["analogue_transfer_statuses"]),
    )


@dataclass(frozen=True)
class StepStereoSite:
    """One drawn tetrahedral site with atom coordinates on each side."""

    reactant: _Key | None
    product: _Key | None
    status: str
    distance_to_edit: int | None
    comparison: str


@dataclass(frozen=True)
class StepStereoAssessment:
    """A local-geometry check separate from precursor compatibility and outcome."""

    status: str
    allows_analogue_transfer: bool
    sites: tuple[StepStereoSite, ...]
    warnings: tuple[str, ...]
    correspondence: str
    definition_version: str
    schema_version: str = "step_stereo.v1"

    def to_dict(self) -> dict[str, Any]:
        """Return JSON-ready evidence."""
        return asdict(self)


def _mapping(analysis: ReactionAnalysis, left: _Atoms, right: _Atoms) -> dict[_Key, _Key]:
    """Reuse validated maps or replay the selected inference with identical evidence."""
    observation = analysis.observation
    if observation is None:
        return {}
    if observation.evidence_quality == "validated_atom_mapping":
        products = {a.GetAtomMapNum(): key for key, a in right.items() if a.GetAtomMapNum()}
        return {
            key: products[a.GetAtomMapNum()]
            for key, a in left.items() if a.GetAtomMapNum() in products
        }
    # The observation retains edits but does not serialize the inference's atom pairs.
    evidence = normalize_inferred_scaffold_edits(analysis.reactants, analysis.products)
    if (
        not evidence.valid or evidence.evidence != observation.evidence_quality
        or evidence.edits != observation.edits
        or evidence.stereo_changes != observation.stereo_changes
    ):
        return {}
    return {(r, i): (p, j) for r, i, p, j in evidence.atom_correspondence}


def _distance(atom: Chem.Atom, component: int, anchors: set[_Key]) -> int | None:
    """Shortest bond distance to an observed edit on this side."""
    i = atom.GetIdx()
    if (component, i) in anchors:
        return 0
    return min(
        (len(path) - 1 for c, j in anchors if c == component
         if (path := Chem.GetShortestPath(atom.GetOwningMol(), i, j))),
        default=None,
    )


def _neighbors(atom: Chem.Atom, component: int) -> list[_Key]:
    neighbors = [(component, a.GetIdx()) for a in atom.GetNeighbors()]
    return neighbors + [_HYDROGEN] * atom.GetTotalNumHs()


def _has_edit(edits: tuple[ReactionEdit, ...], kind: str, a: _Key, b: _Key) -> bool:
    return any(
        edit.edit_type == kind and edit.atom_2 is not None
        and edit.atom_1.side == edit.atom_2.side == "reactant"
        and {(t.component_index, t.atom_index) for t in (edit.atom_1, edit.atom_2)} == {a, b}
        for edit in edits
    )


def _geometry(
    before: Chem.Atom, after: Chem.Atom, r: _Key, p: _Key,
    reverse: dict[_Key, _Key], edits: tuple[ReactionEdit, ...], distance: int | None,
) -> tuple[str, str]:
    """Compare oriented neighbor order, independent of SMILES traversal and CIP.

    A single departing and incoming ligand may occupy the same role only when
    both bond edits were observed. This is a geometric comparison, without
    asserting correspondence between different ligands or predicting a mechanism.
    """
    old_tag, new_tag = before.GetChiralTag(), after.GetChiralTag()
    if old_tag == Chem.ChiralType.CHI_UNSPECIFIED:
        return "created", "product_only_assignment"
    if new_tag == Chem.ChiralType.CHI_UNSPECIFIED:
        return "lost", "reactant_only_assignment"
    old = _neighbors(before, r[0])
    product = _neighbors(after, p[0])
    if len(set(old)) != 4 or len(set(product)) != 4 or len(old) != 4 or len(product) != 4:
        return "unresolved", "unsupported_coordination"
    if any(atom != _HYDROGEN and atom not in reverse for atom in product):
        return "unresolved", "unmapped_neighbor"
    new = [reverse[a] if a != _HYDROGEN else a for a in product]
    comparison = "retained_neighbors"
    if set(old) != set(new):
        departing, incoming = set(old) - set(new), set(new) - set(old)
        if len(departing) != 1 or len(incoming) != 1:
            return "unresolved", "multiple_ligand_changes"
        leave, enter = departing.pop(), incoming.pop()
        if not (_has_edit(edits, "broken", r, leave) and _has_edit(edits, "formed", r, enter)):
            return "unresolved", "unverified_substitution"
        new[new.index(enter)] = leave
        comparison = "single_substitution"
    order = [old.index(a) for a in new]
    swaps = sum(a > b for i, a in enumerate(order) for b in order[i + 1:])
    if (old_tag != new_tag) != bool(swaps % 2):
        return "inverted", comparison
    if distance is None:
        return "unresolved", "disconnected_from_edits"
    if distance <= _rules().near_edit_max_bonds:
        return "near_retained", comparison
    return "remote_retained", comparison


def has_unverified_stereo_groups(reaction_smiles: str) -> bool:
    """Check CX atom indices against the entire side before splitting materials."""
    if "|" not in reaction_smiles:
        return False
    fields = split_reaction_fields(reaction_smiles)
    if len(fields) != 3:
        return True
    for side in (fields[0], fields[2]):
        if "|" in side:
            parts = canonical_molecule_components(side)
            if not parts or any("|" in component for component in parts):
                return True
    return False


def stereo_from_reaction_analysis(analysis: ReactionAnalysis) -> StepStereoAssessment:
    """Locate specified stereo relative to verified edits on both reaction sides."""
    rules = _rules()
    observation = analysis.observation

    def result(
        status: str, warnings: tuple[str, ...] = (), sites: tuple[StepStereoSite, ...] = (),
    ) -> StepStereoAssessment:
        return StepStereoAssessment(
            status, status in rules.allowed, sites, warnings,
            observation.evidence_quality if observation else "unresolved", rules.version,
        )

    if has_unverified_stereo_groups(analysis.input_reaction_smiles):
        return result("unresolved", ("BOND_OR_GROUP_STEREO_UNVERIFIED",))
    if (observation and observation.mapping_agreement
            and observation.mapping_agreement.status == "conflicting"):
        return result("unresolved", ("SUPPLIED_MAP_CENTER_CONFLICT",))
    if (
        not analysis.valid or not observation or not observation.valid or not observation.edits
        or observation.edit_hypotheses or not analysis.reaction_completeness
        or analysis.reaction_completeness.status != "verified"
    ):
        return result("unresolved", ("STEREO_CORRESPONDENCE_UNAVAILABLE",))

    left: _Atoms = {}
    right: _Atoms = {}
    for components, atoms in ((analysis.reactants, left), (analysis.products, right)):
        for component in components:
            mol = parse_smiles(component.input_smiles)
            if mol is None:
                return result("unresolved", ("STEREO_COMPONENT_UNAVAILABLE",))
            if mol.GetStereoGroups() or any(
                b.GetStereo() != Chem.BondStereo.STEREONONE for b in mol.GetBonds()
            ):
                return result("unresolved", ("BOND_OR_GROUP_STEREO_UNVERIFIED",))
            for atom in mol.GetAtoms():
                if atom.GetChiralTag() not in (*_TETRAHEDRAL, Chem.ChiralType.CHI_UNSPECIFIED):
                    return result("unresolved", ("UNSUPPORTED_STEREOCHEMISTRY",))
                atoms[component.component_index, atom.GetIdx()] = atom
    specified_left = {k for k, a in left.items() if a.GetChiralTag() in _TETRAHEDRAL}
    specified_right = {k for k, a in right.items() if a.GetChiralTag() in _TETRAHEDRAL}
    if not specified_left and not specified_right:
        return result("unspecified")

    forward = _mapping(analysis, left, right)
    reverse = {p: r for r, p in forward.items()}
    if not forward or len(reverse) != len(forward):
        return result("unresolved", ("STEREO_CORRESPONDENCE_UNAVAILABLE",))
    anchors = {
        (a.component_index, a.atom_index) for edit in observation.edits
        for a in (edit.atom_1, edit.atom_2) if a and a.side == "reactant"
    }
    product_anchors = {forward[k] for k in anchors if k in forward} | {
        (a.component_index, a.atom_index) for edit in observation.edits
        for a in (edit.atom_1, edit.atom_2) if a and a.side == "product"
    }
    sites: list[StepStereoSite] = []
    for r in sorted(specified_left | {reverse[p] for p in specified_right if p in reverse}):
        p = forward.get(r)
        if p is None:
            sites.append(StepStereoSite(r, None, "unresolved", None, "unmapped_center"))
            continue
        d1 = _distance(left[r], r[0], anchors)
        d2 = _distance(right[p], p[0], product_anchors)
        distance = min(d1, d2) if d1 is not None and d2 is not None else None
        status, comparison = _geometry(
            left[r], right[p], r, p, reverse, observation.edits, distance,
        )
        sites.append(StepStereoSite(r, p, status, distance, comparison))
    for p in sorted(specified_right - reverse.keys()):
        sites.append(StepStereoSite(None, p, "unresolved", None, "unmapped_center"))

    statuses = {site.status for site in sites}
    if "unresolved" in statuses:
        overall = "unresolved"
    elif statuses == {"remote_retained", "near_retained"}:
        overall = "near_retained"
    elif len(statuses) == 1:
        overall = next(iter(statuses))
    else:
        overall = "mixed"
    warnings = tuple(sorted(f"STEREO_{s.upper()}" for s in statuses if s not in rules.allowed))
    return result(overall, warnings, tuple(sites))


def assess_step_stereo(reaction_smiles: str) -> StepStereoAssessment:
    """Assess explicit stereochemistry in one proposed forward step."""
    return stereo_from_reaction_analysis(featurize_reaction(reaction_smiles))


def _reaction_keys(reaction: str) -> tuple[tuple[str, str], ...] | None:
    """Canonical map-free sides with stereo, then without it, keeping isotopes."""
    fields = split_reaction_fields(reaction)
    if len(fields) != 3:
        return None
    sides = []
    for smiles in (fields[0], fields[2]):
        mol = parse_smiles(smiles)
        if mol is None or not mol.GetNumAtoms():
            return None
        for atom in mol.GetAtoms():
            atom.SetAtomMapNum(0)
        isomer = Chem.MolToSmiles(mol)
        Chem.RemoveStereochemistry(mol)
        sides.append((isomer, Chem.MolToSmiles(mol)))
    return tuple(sides)


def differs_only_in_stereo(
    left_reaction: str, right_reaction: str, *, compare_product: bool = False,
) -> bool:
    """Compare entire reactions or guard target stereo independently of other inputs."""
    left = _reaction_keys(left_reaction)
    right = _reaction_keys(right_reaction)
    if compare_product and left and right and left[1] != right[1] and left[1][1] == right[1][1]:
        return True
    return bool(left and right and left != right and all(
        a[1] == b[1] for a, b in zip(left, right, strict=True)
    ))
