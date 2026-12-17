"""Regression cases for stereo relevance in precedent scoring."""

import json
from pathlib import Path

import pytest

from reactive_taxonomy import featurize_reaction, step_stereo
from reactive_taxonomy.step_stereo import (
    assess_step_stereo,
    differs_only_in_stereo,
    stereo_from_reaction_analysis,
)


_REMOTE = "C[C@H](O)CCc1ccc(I)cc1.N#C[Cu]>>C[C@H](O)CCc1ccc(C#N)cc1"
_MAPPED = (
    "[CH3:1][C@H:2]([OH:3])[CH2:4][CH2:5][CH2:6][Cl:7].[OH:8]>>"
    "[CH3:1][C@@H:2]([CH2:4][CH2:5][CH2:6][OH:8])[OH:3]"
)
_REDUCTION = (
    "[CH3:1][C:2](=[O:3])[CH2:4][CH3:5]>>"
    "[CH3:1][C@@H:2]([OH:3])[CH2:4][CH3:5]"
)
_SUBSTITUTION = (
    "[CH3:1][C@H:2]([Cl:3])[CH2:4][CH3:5].[OH:6]>>"
    "[CH3:1][C@@H:2]([OH:6])[CH2:4][CH3:5]"
)


def test_remote_center_with_inferred_correspondence_and_partner_reordering() -> None:
    result = assess_step_stereo(_REMOTE)
    left, product = _REMOTE.split(">>")
    reordered = ".".join(reversed(left.split("."))) + ">>" + product
    assert result.status == assess_step_stereo(reordered).status == "remote_retained"
    assert result.allows_analogue_transfer
    assert result.sites[0].distance_to_edit == 6
    assert result.sites[0].reactant == result.sites[0].product == (0, 1)
    assert result.to_dict()["definition_version"] == "step_stereo.v1@1.0"


def test_reordered_tetrahedron_and_two_bond_boundary() -> None:
    remote = assess_step_stereo(_MAPPED)
    assert remote.status == "remote_retained"
    assert remote.sites[0].distance_to_edit == 3
    assert remote.allows_analogue_transfer
    near = assess_step_stereo(_MAPPED.replace("[CH2:6]", ""))
    assert near.status == "near_retained"
    assert near.sites[0].distance_to_edit == 2
    assert not near.allows_analogue_transfer
    flipped = assess_step_stereo(_MAPPED.replace("@@", "@"))
    assert flipped.status == "inverted"
    assert not flipped.allows_analogue_transfer


@pytest.mark.parametrize(("tag", "expected", "same_cip"), [
    ("@", "near_retained", False), ("@@", "inverted", True),
])
def test_priority_change_does_not_decide_orientation(
    tag: str, expected: str, same_cip: bool,
) -> None:
    analysis = featurize_reaction(f"CC[C@H](CCl)CBr.O>>CC[C{tag}H](CCl)CO")
    change, = analysis.observation.stereo_changes
    assert (change.old_descriptor == change.new_descriptor) == same_cip
    result = stereo_from_reaction_analysis(analysis)
    assert result.status == expected
    assert result.sites[0].comparison == "retained_neighbors"
    assert not result.allows_analogue_transfer


def test_single_substitution_reports_geometry_without_predicting_selectivity() -> None:
    inversion = assess_step_stereo(_SUBSTITUTION)
    retention = assess_step_stereo(_SUBSTITUTION.replace("@@", "@"))
    assert (inversion.status, retention.status) == ("inverted", "near_retained")
    for result in (inversion, retention):
        assert result.sites[0].comparison == "single_substitution"
        assert result.sites[0].distance_to_edit == 0
        assert not result.allows_analogue_transfer


@pytest.mark.parametrize(("reaction", "expected"), [
    (_REDUCTION, "created"),
    (">>".join(reversed(_REDUCTION.split(">>"))), "lost"),
    (_REDUCTION.replace("@@", ""), "unspecified"),
])
def test_created_lost_and_unspecified_assignments(reaction: str, expected: str) -> None:
    result = assess_step_stereo(reaction)
    assert result.status == expected
    assert result.allows_analogue_transfer == (expected == "unspecified")


def test_four_explicit_ligands_and_a_second_new_center() -> None:
    result = assess_step_stereo(
        "[CH3:1][C@:2]([F:3])([Cl:4])[CH2:5][C:6](=[O:7])[CH3:8]>>"
        "[CH3:1][C@@:2]([F:3])([Cl:4])[CH2:5][C@@H:6]([OH:7])[CH3:8]"
    )
    assert result.status == "mixed"
    assert [s.status for s in result.sites] == ["inverted", "created"]
    assert not result.allows_analogue_transfer


@pytest.mark.parametrize(("reaction", "reason"), [
    ("C/C=C/CCCBr.O>>C/C=C/CCCO", "BOND_OR_GROUP_STEREO_UNVERIFIED"),
    ("[CH3:1][CH2:2][CH2:3][OH:4]>>[CH3:3][CH2:2][CH:1]=[O:4]", "SUPPLIED_MAP_CENTER_CONFLICT"),
    ("C[C@H](O)CCCBr.F>>C[C@H](O)CCCC", "STEREO_CORRESPONDENCE_UNAVAILABLE"),
    ("C[C@H](O)CCCBr.C[C@H](O)CCCBr.O>>C[C@H](O)CCCO", "STEREO_UNRESOLVED"),
    ("CCCBr>>CC=C", "STEREO_CORRESPONDENCE_UNAVAILABLE"),
    ("invalid", "STEREO_CORRESPONDENCE_UNAVAILABLE"),
])
def test_incomplete_or_conflicting_evidence_remains_unresolved(reaction: str, reason: str) -> None:
    result = assess_step_stereo(reaction)
    assert result.status == "unresolved"
    assert not result.allows_analogue_transfer
    assert reason in result.warnings


def test_stereo_only_comparison_respects_maps_multiplicity_isotopes_and_charge() -> None:
    assert differs_only_in_stereo(_REMOTE, _REMOTE.replace("@", "@@"))
    assert differs_only_in_stereo(_MAPPED, _MAPPED.replace("@@", ""))
    assert not differs_only_in_stereo(_MAPPED, _MAPPED.replace(":3]", ":33]"))
    opposite = _REMOTE.replace("@", "@@")
    for variant in (
        opposite.replace("N#C", "N.N#C"), opposite.replace("N#C", "[15N]#C"),
        opposite.replace("[Cu]", "[Cu+]"), "invalid",
    ):
        assert not differs_only_in_stereo(_REMOTE, variant)


def test_definition_rejects_releasing_nearby_stereo(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    path = tmp_path / "step_stereo.v1.json"
    rules = json.loads(step_stereo._DEFINITION.read_bytes())
    rules["analogue_transfer_statuses"].append("near_retained")
    path.write_text(json.dumps(rules), encoding="utf-8")
    monkeypatch.setattr(step_stereo, "_DEFINITION", path)
    step_stereo._rules.cache_clear()
    with pytest.raises(ValueError, match="Invalid step stereo definition"):
        step_stereo._rules()
