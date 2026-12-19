"""Exact intermediate selection and forward DAG substitution on synthetic drafts."""

from copy import deepcopy

import pytest

from core_retrosynthesis.intermediate_plans import prepare_intermediates, substitute_intermediate


_TARGET = "CCCN(C)C(C)=O"
_DRAFT = {
    "route_id": "interleaved",
    "reactions": [
        "CBr.N>>CN", "CCCBr.O>>CCCO", "CC(=O)O.Cl>>CC(=O)Cl",
        "CN.CC(=O)Cl>>CNC(C)=O", "CCCO.I>>CCCI", "CNC(C)=O.CCCI>>CCCN(C)C(C)=O",
    ],
    "evidence": [{"draft_only": True}],
}
_REPLACEMENT = ["CCl.N>>CN", "CN.CC(=O)O>>CNC(C)=O"]


def _route(*steps):
    return {"route_id": "other", "reactions": list(steps)}


def _position(target, draft, product):
    position, = prepare_intermediates(target, [draft], [product])["positions"]
    return position


def test_prioritize_retained_strategic_join_then_shared_materials_and_keep_all_positions():
    other = _route("CCCCl.O>>OCCC", "CCCO.CNC(C)=O>>CCCN(C)C(C)=O")
    prepared = prepare_intermediates(_TARGET, [_DRAFT, other])
    assert prepared["intermediates"][:2] == ["CNC(C)=O", "CCCO"]
    assert prepared["positions"][0]["strategic_join_count"] == 1
    assert [p["route_id"] for p in prepared["positions"][1:3]] == ["interleaved", "other"]
    explicit = prepare_intermediates(_TARGET, [_DRAFT, other], ["OCCC", "CCCO"])
    assert explicit["intermediates"] == ["CCCO"]
    assert explicit["positions"] == prepared["positions"][1:3]
    assert {p["reason"] for p in explicit["omitted"]} == {"NOT_REQUESTED"}


def test_insert_complete_preparation_preserve_parallel_steps_and_do_not_inherit_reviews():
    draft = deepcopy(_DRAFT)
    position = _position(_TARGET, draft, "CC(=O)NC")
    steps = draft["reactions"]
    assert position["step"] == 4 and position["prefix_steps"] == [1, 3, 4]
    assert position["prefix_reactions"] == [steps[0], steps[2], steps[3]]
    revised = substitute_intermediate(_TARGET, draft, position, _REPLACEMENT)
    assert revised["status"] == "connected" and not revised["warnings"]
    assert revised["reactions"] == [steps[1], *_REPLACEMENT, *steps[4:]]
    assert revised["inserted_steps"] == [2, 3] and revised["kept_steps"] == [2, 5, 6]
    assert revised["removed_steps"] == [1, 3, 4]
    assert "evidence" not in revised and draft == _DRAFT


def test_shared_parent_and_all_of_its_ancestors_are_kept():
    draft = _route("CBr.O>>CO", "CO.Cl>>CCl", "CCl.N>>CN", "CCl.S>>CS", "CN.CS>>CNSC")
    pos = _position("CNSC", draft, "CN")
    assert pos["prefix_steps"] == [1, 2, 3]
    new = substitute_intermediate("CNSC", draft, pos, ["CI.N>>CN"])
    assert new["status"] == "connected"
    assert new["kept_steps"] == [1, 2, 4, 5] and new["removed_steps"] == [3]
    collision = substitute_intermediate("CNSC", draft, pos, ["CI.Cl>>CCl", "CCl.N>>CN"])
    assert collision["status"] == "invalid" and "REPEATED_PRODUCT" in collision["warnings"]


def test_replacement_consuming_a_prepared_precursor_keeps_its_original_preparation():
    pos = _position(_TARGET, _DRAFT, "CNC(C)=O")
    revised = substitute_intermediate(_TARGET, _DRAFT, pos, [_REPLACEMENT[-1]])
    assert revised["status"] == "connected" and revised["removed_steps"] == [3, 4]
    assert revised["reactions"][0] == "CBr.N>>CN"
    assert revised["combined_prefix_steps"] == [1, 3] and revised["inserted_steps"] == [3]


@pytest.mark.parametrize("route,reason", [
    (_route("CBr.O>>CO", "CI.O>>OC", "CO.CO>>COC"), "REPEATED_PRODUCT"),
    (_route("[CH3:1]Br.O>>[CH3:1]O", "CO.CI>>COC"), "MAP_UNRESOLVED"),
    (_route("CBr.O>>CO.Br", "CO.Br.CI>>COC"), "SINGLE_PRODUCT_REQUIRED"),
    (_route("COC>>CO", "CO.CI>>COC"), "NON_FORWARD_DEPENDENCY"),
])
def test_ambiguous_intermediates_are_explained_and_cannot_be_forced(route, reason):
    result = prepare_intermediates("COC", [route])
    assert not result["intermediates"] and not result["positions"]
    assert {row["reason"] for row in result["omitted"]} == {reason}
    with pytest.raises(ValueError, match="eligible product"):
        prepare_intermediates("COC", [route], ["CO"])


@pytest.mark.parametrize("route,reason", [
    (_route("broken"), "INVALID_REACTION"),
    (_route("CBr.O>>CO"), "TARGET_MISMATCH"),
    (_route("CBr.O>>CO", "CC.O>>CCO"), "UNLINKED_INTERMEDIATE"),
])
def test_reject_invalid_drafts_even_when_another_draft_succeeds(route, reason):
    with pytest.raises(ValueError, match=reason):
        prepare_intermediates("CCO", [dict(_route("CC.O>>CCO"), route_id="good"), route])


def test_reject_bad_count_duplicate_ids_non_products_and_stale_positions():
    for drafts in ([], [_DRAFT, _DRAFT], [dict(_DRAFT, route_id=str(i)) for i in range(6)]):
        with pytest.raises(ValueError):
            prepare_intermediates(_TARGET, drafts)
    for focus in ([], [_TARGET], ["N"], ["CN"] * 13, ["CN name"], ["CN.O"]):
        with pytest.raises(ValueError):
            prepare_intermediates(_TARGET, [_DRAFT], focus)
    position = _position(_TARGET, _DRAFT, "CNC(C)=O")
    for change in ({"route_id": "X"}, {"step": True}, {"prefix_steps": [4]}, {"prefix_reactions": []}):
        result = substitute_intermediate(_TARGET, _DRAFT, dict(position, **change), _REPLACEMENT)
        assert result["status"] == "invalid" and not result["reactions"]


@pytest.mark.parametrize("replacement,warning", [
    (["CN>>CN"], "NON_FORWARD_DEPENDENCY"),
    (["CNSC>>CN"], "NON_FORWARD_DEPENDENCY"),
    (["CS>>CN"], "NON_FORWARD_DEPENDENCY"),
    (["CBr.S>>CS", "CI.N>>CN"], "UNLINKED_INTERMEDIATE"),
    (["CI.S>>CS"], "TARGET_MISMATCH"),
    (["[CH3:1]I.N>>[CH3:1]N"], "MAP_UNRESOLVED"),
    (["CBr.O>>CO", "CO.N>>CN"], "CHANGED_HANDOFF"),
])
def test_reject_cycles_missing_handoffs_and_unintended_links_to_a_parallel_branch(replacement, warning):
    draft = _route("CCl.N>>CN", "CO.S>>CS", "CN.CS>>CNSC")
    pos = _position("CNSC", draft, "CN")
    revised = substitute_intermediate("CNSC", draft, pos, replacement)
    assert revised["status"] == "invalid" and warning in revised["warnings"]
    assert not revised["reactions"] and not revised["inserted_steps"]


def test_exact_stereo_at_handoff_and_target_and_review_warnings():
    draft = _route("CC(Cl)Br.F>>C[C@H](F)Cl", "C[C@H](F)Cl.O>>C[C@H](F)O")
    target = "C[C@H](F)O"
    pos = _position(target, draft, "C[C@H](F)Cl")
    for alternate in ["C[C@@H](F)Cl", "CC(F)Cl"]:
        result = substitute_intermediate(target, draft, pos, ["CC(Cl)I.F>>" + alternate])
        assert result["status"] == "invalid" and "TARGET_MISMATCH" in result["warnings"]
    assert substitute_intermediate("CC(F)O", draft, pos, [draft["reactions"][0]])["status"] == "invalid"
    review = substitute_intermediate(target, draft, pos, ["CF.Cl>>C[C@H](F)Cl"])
    assert review["status"] == "review" and "CARBON_SOURCE_GAP" in review["warnings"]


def test_limit_lookup_to_twelve_products_and_reject_revisions_over_twenty_steps():
    draft = _route(*(f"{'C' * i}.CBr>>{'C' * (i + 1)}" for i in range(1, 21)))
    target = "C" * 21
    result = prepare_intermediates(target, [draft])
    assert len(result["intermediates"]) == 12 and len(result["omitted"]) == 7
    assert {row["reason"] for row in result["omitted"]} == {"INTERMEDIATE_LIMIT"}
    pos = _position(target, draft, "CC")
    invalid = substitute_intermediate(target, draft, pos, ["CO.Cl>>CCl", "CCl.C>>CC"])
    assert invalid["status"] == "invalid" and "COMBINED_STEP_LIMIT" in invalid["warnings"]
