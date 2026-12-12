"""Evidence coverage, revalidation, and binding to the routes as displayed."""

from copy import deepcopy

import pytest

from app.web_api.scientific_presentation import present_conversation
from chem_coworker.scientific_workspace.adapters.route_comparison import comparison_evidence
from chem_coworker.scientific_workspace.answers.route_scope import cited_comparison_summary
from tests.chem_coworker import test_route_investigation_workspace as fixtures
from tests.condition_recommender.test_exact_reaction_mapping import MAPPED, QUERY
from tests.core_retrosynthesis_tests.test_external_proposal_admission import _route_value

call = fixtures.call
workspace = fixtures.workspace
library = fixtures.library


def _disconnect(workspace, maps, *, valid=True, precursor=None):
    before, after = QUERY.split(">>")
    rows = [{"realization_id": str(i), "target_smiles": after, "precursor_smiles": precursor or before,
             "forward_validation_status": "verified_signature", "condition_query_reaction_smiles": m}
            for i, m in enumerate(maps)]
    return workspace.store.append("call", {
        "operation": "disconnect_target", "execution_status": "completed",
        "result": {"valid": valid, "strategies": [{"strategy_id": "acid", "representative": rows[0],
                                                  "alternate_realizations": rows[1:]}]},
    }).artifact_ref


def test_recover_unresolved_from_only_cited_verified_disconnections_and_replay(workspace):
    before, after = QUERY.split(">>")
    proposal = {"target_smiles": after, "precursor_smiles": ".".join(reversed(before.split(".")))}
    ref = _disconnect(workspace, [MAPPED])
    _, no_link = call(workspace, "assess_route_step", proposal=proposal)
    assert no_link["mapping_evidence"] is None
    route, result = call(workspace, "assess_route_proposal", proposal={"target_smiles": after, "steps": [
        {"external_step_id": "join", **proposal}]}, evidence_refs=[ref])
    mapping = result["mapping_evidence"]["join"]
    assert mapping["source_ref"] == ref and mapping["observed_reaction"] is False
    assert result["step_reviews"][0]["cited_reconstruction"]["status"] == "recovered"
    assert result["construction_review"]["construction_coverage"] == "complete"
    _disconnect(workspace, [MAPPED.replace("CH3:6", "CH3:5")])
    assert workspace.store.read_artifact(workspace.replay(route.artifact_ref).artifact_ref)["matches"]


def test_displaced_baseline_remains_selectable_without_another_search(workspace):
    from chem_coworker.scientific_workspace.views.brief_summaries import bound_call_summary

    before, after = QUERY.split(">>")
    saved = workspace.store.read_artifact(_disconnect(workspace, [MAPPED]))
    result = saved["result"]
    variant, = result["strategies"]
    variant["strategy_rank"] = 2
    variant["representative"]["strategic_class"] = "scaffold_split"
    result.update(strategies=[], displaced_baseline=[variant], search_diagnostics={
        "construction_diversity": {"distinct_construction_count": 0, "selections": []}})
    ref = workspace.store.append("call", saved).artifact_ref
    summary = bound_call_summary({"event": {"artifact_ref": ref}, "result_summary": {}}, saved)
    item, = summary["result_summary"]["displaced_baseline"]
    assert item["original_rank"] == 2
    assert item["proposal"]["target_smiles"] == after and item["proposal"]["precursor_smiles"] == before
    _, checked = call(workspace, "assess_route_step", proposal=item["proposal"])
    assert checked["mapping_evidence"]["source_ref"] == ref
    assert checked["proposal"]["mapped_reaction_smiles"] == MAPPED


@pytest.mark.parametrize("case", ["conflicting", "invalid", "wrong_side", "invalid_search"])
def test_mapping_recovery_fails_closed(workspace, case):
    before, after = QUERY.split(">>")
    wrong = MAPPED.replace("CH3:6", "CH3:5")
    maps = {"conflicting": [MAPPED, wrong], "invalid": [wrong]}.get(case, [MAPPED])
    ref = _disconnect(workspace, maps, valid=case != "invalid_search", precursor=before + ".O" if case == "wrong_side" else None)
    _, result = call(workspace, "assess_route_step", proposal={"target_smiles": after, "precursor_smiles": before},
                     evidence_refs=[ref])
    assert result["mapping_evidence"] is None
    assert result["assessment"]["status"] == "ambiguous"
    if case in {"invalid", "conflicting"}:
        assert result["step_review"]["cited_reconstruction"]["status"] == (
            "ambiguous" if case == "conflicting" else "rejected_by_structural_validation")


def test_evidence_keeps_adverse_unmeasured_and_unknown_separate():
    reviews = [
        {"step_id": "a", "structural_status": "precedent_supported", "precedent": {
            "status": "assessed", "evidence_rank": 4, "candidate_truncated": True,
            "measured_evidence_status": "no_comparable_numeric_outcome",
            "support_counts": {"supporting_source_group_count": 3},
            "closest_match": {"observation_id": "unattributed", "contributes_to_support": False}}},
        {"step_id": "b", "structural_status": "verified_with_cautions", "precedent": {
            "status": "assessed", "evidence_rank": 3, "support_counts": {
                "supporting_source_group_count": 1, "at_or_above_threshold_yield_count": 1},
            "closest_supporting_match": {"observation_id": "good", "source_yield_pct": 62},
            "closest_adverse_match": {"observation_id": "bad", "source_yield_pct": 0}}},
        {"step_id": "c", "structural_status": "ambiguous", "precedent": {"status": "unresolved_structure"}},
    ]
    assessed = [{"external_step_id": r["step_id"], "assessment": {}} for r in reviews]
    result = comparison_evidence({"step_reviews": reviews, "assessment": {"step_assessments": assessed}},
                                 {"key_constructions": [{"step_id": "a"}, {"step_id": "b"}]})
    summary = result["summary"]
    assert summary["supported_step_ids"] == ["a", "b"]
    assert summary["measured_at_threshold_step_ids"] == summary["adverse_step_ids"] == ["b"]
    assert summary["capped_step_ids"] == ["a"]
    assert summary["ungraded_step_ids"] == ["c"]
    assert summary["construction_review_step_ids"] == ["a", "b"]
    assert result["steps"][1]["closest_adverse_match"]["source_yield_pct"] == 0
    assert result["steps"][1]["closest_supporting_match"]["observation_id"] == "good"
    assert result["steps"][0]["closest_match"]["observation_id"] == "unattributed"
    assert result["steps"][0]["closest_supporting_match"] is None


def test_reordered_routes_link_their_own_input_and_comparison_evidence(workspace):
    original = _route_value()
    alternative = deepcopy(original)
    alternative["steps"][1]["precursor_smiles"] = "CCBr.N"
    a, _ = call(workspace, "assess_route_proposal", proposal=original)
    b, _ = call(workspace, "assess_route_proposal", proposal=alternative)
    inputs, _ = call(workspace, "inspect_route_inputs", source_ref=b.artifact_ref)
    selection = {"source_refs": [a.artifact_ref, b.artifact_ref], "input_refs": [inputs.artifact_ref]}
    comparison, result = call(workspace, "compare_route_proposals", **selection)
    assert result["alternatives"][0]["input_review"] is None
    assert result["alternatives"][1]["input_review"]["artifact_ref"] == inputs.artifact_ref
    assert result["ranking"] == "not_performed"
    assert workspace.store.read_artifact(workspace.replay(comparison.artifact_ref).artifact_ref)["matches"]
    for detailed in (False, True):
        table = workspace.call_summary(comparison, detailed=detailed)["result_summary"]
        assert set(table["alternatives"][0]["step_evidence"]["ungraded_step_ids"]) == {"step-1", "step-2"}
    for route in (a, b):
        for key in ("step-1", "step-2"):
            call(workspace, "inspect_step_precedents", source_ref=route.artifact_ref, step_id=key)
    draft = {"target_smiles": original["target_smiles"], "routes": [
        {"steps": [{"reaction_smiles": step["precursor_smiles"] + ">>" + step["target_smiles"]}
                   for step in reversed(route["steps"])]} for route in (alternative, original)]}
    hint = workspace.answer_preflight(workspace.route_answer(draft))["route_selection"]
    assert hint["comparison_ref"] == comparison.artifact_ref and not hint["attached"]
    saved = workspace.route_answer({**draft, "comparison_ref": comparison.artifact_ref})
    check = workspace.answer_preflight(saved)
    assert check["route_selection"]["attached"] and check["route_selection"]["review"]
    projected = cited_comparison_summary(workspace.store, saved)
    assert [row["source_ref"] for row in projected["alternatives"]] == [b.artifact_ref, a.artifact_ref]
    assert sorted(projected["alternatives"][0]["summary"]["ungraded_step_ids"]) == [1, 2]
    assert projected["alternatives"][0]["steps"][1]["step_id"] == "step-1"
    assert projected["shared_bond_count"] == 2
    turn = {"answer": saved, "question": "Compare routes", "route_comparison": projected}
    view = present_conversation({"id": "a"*32, "turns": [turn]})["turns"][0]
    assert all(r["image_url"].startswith("data:image/svg+xml") for r in view["route_comparison"]["alternatives"])
    assert "image_url" not in projected["alternatives"][0]
    bad = workspace.run("compare_route_proposals", {**selection, "input_refs": [inputs.artifact_ref]*2})
    assert workspace.store.read_artifact(bad.artifact_ref)["execution_status"] == "error"
