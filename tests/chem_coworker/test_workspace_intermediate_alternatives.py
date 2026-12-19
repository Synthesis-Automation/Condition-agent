"""Verify exact intermediate alternatives, scoped reviews and saved branch previews."""

import json

import pytest

from chem_coworker.scientific_workspace import InvestigationStore, ScientificWorkspace
from chem_coworker.scientific_workspace.core.baseline import (
    artifact_identity, code_manifest, environment_versions,
)
from core_retrosynthesis.route_step_index import build_route_step_index
from tests.chem_coworker.test_workspace_route_examples import ROOT, _artifacts


OPERATION = "find_intermediate_alternatives"
QUERY = {
    "target_smiles": "CC(Br)OC",
    "routes": [{"route_id": "draft", "reactions": ["CBr.CCO>>CCOC", "CCOC.Br>>CC(Br)OC"]}],
}


@pytest.fixture
def workspace(tmp_path):
    paths = _artifacts(tmp_path)
    paths["route_step_index"] = tmp_path / "steps.sqlite"
    build_route_step_index(paths["route_catalog"], paths.pop("route_similarity_index"), paths["route_step_index"])
    baseline = {
        "repository": str(ROOT), "code_files": code_manifest(ROOT), "environment": environment_versions(),
        "artifacts": {key: artifact_identity(path) for key, path in paths.items()},
    }
    root = tmp_path / "workspace"
    InvestigationStore.create(root, objective="Compare exact intermediate preparations", baseline=baseline)
    return ScientificWorkspace(root)


def test_indexed_preparation_and_review_replay_without_fragment_index(workspace):
    entry = next(item for item in workspace.operations.catalog() if item["name"] == OPERATION)
    assert set(entry["required_artifacts"]) == {"route_step_index", "route_catalog", "evidence_catalog"}
    assert "reviews" in entry["signature"] and "route_catalog" not in entry["signature"]
    event = workspace.run(OPERATION, QUERY)
    call = workspace.store.read_artifact(event.artifact_ref)
    assert call["execution_status"] == "completed", call
    result = call["result"]
    assert "CCOC" in result["selection"]["intermediates"]
    assert result["ranking"] == "not_performed" and result["experimental_feasibility"] == "not_established"
    for detailed in (False, True):
        summary = workspace.call_summary(event, detailed=detailed)["result_summary"]
        assert summary["counts"] == result["counts"]
        assert summary["blocked_observations"] == result["blocked_observations"]
        assert summary["coverage"] == result["coverage"]
        assert summary["selection"]["positions"][0]["route_id"] == "draft"
        card, = summary["cards"]
        assert card["product_smiles"] == "CCOC" and not card["replacements"]
        assert [s["step"] for s in card["steps"]] == [1, 2, 3]
        terminal = card["steps"][-1]
        assert terminal["citation"] == "US_TEST" and terminal["observation_id"] == "obs-root"
        assert terminal["reaction_smiles"] == "CCBr.CO>>CCOC"
        assert terminal["review_status"] == "unreviewed"
        assert "adverse_or_unresolved_outcome" in terminal["gap_reasons"]
    review = {
        "observation_id": "obs-root", "reaction_smiles": "CCBr.CO>>CCOC",
        "url": "https://example.org/patent", "locator": "3a", "verdict": "contradicted",
        "observed": "No product was isolated in this example.",
    }
    stale = {**review, "reaction_smiles": "CBr.CCO>>CCOC", "verdict": "uncertain"}
    query = {**QUERY, "intermediates": ["CCOC"], "reviews": [review, stale], "limit": 1}
    reviewed = workspace.run(OPERATION, query)
    saved = workspace.store.read_artifact(reviewed.artifact_ref)
    assert saved["execution_status"] == "completed" and saved["arguments"] == query
    summary = workspace.call_summary(reviewed)["result_summary"]
    card, = summary["cards"]
    assert summary["counts"]["blocked"] == 1 and summary["unmatched_review_count"] == 1
    assert saved["result"]["unmatched_reviews"] == [stale]
    assert card["status"] == "blocked" and not card["replacements"]
    assert card["steps"][-1]["review_status"] == "contradicted"
    assert card["steps"][-1]["review_count"] == 1
    assert card["steps"][-1]["reviews"][0]["locator"] == "3a"
    assert workspace.store.read_artifact(workspace.replay(reviewed.artifact_ref).artifact_ref)["matches"]


def test_missing_route_step_index_is_an_error(workspace, tmp_path):
    baseline = workspace.store.manifest["baseline"]
    baseline["artifacts"].pop("route_step_index")
    root = tmp_path / "missing"
    InvestigationStore.create(root, objective="Inspect missing index", baseline=baseline)
    summary = ScientificWorkspace(root).run_summary(OPERATION, QUERY)
    assert summary["execution_status"] == "error" and "route_step_index" in summary["error"]["message"]


def test_whole_replacements_and_coverage_survive_card_paging(workspace):
    replacement = {
        "route_id": "draft", "step": 1, "inserted_steps": [1], "reactions": ["CCBr.CO>>CCOC", "CCOC.Br>>CC(Br)OC"],
    }
    source = {"step": 1, "observation_id": "obs-root", "review_status": "confirmed", "source_url": "https://example.org/a",
              "citation": "US_TEST", "reaction_smiles": "CCBr.CO>>CCOC"}
    first = {"route_id": "source", "status": "supported_branch", "steps": [source],
             "replacements": [replacement]}
    counts = {"supported_branch": 1, "blocked": 1, "unresolved": 2, "repeat": 3}
    data = {
        "counts": counts, "returned_count": 4, "screened_count": 7,
        "search_status": "partial", "stop_reason": "display_limit", "unmatched_reviews": [{}],
        "blocked_observations": ["obs-blocked"],
        "cards": [first, {"status": "unresolved"}, {"status": "unresolved"}, {"status": "blocked"}],
    }
    for oversized in (False, True):
        if oversized:
            source["reaction_smiles"] = "C" * 17000 + ">>C"
        event = workspace.store.append("call", {
            "operation": OPERATION, "execution_status": "completed", "result": data,
        })
        for detailed in (False, True):
            summary = workspace.call_summary(event, detailed=detailed)
            view = summary["result_summary"]
            assert view["counts"] == counts and view["screened_count"] == 7
            assert view["search_status"] == "partial" and view["stop_reason"] == "display_limit"
            assert view["blocked_observations"] == ["obs-blocked"]
            assert view["unmatched_review_count"] == 1
            card = view["cards"][0]
            assert card["steps"][0]["observation_id"] == "obs-root"
            assert card["steps"][0]["source_url"] == "https://example.org/a"
            assert card["steps"][0]["review_status"] == "confirmed" and card["replacement_count"] == 1
            if oversized:
                assert summary["inspection"]["locators_only"]
                assert "reaction_smiles" not in card["steps"][0] and "replacements" not in card
                assert len(json.dumps(summary).encode()) < 16000
            else:
                assert card["replacements"] == [replacement]
                assert view["cards_omitted"] == (0 if detailed else 1)
