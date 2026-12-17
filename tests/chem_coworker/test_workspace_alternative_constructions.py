"""Verify the single construction query across workspace, worker and stdio boundaries."""

import asyncio
from dataclasses import asdict
import json
from pathlib import Path
import subprocess

import pytest

from chem_coworker.scientific_workspace import InvestigationStore, ScientificWorkspace
from chem_coworker.scientific_workspace.adapters.fragment_search import FragmentWorker
from chem_coworker.scientific_workspace.core.baseline import (
    artifact_identity, code_manifest, environment_versions,
)
from condition_recommender.fragment_index import build_fragment_index
from core_retrosynthesis.route_step_index import build_route_step_index
from examples.ai_native.alternative_server import serve
from reactive_taxonomy import featurize_reaction
from tests.chem_coworker.test_workspace_route_examples import _artifacts


ROOT = Path(__file__).resolve().parents[2]
OPERATION = "find_alternative_constructions"
QUERY = {"target_smiles": "COCCC", "core_smiles": "CCOC"}


@pytest.fixture
def workspace_root(tmp_path):
    paths = _artifacts(tmp_path)
    paths["route_step_index"] = tmp_path / "steps.sqlite"
    build_route_step_index(paths["route_catalog"], paths.pop("route_similarity_index"), paths["route_step_index"])
    # The route example joins methanol and ethyl bromide. The fragment example
    # forms the opposite C–O bond in the same source product.
    reaction = "[CH3:1][Br:2].[OH:3][CH2:4][CH3:5]>>[CH3:1][O:3][CH2:4][CH3:5]"
    source = tmp_path / "fragment.jsonl"
    source.write_text(json.dumps({
        "observation_id": "obs-fragment", "reaction_id": "example", "reference_id": "patent-1",
        "reaction_smiles": reaction, "admission_tier": "review", "admission_reasons": ["missing_time"],
        "reaction_observation": asdict(featurize_reaction(reaction).observation),
    }), "utf-8")
    paths["fragment_index"] = tmp_path / "fragment.sqlite"
    build_fragment_index(source, paths["fragment_index"])
    baseline = {"repository": str(ROOT), "code_files": code_manifest(ROOT),
                "environment": environment_versions(),
                "artifacts": {k: artifact_identity(v) for k, v in paths.items()}}
    root = tmp_path / "workspace"
    InvestigationStore.create(root, objective="Compare core joins", baseline=baseline)
    return root


def test_worker_replay_preserves_both_sources_and_input_atom_indices(workspace_root):
    history = [[[0, 1], [1, 2]]]
    with ScientificWorkspace.session(workspace_root) as workspace:
        event = workspace.run(OPERATION, {**QUERY, "known_constructions": history})
        call = workspace.store.read_artifact(event.artifact_ref)
        assert call["execution_status"] == "completed", call
        result = call["result"]
        assert set(result["sources"]) == {"fragments", "routes"}
        assert result["returned_count"] == 2, result
        for detailed in (False, True):
            summary = workspace.call_summary(event, detailed=detailed)["result_summary"]
            assert summary["sources"] == result["sources"]
            assert summary["known_constructions"] == history
            cards = {c["observation_id"]: c for c in summary["constructions"]}
            assert cards["obs-fragment"]["target_bond_options"] == [[[0, 1]]]
            assert cards["obs-root"]["target_bond_options"] == [[[1, 2]]]
            assert cards["obs-root"]["route_context"]["neighbors"]
            assert cards["obs-root"]["admission_tier"] == "review"
            context = cards["obs-root"]["origin_review"]
            assert context["comparison"] == "same_step_joins"
            assert context["projections"][0]["combined_joins"] == [[0, 1], [1, 2]]
            assert cards["obs-fragment"]["origin_review"]["scope"] == "single_step"
        replay = workspace.replay(event.artifact_ref)
        verification = workspace.store.read_artifact(replay.artifact_ref)
        assert verification["matches"] is True
        assert verification["result"]["execution"]["library_reused"] is True
        invalid = workspace.run_summary(OPERATION, {**QUERY, "known_constructions": [[[0, 4]]]})
        assert invalid["execution_status"] == "error"
        assert "No bond" in invalid["error"]["message"]


def test_missing_index_and_deadlines_are_distinct_from_no_matches(workspace_root, tmp_path, monkeypatch):
    baseline = InvestigationStore(workspace_root).manifest["baseline"]
    baseline["artifacts"].pop("route_step_index")
    root = tmp_path / "missing"
    InvestigationStore.create(root, objective="Missing artifact", baseline=baseline)
    missing = ScientificWorkspace(root).run_summary(OPERATION, QUERY)
    assert missing["execution_status"] == "error"
    assert "route_step_index" in missing["error"]["message"]

    def expire(self, directory, timeout):
        assert timeout == 90
        raise subprocess.TimeoutExpired("test", timeout)

    monkeypatch.setattr(FragmentWorker, "request", expire)
    with ScientificWorkspace.session(workspace_root) as workspace:
        invalid = workspace.run_summary(OPERATION, {**QUERY, "timeout_seconds": 121})
        assert invalid["execution_status"] == "error" and "120" in invalid["error"]["message"]
        timed_out = workspace.run_summary(OPERATION, QUERY)
        assert timed_out["execution_status"] == "timed_out"
        summary = timed_out["result_summary"]
        assert summary["search_status"] == "partial" and summary["stop_reason"] == "worker_deadline"
        assert all(s["returned_count"] is None for s in summary["sources"].values())


def test_large_route_context_keeps_source_coverage_and_locators(workspace_root):
    workspace = ScientificWorkspace(workspace_root)
    sources = {"routes": {"search_status": "partial"}, "fragments": {"search_status": "complete"}}
    event = workspace.store.append("call", {
        "operation": OPERATION, "execution_status": "completed", "result": {
            "sources": sources, "returned_count": 1, "search_status": "partial",
            "constructions": [{"observation_id": "obs-root", "citation": "US_TEST",
                               "route_context": {"neighbors": ["C" * 17000]}}],
        },
    })
    summary = workspace.call_summary(event)
    assert summary["inspection"]["summary_truncated"]
    assert summary["result_summary"]["sources"] == sources
    assert summary["result_summary"]["constructions"][0]["observation_id"] == "obs-root"


def test_stdio_offers_one_read_only_tool_with_hidden_pinned_artifacts(workspace_root, monkeypatch):
    sdk = pytest.importorskip("mcp.server.fastmcp")

    def inspect(server, transport):
        assert transport == "stdio"
        tool, = asyncio.run(server.list_tools())
        assert tool.name == OPERATION
        assert tool.annotations.readOnlyHint and not tool.annotations.openWorldHint
        assert not tool.annotations.destructiveHint
        assert set(tool.inputSchema["properties"]) == {*QUERY, "known_constructions", "known_route_joins", "limit"}
        assert set(tool.inputSchema["required"]) == set(QUERY)
        response = asyncio.run(server.call_tool(OPERATION, {
            **QUERY, "known_constructions": [[[0, 1]]], "known_route_joins": [[[0, 1], [1, 2]]],
        }))
        content = response[0] if isinstance(response, tuple) else response
        result = json.loads(content[0].text)
        assert result["execution_status"] == "completed", result
        assert "execution" not in result and str(workspace_root) not in str(result)
        assert set(result["sources"]) == {"routes", "fragments"}
        card, = result["constructions"]
        assert card["target_bond_options"] == [[[1, 2]]]
        assert card["origin_review"]["comparison"] == "same_route_joins"
        assert card["needs_comparison_review"]
        assert "_mapped_reaction" not in str(result)

    monkeypatch.setattr(sdk.FastMCP, "run", inspect)
    serve(workspace_root)
