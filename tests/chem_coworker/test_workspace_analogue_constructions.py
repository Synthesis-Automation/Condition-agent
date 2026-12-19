"""Verify automatic analogue searches and separate unverified lead views."""

import json
import subprocess
import sys
from types import SimpleNamespace

from chem_coworker.scientific_workspace import InvestigationStore, ScientificWorkspace
from chem_coworker.scientific_workspace.adapters.fragment_search import FragmentWorker, _worker
from tests.chem_coworker import test_workspace_alternative_constructions as fixtures


workspace_root = fixtures.workspace_root
OPERATION = "find_analogue_constructions"
QUERY = {
    "target_smiles": "CC(=O)Nc1ccc(F)cc1",
    "routes": [{"route_id": "draft", "reactions": [
        "Nc1ccccc1.F>>Nc1ccc(F)cc1",
        "Nc1ccc(F)cc1.CC(=O)Cl>>CC(=O)Nc1ccc(F)cc1",
    ]}],
}


def test_real_analogue_worker_runs_target_search_and_replays(workspace_root):
    target = "Fc1ccc(-c2ccccc2)cc1"
    query = {
        "target_smiles": target,
        "routes": [{"route_id": "draft", "reactions": ["Fc1ccc(Br)cc1.OB(O)c1ccccc1>>" + target]}],
    }
    with ScientificWorkspace.session(workspace_root) as w:
        event = w.run(OPERATION, query)
        call = w.store.read_artifact(event.artifact_ref)
        assert call["execution_status"] == "completed", call
        summary = w.call_summary(event)["result_summary"]
        assert summary["schema_version"] == "analogue_constructions.v1" and summary["scope"] == "target"
        assert summary["focus_smiles"] == target
        assert summary["ranking"] == "not_performed" and summary["experimental_feasibility"] == "not_established"
        assert summary["returned_count"] == 0 and not summary["leads"]
        assert 1 <= len(summary["queries"]) <= 4
        assert w.store.read_artifact(w.replay(event.artifact_ref).artifact_ref)["matches"]
        invalid = w.run_summary(OPERATION, {**query, "limit": 7})
        assert invalid["execution_status"] == "error" and "limit" in invalid["error"]["message"]


def _result() -> dict:
    """Provide an illustrative worker response independent of index contents."""
    core = "Nc1ccccc1"
    query = {
        "core_smiles": core, "search_status": "partial", "stop_reason": "source_shortlist",
        "sources": {"routes": {"search_status": "complete"}, "fragments": {"search_status": "partial"}},
        "draft_history": {
            "comparison_complete_in_model": False, "warnings": ["Unresolved join."],
            "routes": [{"route_id": "draft", "unresolved_steps": [1], "core_joins": []}],
        },
    }
    lead = {
        "core_smiles": core, "observation_id": "obs-1", "reference_id": "pub-1", "citation": "Example 1",
        "source_url": "https://example.org/pub-1", "reactants_smiles": "Cc1ccc(Br)cc1.N",
        "product_smiles": "Cc1ccc(N)cc1", "product_bonds": [[4, 5]],
        "target_bond_options": [[[0, 1]]], "possible_new_bond_options": [[[0, 1]]],
        "comparison": "indeterminate", "transfer_cautions": ["Different substituent."],
        "source_warnings": ["Check the product."],
        "transfer_context": {
            "changes_at_join": False, "changes_adjacent_to_join": False, "join_environment_match": True,
            "stereo_review": False, "ring_review": False, "max_different_sites": 1,
            "alignments": [{"differences": [{"site": 4}]}],
        },
    }
    return {
        "schema_version": "analogue_constructions.v1", "scope": "intermediate",
        "target_smiles": QUERY["target_smiles"], "focus_smiles": "Nc1ccc(F)cc1",
        "search_status": "partial", "stop_reason": "source_shortlist", "queries": [query],
        "returned_count": 0, "leads": [], "review_only_count": 1, "review_only": [lead],
        "ranking": "not_performed", "experimental_feasibility": "not_established",
        "limitations": ["Unverified analogue."], "warnings": [], "excluded": {},
    }


def test_pinned_session_and_replay_exclude_only_telemetry(workspace_root, monkeypatch):
    seen = []
    session = SimpleNamespace(library=None, library_loads=0)

    def search(**kwargs):
        seen.append(kwargs)
        assert kwargs["_session"] is session
        session.library = object()
        session.library_loads = 1
        result = _result()
        result["queries"][0]["execution"] = {"elapsed_seconds": len(seen)}
        if len(seen) == 3:
            result["review_only"][0]["transfer_context"]["ring_review"] = True
        return result

    def request(self, directory, timeout):
        assert timeout == 90
        _worker(directory, session, "test-session")
        return json.loads((directory / "result.json").read_bytes())

    monkeypatch.setitem(sys.modules, "core_retrosynthesis.analogue_constructions",
                        SimpleNamespace(find_analogue_constructions=search))
    monkeypatch.setattr(FragmentWorker, "request", request)
    with ScientificWorkspace.session(workspace_root) as w:
        entry = next(item for item in w.operations.catalog() if item["name"] == OPERATION)
        assert set(entry["required_artifacts"]) == {
            "fragment_index", "route_step_index", "route_catalog", "evidence_catalog",
        }
        assert "intermediate_smiles" in entry["signature"] and "core_smiles" not in entry["signature"]
        args = {**QUERY, "intermediate_smiles": "Nc1ccc(F)cc1"}
        event = w.run(OPERATION, args)
        call = w.store.read_artifact(event.artifact_ref)
        assert call["execution_status"] == "completed" and call["arguments"] == args
        request = seen[0]
        assert request["limit"] == 3 and all(request[k] == v for k, v in args.items())
        pins = w.store.manifest["baseline"]["artifacts"]
        for key in entry["required_artifacts"]:
            assert request["index_path" if key == "fragment_index" else key] == pins[key]["path"]
        assert request["expected_route_catalog_sha256"] == pins["route_catalog"]["sha256"]
        for detailed in (False, True):
            preview = w.call_summary(event, detailed=detailed)["result_summary"]
            assert preview["scope"] == "intermediate" and preview["focus_smiles"] == args["intermediate_smiles"]
            assert preview["target_smiles"] == args["target_smiles"]
            assert preview["search_status"] == "partial" and preview["limitations"] == ["Unverified analogue."]
            assert not preview["leads"] and preview["returned_count"] == 0
            query, = preview["queries"]
            assert query["sources"]["fragments"]["search_status"] == "partial"
            assert not query["draft_history"]["comparison_complete_in_model"]
            assert query["draft_history"]["routes"][0]["unresolved_steps"] == [1]
            row, = preview["review_only"]
            assert row["source_url"] == "https://example.org/pub-1" and row["source_warnings"]
            assert row["transfer_cautions"] and row["comparison"] == "indeterminate"
            context = row["transfer_context"]
            assert context["join_environment_match"] and not context["changes_adjacent_to_join"]
            assert context["alignment_count"] == 1 and ("alignments" in context) == detailed
        replay = w.store.read_artifact(w.replay(event.artifact_ref).artifact_ref)
        assert replay["matches"] and replay["result"]["execution"]["library_reused"]
        assert not w.store.read_artifact(w.replay(event.artifact_ref).artifact_ref)["matches"]


def test_page_whole_placements_and_keep_review_only_separate(workspace_root):
    w = ScientificWorkspace(workspace_root)
    data = _result()
    bonds = [[[i, i + 1] for i in range(8)]]
    data["leads"] = [{**data["review_only"][0], "possible_new_bond_options": bonds,
                      "observation_id": f"lead-{i}"} for i in range(5)]
    data["returned_count"] = 5
    data["queries"] *= 4
    for oversized in (False, True):
        if oversized:
            data["leads"][0]["reactants_smiles"] = "C" * 17000
        event = w.store.append("call", {"operation": OPERATION, "result": data, "execution_status": "completed"})
        for detailed in (False, True):
            summary = w.call_summary(event, detailed=detailed)
            preview = summary["result_summary"]
            assert preview["returned_count"] == 5 and preview["review_only_count"] == 1
            assert preview["review_only"][0]["observation_id"] == "obs-1"
            assert preview["leads"][0]["observation_id"] == "lead-0"
            assert len(preview["queries"]) == 4
            if oversized:
                assert summary["inspection"]["locators_only"]
                assert "reactants_smiles" not in preview["leads"][0]
                assert "possible_new_bond_options" not in preview["leads"][0]
            else:
                assert preview["leads"][0]["possible_new_bond_options"] == bonds
                assert preview["leads_omitted"] == (0 if detailed else 2)


def test_deadline_and_missing_pins_do_not_establish_absence(workspace_root, tmp_path, monkeypatch):
    baseline = InvestigationStore(workspace_root).manifest["baseline"]
    baseline["artifacts"].pop("route_step_index")
    root = tmp_path / "missing"
    InvestigationStore.create(root, objective="Check unpinned records", baseline=baseline)
    missing = ScientificWorkspace(root).run_summary(OPERATION, QUERY)
    assert missing["execution_status"] == "error" and "route_step_index" in missing["error"]["message"]

    def expire(self, directory, timeout):
        assert timeout == 120
        raise subprocess.TimeoutExpired("test", timeout)

    monkeypatch.setattr(FragmentWorker, "request", expire)
    with ScientificWorkspace.session(workspace_root) as w:
        invalid = w.run_summary(OPERATION, {**QUERY, "timeout_seconds": 121})
        assert invalid["execution_status"] == "error" and "120" in invalid["error"]["message"]
        timed_out = w.run_summary(OPERATION, {**QUERY, "timeout_seconds": 120})
        assert timed_out["execution_status"] == "timed_out"
        preview = timed_out["result_summary"]
        assert preview["search_status"] == "partial" and preview["stop_reason"] == "worker_deadline"
        assert preview["returned_count"] is None and preview["review_only_count"] is None
        assert not preview["leads"] and not preview["review_only"]
        assert all(m["search_status"] == "unknown" for m in preview["sources"].values())
