"""Verify exact intermediate and analogue evidence across the workspace boundary."""

from __future__ import annotations

import json
import subprocess
import sys
from types import SimpleNamespace

from chem_coworker.scientific_workspace import InvestigationStore, ScientificWorkspace
from chem_coworker.scientific_workspace.adapters.fragment_search import FragmentWorker, _worker
from tests.chem_coworker import test_workspace_alternative_constructions as fixtures


workspace_root = fixtures.workspace_root
OPERATION = "find_alternative_branches"
QUERY = {"target_smiles": "COCCC", "core_smiles": "CCOC", "known_route_joins": [[[1, 2]]]}


def test_real_worker_preserves_exact_intermediate_evidence(workspace_root):
    with ScientificWorkspace.session(workspace_root) as w:
        event = w.run(OPERATION, {**QUERY, "intermediates": ["CCOC"]})
        call = w.store.read_artifact(event.artifact_ref)
        assert call["execution_status"] == "completed", call
        summary = w.call_summary(event)["result_summary"]
        branch, = summary["branches"]
        assert branch["product_smiles"] == "CCOC"
        assert branch["connectivity_scope"] == "inferred_from_source_molecular_identity"
        assert [s["step"] for s in branch["steps"]] == [1, 2, 3]
        assert branch["steps"][-1]["observation_id"] == "obs-root"
        assert branch["steps"][-1]["citation"] == "US_TEST"
        assert branch["steps"][-1]["reaction_smiles"] == "CCBr.CO>>CCOC"
        assert any("no diversity credit" in text for text in summary["limitations"])
        replay = w.store.read_artifact(w.replay(event.artifact_ref).artifact_ref)
        assert replay["matches"] is True and replay["result"]["execution"]["library_reused"] is True
        missing = w.run_summary(OPERATION, {**QUERY, "known_route_joins": []})
        assert missing["execution_status"] == "error" and "known_route_joins" in missing["error"]["message"]


def _result() -> dict:
    return {
        "search_status": "partial", "stop_reason": "source_shortlist",
        "known_route_joins": QUERY["known_route_joins"], "returned_count": 2,
        "sources": {"routes": {"search_status": "complete"}, "fragments": {"search_status": "partial"}},
        "intermediate_search": {"search_status": "complete", "returned_count": 1},
        "alternatives": [{
            "observation_id": "obs-fragment", "citation": "US_TEST", "reactants_smiles": "CBr.CCO",
            "product_smiles": "CCOC", "target_bond_options": [[[0, 1]]], "new_bond_options": [[[0, 1]]],
            "comparison": "different_joins", "transfer_cautions": ["Unverified transfer."],
            "transfer_context": {"changes_at_join": True, "alignments": [{"differences": []}]},
        }],
        "branches": [{
            "route_id": "test-route", "product_smiles": "CCOC", "steps": [{
                "reaction_smiles": "CCBr.CO>>CCOC", "step_id": "test-step",
                "observation_id": "obs-root", "citation": "US_TEST_2",
            }],
        }],
        "limitations": ["An exact preparation alone earns no diversity credit."],
    }


def test_pinned_branch_query_reuses_worker_and_replays_both_sources(workspace_root, monkeypatch):
    seen = []
    session = SimpleNamespace(library=None, library_loads=0)

    def search(**kwargs):
        seen.append(kwargs)
        assert kwargs["_session"] is session
        session.library = object()
        session.library_loads = 1
        return _result()

    def request(self, directory, timeout):
        assert timeout == 90
        _worker(directory, session, "test-session")
        return json.loads((directory / "result.json").read_bytes())

    monkeypatch.setitem(sys.modules, "core_retrosynthesis.alternative_branches",
                        SimpleNamespace(find_alternative_branches=search))
    monkeypatch.setattr(FragmentWorker, "request", request)
    with ScientificWorkspace.session(workspace_root) as w:
        event = w.run(OPERATION, {**QUERY, "intermediates": ["CCOC"]})
        call = w.store.read_artifact(event.artifact_ref)
        assert call["execution_status"] == "completed", call
        request = seen[0]
        assert request["limit"] == 3 and request["intermediates"] == ["CCOC"]
        assert request["known_route_joins"] == QUERY["known_route_joins"]
        assert "known_constructions" not in request
        pinned = w.store.manifest["baseline"]["artifacts"]
        assert request["expected_route_catalog_sha256"] == pinned["route_catalog"]["sha256"]
        for name in ("route_step_index", "route_catalog", "evidence_catalog", "fragment_index"):
            assert request["index_path" if name == "fragment_index" else name] == pinned[name]["path"]
        for detailed in (False, True):
            preview = w.call_summary(event, detailed=detailed)["result_summary"]
            assert preview["search_status"] == "partial"
            assert preview["intermediate_search"]["search_status"] == "complete"
            assert preview["alternatives"][0]["new_bond_options"] == [[[0, 1]]]
            assert preview["alternatives"][0]["transfer_context"]["changes_at_join"] is True
            assert preview["alternatives"][0]["transfer_cautions"]
            assert preview["branches"][0]["steps"][0] == _result()["branches"][0]["steps"][0]
            assert preview["limitations"] == _result()["limitations"]
        replay = w.store.read_artifact(w.replay(event.artifact_ref).artifact_ref)
        assert replay["matches"] is True
        assert replay["result"]["execution"]["library_reused"] is True
        assert w.run_summary(OPERATION, QUERY)["execution_status"] == "completed"
        assert seen[-1]["intermediates"] == []


def test_branch_timeout_and_missing_pins_do_not_report_absence(workspace_root, monkeypatch, tmp_path):
    baseline = InvestigationStore(workspace_root).manifest["baseline"]
    baseline["artifacts"].pop("route_step_index")
    root = tmp_path / "missing"
    InvestigationStore.create(root, objective="Check missing index", baseline=baseline)
    missing = ScientificWorkspace(root).run_summary(OPERATION, QUERY)
    assert missing["execution_status"] == "error" and "route_step_index" in missing["error"]["message"]

    def expire(self, directory, timeout):
        assert timeout == 120
        raise subprocess.TimeoutExpired("test", timeout)

    monkeypatch.setattr(FragmentWorker, "request", expire)
    with ScientificWorkspace.session(workspace_root) as w:
        invalid = w.run_summary(OPERATION, {**QUERY, "timeout_seconds": 121})
        assert invalid["execution_status"] == "error" and "120" in invalid["error"]["message"]
        limited = w.run_summary(OPERATION, {**QUERY, "timeout_seconds": 120})
        assert limited["execution_status"] == "timed_out"
        preview = limited["result_summary"]
        assert preview["alternatives"] == preview["branches"] == []
        assert preview["intermediate_search"]["returned_count"] is None
        assert all(meta["search_status"] == "unknown" for meta in preview["sources"].values())


def test_preview_preserves_whole_joins_and_locators_when_large(workspace_root):
    w = ScientificWorkspace(workspace_root)
    data = _result()
    data["document_lead_count"] = 1
    data["document_leads"] = [{
        "observation_id": "paper", "citation": "US_OTHER", "scope": "peripheral_step_only",
        "caution": "Verify earlier experiments.", "product_smiles": "CCO",
    }]
    bonds = [[[i, i + 1] for i in range(8)]]
    data["alternatives"][0]["new_bond_options"] = bonds
    data["branches"][0]["steps"] *= 7
    event = w.store.append("call", {"operation": OPERATION, "result": data, "execution_status": "completed"})
    for detailed, omitted in ((False, 4), (True, 1)):
        preview = w.call_summary(event, detailed=detailed)["result_summary"]
        assert preview["document_leads"][0]["scope"] == "peripheral_step_only"
        assert preview["document_lead_count"] == 1 and preview["returned_count"] == 2
        assert preview["alternatives"][0]["new_bond_options"] == bonds
        assert preview["branches"][0]["steps_omitted"] == omitted
        assert preview["branches"][0]["terminal_step"]["step_id"] == "test-step"
    data["alternatives"][0]["reactants_smiles"] = "C" * 17000
    event = w.store.append("call", {"operation": OPERATION, "result": data, "execution_status": "completed"})
    preview = w.call_summary(event)
    assert preview["inspection"]["locators_only"]
    assert preview["result_summary"]["alternatives"][0]["observation_id"] == "obs-fragment"
    assert "reactants_smiles" not in preview["result_summary"]["alternatives"][0]
    assert preview["result_summary"]["branches"][0]["route_id"] == "test-route"
    assert preview["result_summary"]["document_leads"][0]["citation"] == "US_OTHER"
    assert "product_smiles" not in preview["result_summary"]["document_leads"][0]
    assert preview["result_summary"]["sources"] == data["sources"]
