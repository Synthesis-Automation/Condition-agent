"""Link step-level evidence to previous saved calls and keep alerts in compact views."""

from pathlib import Path

from tests.chem_coworker.test_workspace_reported_experiments import _workspace
from tests.condition_recommender.test_reported_experiments import (
    REACTION, assay, catalog, source_record,
)

OPERATION = "collect_route_evidence"


def test_reuse_lookup_and_previous_call_and_replay(tmp_path: Path) -> None:
    db = catalog(tmp_path, [source_record("obs", outcomes=[assay(0)])])
    w = _workspace(tmp_path / "workspace", evidence_catalog=db)
    lookup = w.run("lookup_reported_experiments", {"reaction_smiles": REACTION})
    claim = {"step": 1, "reaction_smiles": REACTION, "url": "https://example.org/a", "locator": "3a"}
    original = {"route_id": "first", "reactions": [REACTION], "evidence": [claim]}
    first = w.run(OPERATION, {"target_smiles": "CCO", "routes": [original]})
    args = {"target_smiles": "CCO", "routes": [{"route_id": "b", "reactions": ["CCBr.O>>OCC"]}],
            "previous_ref": first.artifact_ref, "lookup_refs": [lookup.artifact_ref]}
    event = w.run(OPERATION, args)
    call = w.store.read_artifact(event.artifact_ref)
    assert call["execution_status"] == "completed", call
    assert set(event.evidence_refs) == {lookup.artifact_ref, first.artifact_ref}
    result = call["result"]
    assert result["groups"][0]["positions"][0]["pointer"] == "shared"
    assert result["lookups"][0]["reference"] == lookup.artifact_ref
    summary = w.call_summary(event)["result_summary"]
    assert summary["groups"][0]["zero_or_trace_count"] == 1
    assert w.store.read_artifact(w.replay(event.artifact_ref).artifact_ref)["matches"]
    for change in ({"previous_ref": lookup.artifact_ref}, {"lookup_refs": [first.artifact_ref]}):
        error = w.run_summary(OPERATION, {**args, **change})
        assert error["execution_status"] == "error" and "completed" in error["error"]["message"]


def test_preview_preserves_adverse_claim_in_last_step(tmp_path: Path) -> None:
    w = _workspace(tmp_path / "workspace")
    steps = ["C" * i + "Br.O>>" + "C" * i + "O" for i in range(1, 13)]
    claims = [{"step": 12, "reaction_smiles": steps[-1], "url": "https://example.org/p",
               "locator": "12", "assessment": "adverse", "observed": "No product detected."}]
    route = {"route_id": "a", "reactions": steps, "evidence": claims}
    ev = w.run(OPERATION, {"target_smiles": "C" * 12 + "O", "routes": [route]})
    for detailed in (False, True):
        view = w.call_summary(ev, detailed=detailed)["result_summary"]
        assert view["groups_omitted"] > 0
        assert view["groups"][0]["positions"] == [["a", 12, "direct"]]
        assert view["adverse_indices"] == [0] and len(view["missing_group_indices"]) == 11
