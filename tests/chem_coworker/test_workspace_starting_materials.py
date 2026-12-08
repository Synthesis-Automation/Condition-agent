"""Starting-material discovery, summaries, evidence recording and replay."""

import json
from pathlib import Path

import pytest

from cas_tools.local_stock import build_local_stock
from cas_tools.molecule_index import build_canonical_molecule_index
from chem_coworker.scientific_workspace import InvestigationStore, ScientificWorkspace
from chem_coworker.scientific_workspace.core.baseline import (
    artifact_identity, code_manifest, environment_versions,
)
from chem_coworker.scientific_workspace.views.brief_summaries import summarize_call_brief
from condition_recommender.fragment_index import build_fragment_index


@pytest.fixture
def workspace(tmp_path):
    source = tmp_path / "source.jsonl"
    source.write_text(json.dumps({"observation_id": "obs-1", "reaction_id": "rxn-1",
                                  "reference_id": "ref-1", "reaction_smiles": "CC=O>>CCO"}), "utf-8")
    index = tmp_path / "index.sqlite"
    build_fragment_index(source, index)
    local_csv = tmp_path / "local.csv"
    local_csv.write_text("序号,名称,物料.规格型号,CAS,SMILES\n1,Water,,7732-18-5,O\n", "utf-8")
    local = tmp_path / "local.sqlite"
    build_local_stock(local_csv, local, tmp_path / "cleaned.csv")
    literature_csv = tmp_path / "literature.csv"
    literature_csv.write_text("compound_smiles,citation\nCCO,Literature citation\n", "utf-8")
    literature = tmp_path / "literature.sqlite"
    build_canonical_molecule_index(literature_csv, literature, provenance_columns=("citation",))
    root = Path(__file__).resolve().parents[2]
    baseline = {"repository": str(root), "code_files": code_manifest(root),
                "environment": environment_versions(),
                "artifacts": {"fragment_index": artifact_identity(index),
                              "local_stock_index": artifact_identity(local),
                              "stock_portfolio": artifact_identity(tmp_path / "missing.sqlite"),
                              "literature_molecule_index": artifact_identity(literature)}}
    InvestigationStore.create(tmp_path / "workspace", objective="Assess route leaves", baseline=baseline)
    return ScientificWorkspace(tmp_path / "workspace")


@pytest.mark.parametrize("smiles,options,reason,availability", [
    ("O", {}, "local_stock_list", "readily_available"),
    ("CCO", {"allow_literature_stop": True}, "common_commercial_registry", "readily_available"),
    ("CO", {"allow_common_commercial": False}, "no_eligible_stock", "readily_available"),
    ("O", {"unavailable_starting_materials": ["O"]}, "explicitly_unavailable", "unknown"),
])
def test_recorded_decisions_summary_and_replay(workspace, smiles, options, reason, availability):
    catalog = {item["name"]: item for item in workspace.operations.catalog()}
    assert catalog["assess_starting_material"]["required_artifacts"] == []
    assert workspace.capabilities()["starting_material_assessment"]["availability_verified"] is False
    event = workspace.run("assess_starting_material", {"smiles": smiles, **options})
    payload = workspace.store.read_artifact(event.artifact_ref)
    assert payload["execution_status"] == "completed", payload
    assert payload["result"]["stop_reason"] == reason
    detailed = workspace.call_summary(event)["result_summary"]
    brief = summarize_call_brief(payload)["result_summary"]
    for summary in (detailed, brief):
        assert summary["stop_reason"] == reason
        assert summary["availability"] == availability
        assert summary["stock_check"]["schema_version"] == "stock_check.v2"
        assert summary["stop_expansion"] == (reason in {"local_stock_list", "common_commercial_registry"})
        if options.get("allow_literature_stop"):
            assert summary["literature"]["precedents"][0]["observation_id"] == "obs-1"
    replay = workspace.replay(event.artifact_ref)
    assert workspace.store.read_artifact(replay.artifact_ref)["matches"] is True


def test_invalid_material_remains_recorded_error(workspace):
    event = workspace.run("assess_starting_material", {"smiles": "not_smiles"})
    payload = workspace.store.read_artifact(event.artifact_ref)
    assert payload["execution_status"] == "error"


def test_worker_checks_the_configured_level1_index(workspace):
    local = Path(workspace.store.manifest["baseline"]["artifacts"]["local_stock_index"]["path"])
    result = workspace.operations.check_level1_stock_access()
    assert result["status"] == "readable" and result["registry_included"] is True
    assert Path(result["path"]) == local
    local.unlink()
    assert workspace.operations.check_level1_stock_access()["status"] == "missing"
    local.write_bytes(b"invalid index")
    assert workspace.operations.check_level1_stock_access()["status"] == "unavailable"
