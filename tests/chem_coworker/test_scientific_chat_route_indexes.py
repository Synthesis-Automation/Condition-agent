"""Default chat uses compatible local route indexes while explicit experiments stay isolated."""

import json
from pathlib import Path
import sqlite3

import pytest

from app.web_api.scientific_data import chat_artifacts
from chem_coworker.scientific_workspace import InvestigationStore, ScientificWorkspace
from chem_coworker.scientific_workspace.agent_context.prompts import investigation_prompt
from chem_coworker.scientific_workspace.core.baseline import capture_baseline
from condition_recommender.corpus_io import file_sha256
from core_retrosynthesis.route_step_index import build_route_step_index
from tests.chem_coworker.test_workspace_route_examples import _artifacts


ROOT = Path(__file__).resolve().parents[2]
CONFIG = Path("examples/ai_native/artifacts.local.example.json")


@pytest.fixture
def release(tmp_path: Path) -> Path:
    """Make a small real release, active manifest and two optional indexes."""
    data = tmp_path / "datasets"
    folder = data / "release"
    folder.mkdir(parents=True)
    paths = _artifacts(folder)
    indexes = data / "route_indexes"
    indexes.mkdir()
    routes = paths.pop("route_similarity_index").rename(indexes / "routes.sqlite")
    build_route_step_index(paths["route_catalog"], routes, indexes / "steps.sqlite")
    manifest = folder / "manifest.json"
    manifest.write_text(json.dumps({
        "schema_version": "processed_reaction_release.v1", "build_complete": True,
        "artifacts": {
            key: {"relative_path": path.name, "size_bytes": path.stat().st_size, "sha256": file_sha256(path)}
            for key, path in paths.items()
        },
    }), encoding="utf-8")
    (data / "manifest.json").write_text(json.dumps({
        "schema_version": "processed_reaction_active.v1", "release_manifest": "release/manifest.json",
        "sha256": file_sha256(manifest),
    }), encoding="utf-8")
    (tmp_path / CONFIG).parent.mkdir(parents=True)
    (tmp_path / CONFIG).write_text(json.dumps({
        "processed_dataset": "datasets/manifest.json", "stock_index": "local-stock",
    }), encoding="utf-8")
    return tmp_path


def test_default_optional_indexes_and_explicit_research_control(release: Path) -> None:
    before = chat_artifacts(release / CONFIG, repository=release)
    selected = chat_artifacts(None, repository=release)
    assert before == {"stock_index": "local-stock", "processed_dataset": "datasets/manifest.json"}
    assert selected["stock_index"] == before["stock_index"]
    assert Path(selected["processed_dataset"]) == release / "datasets/release/manifest.json"
    assert Path(selected["route_step_index"]).name == "steps.sqlite"
    assert Path(selected["route_similarity_index"]).name == "routes.sqlite"
    # A release switch cannot silently change the catalog selected alongside these files.
    (release / "datasets/manifest.json").write_text("{}", encoding="utf-8")
    baseline = capture_baseline(ROOT, {name: release / value for name, value in selected.items()})
    root = release / "chat"
    InvestigationStore.create(root, objective="Check ordinary chat configuration", baseline=baseline)
    workspace = ScientificWorkspace(root)
    event = workspace.run("find_similar_routes", {"target_smiles": "CCOCC"})
    assert workspace.store.read_artifact(event.artifact_ref)["result"]["returned_count"] == 1
    prompt = investigation_prompt(workspace, "Find routes")
    lines = {line.split(":")[0]: line for line in prompt.splitlines() if line.startswith("- find_")}
    assert "unavailable in this investigation" not in lines["- find_similar_routes"]
    assert "unavailable in this investigation" not in lines["- find_intermediate_alternatives"]
    assert "missing fragment_index" in lines["- find_analogue_constructions"]
    assert "Do not invoke the built-in multistep planner" in prompt
    assert "w.task_guide('retrosynthesis')" in prompt
    assert "scientific_answer.v2" in prompt


@pytest.mark.parametrize("filename,disabled,remaining", [
    ("routes.sqlite", "route_similarity_index", "route_step_index"),
    ("steps.sqlite", "route_step_index", "route_similarity_index"),
])
def test_invalid_or_missing_optional_index_is_isolated(
    release: Path, filename: str, disabled: str, remaining: str, caplog: pytest.LogCaptureFixture,
) -> None:
    path = release / "datasets/route_indexes" / filename
    path.write_bytes(b"invalid index")
    selected = chat_artifacts(None, repository=release)
    assert disabled not in selected and remaining in selected
    assert disabled in caplog.text
    path.unlink()
    assert chat_artifacts(None, repository=release) == selected


def test_indexes_from_another_route_catalog_are_omitted(release: Path, caplog: pytest.LogCaptureFixture) -> None:
    for path in (release / "datasets/route_indexes").glob("*.sqlite"):
        db = sqlite3.connect(path)
        try:
            with db:
                row = json.loads(db.execute("SELECT payload FROM metadata").fetchone()[0])
                row["route_catalog_sha256"] = "0" * 64
                db.execute("UPDATE metadata SET payload = ?", (json.dumps(row),))
        finally:
            db.close()
    assert chat_artifacts(None, repository=release) == chat_artifacts(release / CONFIG, repository=release)
    assert caplog.text.count("different route catalog") == 2
