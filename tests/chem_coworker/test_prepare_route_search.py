"""Verify the ready-to-use route investigation and optional chat configuration."""

import json

import pytest

from examples.ai_native import prepare_route_search as prepare


@pytest.fixture
def artifacts(tmp_path, monkeypatch):
    class Release:
        root = tmp_path
        manifest = {"release_id": "test", "artifacts": {
            name: {"sha256": name} for name in ("route_catalog", "evidence_catalog")
        }}

        def artifact(self, name):
            return tmp_path / name

    def snapshot(root, paths, **kwargs):
        assert paths["route_similarity_index"].is_file()
        assert paths["route_catalog"] == tmp_path / "route_catalog"
        assert paths["evidence_catalog"] == tmp_path / "evidence_catalog"
        return {"artifacts": {k: {"sha256": k} for k in paths}}

    monkeypatch.setattr(prepare, "resolve_processed_release", Release)
    monkeypatch.setattr(prepare, "capture_baseline", snapshot)
    return tmp_path / "search"


def test_reuse_verified_pinned_source(artifacts, monkeypatch):
    index = artifacts.parent / "index.sqlite"
    index.touch()
    calls = []

    def scan(path, query, *, expected_route_catalog_sha256, limit):
        calls.append((path, expected_route_catalog_sha256, limit))

    monkeypatch.setattr(prepare, "search_route_candidates", scan)
    root = prepare.prepare_search(artifacts, index=index)
    assert calls == [(index, "route_catalog", 1)]
    assert prepare.InvestigationStore(root).manifest["baseline"]["artifacts"]["route_similarity_index"]
    assert json.loads((artifacts / "artifacts.json").read_text("utf-8")) == {
        "processed_dataset": str(index.parent / "manifest.json"), "route_similarity_index": str(index)
    }
    with pytest.raises(FileExistsError):
        prepare.prepare_search(artifacts, index=index)


@pytest.mark.parametrize("match", [True, False])
def test_new_index_checks_catalog_before_opening(artifacts, monkeypatch, match):
    def build(source, destination, *, workers, progress):
        assert source == artifacts.parent / "route_catalog" and workers == 2
        progress({"indexed_route_count": 1})
        destination.touch()
        return {"route_catalog_sha256": "route_catalog" if match else "different"}

    monkeypatch.setattr(prepare, "build_route_similarity_index", build)
    if match:
        assert prepare.prepare_search(artifacts, index=None, workers=2).is_dir()
        assert json.loads((artifacts / "build.json").read_text("utf-8"))["release_id"] == "test"
    else:
        with pytest.raises(ValueError, match="differs"):
            prepare.prepare_search(artifacts, index=None, workers=2)
        assert not (artifacts / "workspace").exists()
