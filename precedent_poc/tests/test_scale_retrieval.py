"""Synthetic controls for literature-only retrieval and nested snapshot checks."""

import gzip
from hashlib import sha256
import json
from pathlib import Path

import pytest

from precedent_poc import Selection
from precedent_poc.build import build
from precedent_poc.checks import scale_retrieval as scale
from precedent_poc.checks.paired_reference import PANEL
from precedent_poc.checks.site_check import LEVELS


def _snapshot(folder: Path, rows: list[tuple]) -> None:
    sample = folder / "sample.jsonl.gz"
    with gzip.open(sample, "wt", encoding="utf-8") as file:
        for oid, smiles, count, ref in rows:
            row = {
                "schema_version": "source_observation.v1", "observation_id": oid,
                "source": {"corpus_id": "lab" if oid == "lab" else scale._LITERATURE,
                           "reference": ref},
                "reaction": {"reaction_smiles": smiles}, "ingestion_status": "review",
                "conditions": {"components": [], "declared_stage_count": count, "warnings": []},
            }
            file.write(json.dumps(row) + "\n")
    (folder / "sample_manifest.json").write_text(json.dumps({
        "schema_version": "precedent_sample.v1", "row_count": len(rows),
        "sha256": sha256(sample.read_bytes()).hexdigest(),
    }), encoding="utf-8")
    build(folder, workers=1)


@pytest.fixture
def data(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    monkeypatch.setattr(scale, "SIZES", {"small": 4, "large": 6})
    monkeypatch.setattr(scale, "PANEL_SIZE", 2)
    folder = tmp_path / "scale"
    folder.mkdir()
    panel = json.loads(PANEL.read_bytes())
    panel["cases"] = {key: panel["cases"][key] for key in ("C13", "C14")}
    (folder / "panel.json").write_text(json.dumps(panel), encoding="utf-8")
    target = panel["cases"]["C14"]["reaction"]
    local = "Nc1ccccc1.Brc1ccccc1>>c1ccc(Nc2ccccc2)cc1"
    rows = [("a", target, 1, "ref"), ("b", target, 2, "other"),
            ("c", local, 1, " "), ("d", local, None, "third")]
    _snapshot(tmp_path, rows + [("lab", target, 1, "lab")])
    _snapshot(folder, rows + [("e", target, 1, "ref"), ("f", local, 1, "fourth")])
    return tmp_path


def test_nested_literature(data: Path) -> None:
    small = scale.evaluate("small", data)
    large = scale.evaluate("large", data)
    assert small["observations"] == 4 and large["observations"] == 6
    assert large["baseline"]["database"] == small["database"]
    assert large["baseline"]["superset"] and large["cases"]["C13"]["direct"]["local"] == 0
    case = large["cases"]["C14"]
    assert case["parity"] and case["cold_seconds"] >= 0 and case["warm_seconds"] >= 0
    assert case["indexed"] == {k: case["direct"][k] for k in LEVELS}
    for level in LEVELS:
        assert case["direct"][level] == (6 if level == "local" else 3)
        assert case["single_stage"][level] == (4 if level == "local" else 2)
        assert case["referenced_single_stage"][level] == (3 if level == "local" else 2)
        assert case["distinct_reference_text"][level] == (4 if level == "local" else 2)
        assert case["single_stage_distinct_reference_text"][level] == (2 if level == "local" else 1)
    for size, summary in (("small", small), ("large", large)):
        output = data / "scale" / size
        assert json.loads((output / "reference.json").read_bytes()) == summary
        hits = (output / "reference_hits.jsonl").read_bytes()
        assert summary["hits_sha256"] == sha256(hits).hexdigest()
        assert all(json.loads(line)["source"] == scale._LITERATURE for line in hits.splitlines())


def test_detail_id_mismatch(data: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    direct = scale._direct
    monkeypatch.setattr(scale, "_direct", lambda graph, q:
                        {"local"} if "joint" in direct(graph, q) else set(LEVELS))
    with pytest.raises(ValueError, match="electrophile_detail mismatch"):
        scale.evaluate("small", data)
    assert not (data / "scale" / "small").exists()


def test_duplicate_ids(data: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    query = Selection.at_site
    monkeypatch.setattr(Selection, "at_site", lambda pool, text: list(query(pool, text)) * 2)
    with pytest.raises(ValueError, match="duplicate indexed"):
        scale.evaluate("small", data)


def test_lost_levels_and_tampering(data: Path) -> None:
    report = scale.evaluate("small", data)
    folder = data / "scale" / "small"
    records = folder / "reference_hits.jsonl"
    altered = records.read_bytes().replace(b'"joint"', b'"missing"')
    records.write_bytes(altered)
    with pytest.raises(ValueError, match="Small reference inputs changed"):
        scale.evaluate("large", data)
    report["hits_sha256"] = sha256(altered).hexdigest()
    (folder / "reference.json").write_text(json.dumps(report), encoding="utf-8")
    with pytest.raises(ValueError, match="lost or changed levels"):
        scale.evaluate("large", data)
    assert not (data / "scale" / "large").exists()
