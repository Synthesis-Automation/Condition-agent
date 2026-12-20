"""Synthetic controls for paired retrieval and stage-count comparisons."""

import gzip
from hashlib import sha256
import json
from pathlib import Path

import pytest

from precedent_poc import Database, Selection
from precedent_poc.build import build
from precedent_poc.checks import paired_reference as paired
from precedent_poc.checks.site_check import LEVELS


@pytest.fixture(scope="module")
def snapshot(tmp_path_factory: pytest.TempPathFactory) -> Path:
    panel = json.loads(paired.PANEL.read_bytes())
    assert list(panel["cases"]) == [f"C{i}" for i in range(13, 21)]
    target = panel["cases"]["C14"]["reaction"]
    local = "Nc1ccccc1.Brc1ccccc1>>c1ccc(Nc2ccccc2)cc1"
    rows = [("b", target, 2), ("a", target, 1), ("c", local, None), ("d", local, 1)]
    folder = tmp_path_factory.mktemp("paired")
    sample = folder / "sample.jsonl.gz"
    with gzip.open(sample, "wt", encoding="utf-8") as stream:
        for oid, smiles, count in rows:
            row = {
                "schema_version": "source_observation.v1", "observation_id": oid,
                "source": {"corpus_id": paired._LITERATURE if oid != "d" else "lab",
                           "reference": "same text"},
                "reaction": {"reaction_smiles": smiles}, "ingestion_status": "review",
                "conditions": {"components": [], "declared_stage_count": count, "warnings": []},
            }
            stream.write(json.dumps(row) + "\n")
    (folder / "sample_manifest.json").write_text(json.dumps({
        "schema_version": "precedent_sample.v1", "row_count": len(rows),
        "sha256": sha256(sample.read_bytes()).hexdigest(),
    }), encoding="utf-8")
    return build(folder, workers=1)


def test_paired_evidence(snapshot: Path, tmp_path: Path) -> None:
    with Database(snapshot) as db:
        result = paired.evaluate(db, tmp_path)
    output = tmp_path / "paired"
    assert json.loads((output / "reference.json").read_bytes()) == result
    records = (output / "reference_hits.jsonl").read_bytes()
    assert result["hits_sha256"] == sha256(records).hexdigest()
    assert result["panel_sha256"] == sha256(paired.PANEL.read_bytes()).hexdigest()
    assert result["observations"] == result["question_observation_hits"] == 4
    assert result["distinct_reaction_smiles"] == 2
    case = result["cases"]["C14"]
    assert result["ok"] and case["parity"] and result["cases"]["C13"]["direct"]["local"] == 0
    assert case["direct"]["local"] == case["indexed"]["local"] == 4
    assert case["literature"] == case["indexed"]["literature"] == 3
    assert case["single_stage_literature"] == case["indexed"]["single_stage_literature"] == 1
    hits = [json.loads(line) for line in records.splitlines()]
    assert [r["observation_id"] for r in hits] == list("abcd")
    assert all(r["direct"] == r["strict"] == list(LEVELS) for r in hits[:2])
    assert all(r["direct"] == ["local"] for r in hits[2:])


def test_equal_detail_counts_with_wrong_ids_fail(
    snapshot: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    direct = paired._direct
    monkeypatch.setattr(paired, "_direct", lambda graph, q:
                        {"local"} if "joint" in direct(graph, q) else set(LEVELS))
    with Database(snapshot) as db, pytest.raises(ValueError, match="electrophile_detail mismatch"):
        paired.evaluate(db, tmp_path)
    assert not (tmp_path / "paired").exists()


def test_duplicate_ids_fail(snapshot: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    query = Selection.at_site
    monkeypatch.setattr(Selection, "at_site", lambda pool, text: list(query(pool, text)) * 2)
    with Database(snapshot) as db, pytest.raises(ValueError, match="duplicate indexed"):
        paired.evaluate(db, tmp_path)
