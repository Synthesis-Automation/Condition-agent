"""Support lookup using an isolated full-scale sidecar and real catalog codec."""

from contextlib import closing
import json
from pathlib import Path
import sqlite3
from typing import Any

import pytest

from condition_recommender.processed_catalog import build_processed_catalog
from retro_poc.support import SupportLink, TemplateSupport


def _observation(oid: str, reaction_id: str, ref: str = "") -> dict[str, Any]:
    return {
        "observation_id": oid,
        "reaction_id": reaction_id,
        "reaction_smiles": "CCBr.O>>CCO",
        "source_dataset": "test",
        "reference_id": ref,
        "reference_identity": {"reference_id": ref, "raw_reference": "Study 1"},
    }


def _release(
    root: Path, observations: list[dict[str, Any]], links: list[tuple[str, str, str]],
) -> Path:
    source = root / "observations.jsonl"
    source.write_text("".join(json.dumps(row) + "\n" for row in observations))
    catalog = root / "indexes" / "catalogs.sqlite"
    build_processed_catalog(source, catalog, include_local_cores=False)
    operators = root / "operators" / "retrosynthesis"
    operators.mkdir(parents=True)
    library = operators / "operator_library_v3.json.gz"
    library.touch()
    artifacts = {"retro_library": library, "evidence_catalog": catalog}
    manifest = {
        "schema_version": "processed_reaction_release.v1",
        "build_complete": True,
        "artifacts": {
            key: {"relative_path": file.relative_to(root).as_posix(),
                  "size_bytes": file.stat().st_size}
            for key, file in artifacts.items()
        },
    }
    (root / "manifest.json").write_text(json.dumps(manifest))
    sidecar = operators / "support.sqlite3"
    with closing(sqlite3.connect(sidecar)) as db:
        db.execute(
            "CREATE TABLE template_support(template_id, observation_key, reference_key, "
            "PRIMARY KEY(template_id, observation_key))"
        )
        db.executemany("INSERT INTO template_support VALUES (?,?,?)", links)
        db.commit()
    return sidecar


def test_full_support_preserves_measurement_and_unknown_reference(tmp_path: Path) -> None:
    zero = {"outcome_type": "uv_area_yield_pct", "value": 0.0, "unit": "percent"}
    assay = _observation("obs2", "rx2")
    assay["source"] = {
        "source_transfer_blocked": True,
        "raw_fields": {"source_observation": {"outcomes": [zero]}},
    }
    _release(
        tmp_path, [assay, _observation("obs1", "rx1", "paper")],
        [("T", "rx2", "rx2"), ("U", "rx2", "rx2"), ("T", "rx1", "paper")],
    )
    support = TemplateSupport(tmp_path)
    assert support.links("T") == (
        SupportLink("T", "rx1", "paper"), SupportLink("T", "rx2", "rx2"),
    )
    assert not support.links("unseen")
    paper, well = support.records("T")
    assert list(support.records("T", reaction_ids={"rx1", "absent"})) == [paper]
    assert list(support.observations()) == [paper, well]
    assert paper.status == well.status == "resolved"
    assert paper.observation_id == "obs1" and paper.reference_id == "paper"
    assert paper.citation == "Study 1" and paper.outcomes == ()
    assert well.observation_id == "obs2" and well.reference_id is None
    assert well.citation is None and well.source_dataset == "test"
    assert well.reaction_smiles == assay["reaction_smiles"]
    assert well.outcomes == (zero,) and well.source_transfer_blocked


def test_unresolved_links_keep_candidates_without_claiming_an_experiment(tmp_path: Path) -> None:
    _release(
        tmp_path,
        [_observation("b", "dup"), _observation("a", "dup"), _observation("c", "wrong")],
        [("T", "dup", "dup"), ("T", "missing", "missing"), ("T", "wrong", "paper")],
    )
    records = list(TemplateSupport(tmp_path).records("T"))
    assert [(r.status, r.observation_ids) for r in records] == [
        ("ambiguous", ("a", "b")), ("missing", ()), ("reference_mismatch", ("c",)),
    ]
    assert all(r.observation_id is None and r.reaction_smiles is None for r in records)


def test_missing_sidecar_is_never_created(tmp_path: Path) -> None:
    sidecar = _release(tmp_path, [_observation("obs", "rx1")], [])
    sidecar.unlink()
    with pytest.raises(FileNotFoundError, match="support.sqlite3"):
        TemplateSupport(tmp_path)
    assert not sidecar.exists()


def test_training_override_does_not_fall_back_to_full_support(tmp_path: Path) -> None:
    sidecar = _release(
        tmp_path, [_observation("a", "train"), _observation("b", "holdout")],
        [("T", "train", "train"), ("T", "holdout", "holdout"), ("U", "holdout", "holdout")],
    )
    training = tmp_path / "training.sqlite3"
    training.write_bytes(sidecar.read_bytes())
    with closing(sqlite3.connect(training)) as db:
        db.execute("DELETE FROM template_support WHERE observation_key='holdout'")
        db.commit()
    support = TemplateSupport(tmp_path, support_db=training)
    assert [row.observation_id for row in support.records("T")] == ["a"]
    assert not support.links("U")
    assert len(TemplateSupport(tmp_path).links("T")) == 2
    with pytest.raises(FileNotFoundError, match="missing.sqlite3"):
        TemplateSupport(tmp_path, support_db=tmp_path / "missing.sqlite3")


def test_large_template_retains_every_link_in_order(tmp_path: Path) -> None:
    keys = [f"rx{i:03}" for i in range(259)]
    _release(
        tmp_path,
        [_observation(f"obs-{key}", key) for key in keys],
        [("T", key, key) for key in reversed(keys)],
    )
    rows = list(TemplateSupport(tmp_path).records("T"))
    assert [row.reaction_id for row in rows] == keys
    assert all(row.status == "resolved" for row in rows)
