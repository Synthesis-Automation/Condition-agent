"""Verify exact literature prefixes and graph evidence using synthetic snapshots."""

from contextlib import closing
from dataclasses import replace
import gzip
import json
from pathlib import Path
import shutil
import sqlite3
import zlib

import pytest

from precedent_poc.build import build
from precedent_poc.checks import literature as snapshots
from precedent_poc.checks.literature_audit import audit
from precedent_poc.sample import INPUT_SCHEMA, SOURCES, _digest, build_sample


@pytest.fixture(scope="module")
def literature(tmp_path_factory: pytest.TempPathFactory) -> Path:
    root = tmp_path_factory.mktemp("literature")
    group = SOURCES[0]
    source = root / group.path
    source.parent.mkdir(parents=True)
    with gzip.open(source, "wt", encoding="utf-8") as out:
        for i, stage in enumerate([1, 2, True, None]):
            row = {
                "schema_version": INPUT_SCHEMA, "observation_id": str(i),
                "source": {"corpus_id": group.source, "adapter_id": "test", "adapter_version": "1",
                           "release_id": "test.v1", "reference": "paper " if i < 2 else ""},
                "ingestion_status": "review",
                "reaction": {"reaction_smiles": "Nc1ccccc1.Clc1ccccc1>>c1ccc(Nc2ccccc2)cc1"
                             if i < 2 else "CC>>C1"},
                "conditions": {"declared_stage_count": stage, "components": [
                    {"identifiers": [{"identifier_type": "name", "value": "A"}],
                     "source_role_hint": "catalyst"}] if i < 2 else []},
            }
            out.write(json.dumps(row) + "\n")
    for name, count in (("small", 2), ("large", 4)):
        build_sample(root, root / name, (replace(group, count=count),))
        build(root / name, workers=1)
    return root


def test_counts_observations_and_overlapping_graphs(literature: Path) -> None:
    small, large = literature / "small", literature / "large"
    report = audit([small, large], literature)["snapshots"]["large"]
    assert report["verified_prefix_rows"] == 2
    assert report["all"]["rows"] == 4
    assert report["all"]["unknown_stage"] == 2
    assert report["distinct_smiles_by_status"] == {"resolved": 1, "unresolved": 1}
    assert report["unresolved"]["rows"] == 2
    assert report["unresolved_warnings"]
    cn = report["formed_C-N"]
    assert cn["rows"] == 2 and cn["distinct_references"] == 1
    assert cn["multistage"] == 1 and cn["joint_with_reagent_or_catalyst_hint"] == 1
    assert cn["distinct_joint_references"] == 1
    with pytest.raises(ValueError, match="increasing"):
        audit([large, small], literature)


def test_frozen_builder_reuses_only_compatible_cache(
    literature: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The graph cache can be larger than the physically isolated trial index."""
    monkeypatch.setattr(snapshots, "SOURCE_ROOT", literature)
    monkeypatch.setattr(snapshots, "DATA", tmp_path)
    monkeypatch.setattr(snapshots, "SIZES", {"lit10": 1})
    source = literature / SOURCES[0].path
    with pytest.raises(ValueError, match="frozen"):
        snapshots.make_index("lit10", 1)
    monkeypatch.setattr(snapshots, "SOURCE_SHA256", _digest(source))
    cache = tmp_path / "scale" / "graphs.sqlite"
    cache.parent.mkdir()
    shutil.copyfile(literature / "large" / cache.name, cache)
    index = snapshots.make_index("lit10", 1)
    assert audit([index.parent], literature)["snapshots"]["lit10"]["all"]["rows"] == 1
    with closing(sqlite3.connect(index.parent / cache.name)) as con:
        assert con.execute("SELECT COUNT(*) FROM graphs").fetchone()[0] == 2
    timestamp = index.stat().st_mtime_ns
    assert snapshots.make_index("lit10", 1) == index
    assert timestamp == index.stat().st_mtime_ns
    with closing(sqlite3.connect(cache)) as con:
        con.execute("UPDATE meta SET value='incompatible' WHERE key='chemistry'")
        con.commit()
    snapshots._seed_cache(cache, tmp_path / "incompatible.sqlite")
    assert not (tmp_path / "incompatible.sqlite").exists()


@pytest.mark.parametrize(("statement", "reason"), [
    ("DELETE FROM bonds WHERE kind='formed'", "Missing indexed bond"),
    ("INSERT INTO bonds VALUES('formed','C-S','fake')", "Spurious indexed bond"),
    ("UPDATE originals SET payload=? WHERE n=1", "Source bytes"),
    ("UPDATE observations SET reference='fake' WHERE n=1", "projection"),
    ("UPDATE graphs SET payload=? WHERE smiles=(SELECT smiles FROM observations WHERE n=1)",
     "Overlapping graph"),
])
def test_corrupt_index_rejected(
    literature: Path, tmp_path: Path, statement: str, reason: str,
) -> None:
    target = shutil.copytree(literature / "large", tmp_path / "changed")
    with closing(sqlite3.connect(target / "precedents.sqlite")) as db:
        if statement.startswith("UPDATE graphs"):
            packed, = db.execute(
                "SELECT payload FROM graphs JOIN observations USING(smiles) WHERE n=1"
            ).fetchone()
            graph = json.loads(zlib.decompress(packed))
            graph["warnings"].append("different")
            db.execute(statement, (zlib.compress(json.dumps(graph).encode()),))
        elif "?" in statement:
            db.execute(statement, (zlib.compress(b"different"),))
        else:
            db.execute(statement)
        db.commit()
    with pytest.raises(ValueError, match=reason):
        audit([literature / "small", target], literature)
