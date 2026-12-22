"""Verify whole-observation sampling without touching local datasets."""

from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

import pytest

from precedent_poc.sample import INPUT_SCHEMA, SEED, SOURCES, Stratum, build_sample


def _row(source: str, oid: str) -> bytes:
    record = {
        "schema_version": INPUT_SCHEMA,
        "source": {"corpus_id": source, "adapter_id": "test", "adapter_version": "1",
                   "release_id": "test.v1"},
        "observation_id": oid,
        "ingestion_status": "review",
        "conditions": {"stages": [], "components": [{"raw_identifier": "unresolved"}]},
        "raw_fields": {"foreign_text": "α", "outcome": None},
    }
    return (json.dumps(record, ensure_ascii=False) + "\n").encode()


def _source(root: Path, group: Stratum, ids: list[str]) -> None:
    rows = b"".join(_row(group.source, oid) for oid in ids)
    (root / group.path).write_bytes(gzip.compress(rows, mtime=0))


def test_quotas_and_byte_exact_reproducibility(tmp_path: Path) -> None:
    assert [s.count for s in SOURCES] == [35_000, 10_000, 5_000]
    sources = (Stratum("a", "a.gz", 3), Stratum("b", "b.gz", 2))
    expected: list[tuple[str, bytes]] = []
    for group in sources:
        ids = [f"{group.source}-{n}" for n in range(10)]
        _source(tmp_path, group, ids)
        ranks = [(hashlib.sha256(f"{SEED}\0{oid}".encode()).hexdigest(),
                  _row(group.source, oid)) for oid in ids]
        expected.extend(sorted(ranks)[:group.count])

    dest = tmp_path / "out"
    first = build_sample(tmp_path, dest, sources)
    assert build_sample(tmp_path, dest, sources) == first
    assert first == json.loads((dest / "sample_manifest.json").read_text(encoding="utf-8"))
    assert first["row_count"] == 5
    assert [s["source_count"] for s in first["sources"]] == [10, 10]
    assert [s["selected_count"] for s in first["sources"]] == [3, 2]
    for source in first["sources"]:
        assert source["sha256"] == hashlib.sha256((tmp_path / source["path"]).read_bytes()).hexdigest()

    archive = (dest / first["sample"]).read_bytes()
    content = gzip.decompress(archive)
    assert content == b"".join(row for _, row in sorted(expected))
    assert hashlib.sha256(archive).hexdigest() == first["sha256"]
    assert hashlib.sha256(content).hexdigest() == first["content_sha256"]

    for group in sources:
        _source(tmp_path, group, [f"{group.source}-{n}" for n in reversed(range(10))])
    reversed_sources = build_sample(tmp_path, tmp_path / "new", sources[::-1])
    assert first["sha256"] == reversed_sources["sha256"]
    with pytest.raises(FileExistsError, match="Different snapshot"):
        build_sample(tmp_path, dest, sources)
    assert first == json.loads((dest / "sample_manifest.json").read_text(encoding="utf-8"))


@pytest.mark.parametrize(("ids", "error"), [
    (["x", "x"], "Duplicate observation"),
    (["x", ""], "invalid schema"),
    (["x"], "expected at least"),
])
def test_sample_rejects_untraceable_or_short_inputs(
    tmp_path: Path, ids: list[str], error: str,
) -> None:
    group = Stratum("a", "a.gz", 2)
    _source(tmp_path, group, ids)
    with pytest.raises(ValueError, match=error):
        build_sample(tmp_path, tmp_path / "out", (group,))
    assert not (tmp_path / "out").exists()


def test_sample_preserves_only_the_screened_observations(tmp_path: Path) -> None:
    group = Stratum("a", "a.gz", 2, frozenset({"eligible-1", "eligible-2"}))
    _source(tmp_path, group, ["eligible-1", "quarantined", "eligible-2", "lookup-only"])

    dest = tmp_path / "screened"
    manifest = build_sample(tmp_path, dest, (group,))
    source, = manifest["sources"]
    assert source["source_count"] == 4
    assert source["eligible_count"] == 2
    assert source["eligibility_sha256"] == group.eligibility_sha256
    with gzip.open(dest / "sample.jsonl.gz", "rb") as stream:
        stored = {json.loads(line)["observation_id"]: line for line in stream}
    assert stored == {oid: _row(group.source, oid) for oid in group.eligible_ids}

    _source(tmp_path, group, ["eligible-1", "quarantined", "lookup-only", "other"])
    with pytest.raises(ValueError, match="missing 1 eligible observations"):
        build_sample(tmp_path, tmp_path / "incomplete", (group,))
