"""Synthetic controls for the optional production comparison."""

from contextlib import closing
import gzip
import hashlib
import json
from pathlib import Path
import sqlite3
from types import SimpleNamespace

import pytest

from precedent_poc.checks.baseline import _sample_ids, _trusted, _visits


def test_sample_verifies_source_identity_and_duplicate_ids(tmp_path: Path) -> None:
    sample = tmp_path / "sample.jsonl.gz"
    row = {"observation_id": "id", "source": {"corpus_id": "sample"}}
    line = (json.dumps(row) + "\n").encode()
    sample.write_bytes(gzip.compress(line))
    sources = [{"source": "sample", "selected_count": 1, "sha256": "source-hash"}]
    manifest = {"sha256": hashlib.sha256(sample.read_bytes()).hexdigest(),
                "row_count": 1, "sources": sources}
    assert _sample_ids(tmp_path, manifest, sources) == {"id": "sample"}
    with pytest.raises(ValueError, match="absent"):
        _sample_ids(tmp_path, manifest, [{"sha256": "different"}])
    sample.write_bytes(gzip.compress(line + line))
    with pytest.raises(ValueError, match="checksum"):
        _sample_ids(tmp_path, manifest, sources)
    manifest["sha256"] = hashlib.sha256(sample.read_bytes()).hexdigest()
    with pytest.raises(ValueError, match="repeated"):
        _sample_ids(tmp_path, manifest, sources)


def test_shared_reaction_id_does_not_transfer_index_membership() -> None:
    with closing(sqlite3.connect(":memory:")) as db:
        db.executescript("""
            CREATE TABLE lookups(lookup_kind TEXT, lookup_key TEXT, positions BLOB);
            CREATE TABLE precedents(position INTEGER, payload BLOB);
        """)
        db.execute("INSERT INTO lookups VALUES ('reaction_ids','r',?)",
                   (b"[0,1]",))
        for i, oid in enumerate(("other", "included")):
            row = {"observation_id": oid, "reaction_id": "r"}
            db.execute("INSERT INTO precedents VALUES (?,?)",
                       (i, json.dumps(row).encode()))
        reactions = {"included": "r", "excluded": "r", "absent": "another"}
        assert _trusted(db, reactions, json.loads) == {1: "included"}
        with pytest.raises(ValueError, match="disagree"):
            _trusted(db, {"included": "conflict", "excluded": "r"}, json.loads)


def test_filter_before_cap_and_keep_first_hit_order() -> None:
    postings = {"narrow": (1, 2, 4), "broad": (0, 2, 3, 4, 5)}
    shared = SimpleNamespace(
        row_count=6,
        lookup=lambda kind, key, limit: (postings[key][:limit], len(postings[key]) > limit),
    )
    keys = [("local", "narrow"), ("product", "broad")]
    visits = list(_visits(shared, keys, {0: "a", 3: "b", 4: "c", 5: "d"}))
    assert visits[:2] == [(1, "c", "local", 4), (2, "a", "product", 0)]
    assert visits[2:] == [(3, "b", "product", 3), (4, "d", "product", 5)]
