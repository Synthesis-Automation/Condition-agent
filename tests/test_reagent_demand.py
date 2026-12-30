"""Synthetic, fully local checks for the raw condition demand extractor."""

from contextlib import closing
import json
from pathlib import Path
import sqlite3
import zlib

import pyarrow as pa
import pytest

from reagent_poc import demand


def _wells() -> pa.Table:
    empty = dict.fromkeys(demand.FIELDS)
    return pa.Table.from_pylist(
        [
            {
                **empty,
                "ELN_ID": "book",
                "PLATENUMBER": 1,
                "Coordinate": "A1",
                "Catalyst": "XPhos Pd G3",
                "Ligand": "No Ligand",
                "Solvent": "H₂O",
                "Base": "Missing",
            },
            {
                **empty,
                "ELN_ID": "book",
                "PLATENUMBER": 1,
                "Coordinate": "A2",
                "Ligand": " BINAP ",
                "Solvent": "H₂O",
                "Additive": "Octanoic acid, TMEDA",
            },
        ]
    )


def _component(role: str | None, *claims: tuple[str, str]) -> dict:
    return {
        "source_role_hint": role,
        "identifiers": [{"identifier_type": t, "value": v} for t, v in claims],
    }


def _observation(ref: str, record: str, parent: str, *components: dict) -> dict:
    return {
        "schema_version": "source_observation.v1",
        "observation_id": ref,
        "source": {
            "corpus_id": "test",
            "source_record_id": record,
            "source_groups": {"patent_id": parent},
        },
        "conditions": {"components": components},
    }


def _write_snapshot(tmp_path: Path, scope: str, rows: list[dict]) -> None:
    folder = tmp_path / scope
    folder.mkdir()
    with closing(sqlite3.connect(folder / "precedents.sqlite")) as db:
        db.executescript(
            "CREATE TABLE metadata(key TEXT PRIMARY KEY, value TEXT);"
            "CREATE TABLE originals(n INTEGER PRIMARY KEY, payload BLOB);"
        )
        db.executemany(
            "INSERT INTO metadata VALUES(?, ?)",
            [
                ("schema", "precedent_poc.v1"),
                ("sample_sha256", f"hash-{scope}"),
                ("rows", str(len(rows))),
            ],
        )
        db.executemany(
            "INSERT INTO originals VALUES(?, ?)",
            [
                (n, zlib.compress(json.dumps(row).encode()))
                for n, row in enumerate(rows, 1)
            ],
        )
        db.commit()


def test_full_scan_conserves_typed_component_evidence_and_denominators(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(demand, "read_source", lambda _: _wells())
    paired = _component(
        "reagent",
        ("smiles", "O"),
        ("name", "Water"),
        ("smiles", "O"),
    )
    reordered = _component("reagent", ("name", "Water"), ("smiles", "O"))
    other = _component("solvent", ("name", "Water"), ("smiles", "O"))
    first = _observation("original", "r1", "pub1", paired, reordered, other)
    _write_snapshot(
        tmp_path,
        "full",
        [
            first,
            _observation("other", "r1", "pub1", reordered),
            _observation("another", "r2", "pub2", paired, _component("base")),
        ],
    )
    code = _component("ligand", ("mfcd", "MFCD00011398"), ("name", "KF"))
    _write_snapshot(
        tmp_path,
        "expanded-conditions",
        [
            first,
            _observation("new", "r3", "pub3", code),
        ],
    )
    potassium = _component(None, ("smiles", "[K+]"))
    _write_snapshot(
        tmp_path,
        "patent-routes",
        [
            _observation("p1", "p1", "patent", potassium, potassium),
            _observation("p2", "p2", "patent", potassium),
        ],
    )
    before = {p: p.read_bytes() for p in tmp_path.glob("*/*.sqlite")}
    complete = demand.build_demand(data=tmp_path)
    assert complete["limit_per_source"] is None
    for source in complete["sources"].values():
        assert source["returned_groups"] == source["groups"]
        assert source["returned_occurrences"] == source["occurrences"]
    result = demand.build_demand(data=tmp_path, limit=1)
    assert result == demand.build_demand(data=tmp_path, limit=1)
    assert all(p.read_bytes() == saved for p, saved in before.items())
    assert len(result["rows"]) == 4 + 3
    full, expanded, patent = result["rows"][-3:]
    assert full["identifiers"] == [
        {"identifier_type": "name", "value": "Water"},
        {"identifier_type": "smiles", "value": "O"},
    ]
    assert full["mentions"] == 4 and full["occurrences"] == 3
    assert full["records"] == full["parents"] == 2
    assert full["examples"] == ["original", "another"]
    stats = result["sources"]["full"]
    assert stats["sha256"] == "hash-full"
    assert stats["groups"] == 2 and stats["returned_groups"] == 1
    assert stats["occurrences"] == 4 and stats["returned_occurrences"] == 3
    assert stats["excluded"]["empty_component"] == 1
    assert result["sources"]["expanded-conditions"]["excluded"] == {
        "duplicate_observation": 1,
    }
    assert expanded["identifiers"] == code["identifiers"]
    assert patent["role"] == ""
    assert patent["mentions"] == 3 and patent["records"] == 2 and patent["parents"] == 1
    assert patent["examples"] == ["p1"]


def test_roche_preserves_raw_names_and_tracks_markers(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(demand, "read_source", lambda _: _wells())
    stats, rows = demand._roche(Path("unused"))
    assert stats["excluded"] == {"empty": 5, "missing": 1, "control": 1}
    assert stats["occurrences"] == 5
    assert stats["records"] == 2 and stats["parents"] == 1
    assert rows[0]["examples"] == ["book:1:A1"]
    assert {row["role"]: row["identifiers"][0]["value"] for row in rows} == {
        "Catalyst": "XPhos Pd G3",
        "Solvent": "H₂O",
        "Ligand": " BINAP ",
        "Additive": "Octanoic acid, TMEDA",
    }


def test_missing_snapshot_is_never_created(tmp_path: Path) -> None:
    missing = tmp_path / "absent.sqlite"
    with pytest.raises(sqlite3.OperationalError):
        demand._snapshot(missing, "full", 1, set(), None)
    assert not missing.exists()
    with pytest.raises(ValueError, match="positive"):
        demand.build_demand(limit=0)


def test_roche_pair_counts_keep_exact_source_labels(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    rows = _wells().to_pylist()
    rows[1]["Catalyst"] = "rac-BINAP Pd G3"
    rows.append(dict(rows[1], Coordinate="A3"))
    monkeypatch.setattr(demand, "read_source", lambda _: pa.Table.from_pylist(rows))
    _, groups = demand._roche(Path("unused"))
    (ligand,) = (r for r in groups if r["role"] == "Ligand")
    assert ligand["identifiers"][0]["value"] == " BINAP "
    assert ligand["co_reported_catalysts"] == {"rac-BINAP Pd G3": 2}
