"""Synthetic, fully local checks for the raw condition demand extractor."""

from contextlib import closing
import json
from pathlib import Path
import sqlite3
import zlib

import pyarrow as pa
import pytest

from reagent_poc import demand
from reagent_poc.breadth import build_breadth
from reagent_poc.enrich import CatalogStore, export_breadth
from reagent_poc.pipeline import compile_catalog
from reagent_poc.record_coverage import replay_records
from reagent_poc.workbench import ReviewBoard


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


def _replay_board(
    root: Path, monkeypatch: pytest.MonkeyPatch, *, limit: int | None = None,
) -> ReviewBoard:
    # A solvent-only well and a shared reference must never fill a denominator.
    empty = dict.fromkeys(demand.FIELDS)
    well = {**empty, "ELN_ID": "book", "PLATENUMBER": 1, "Coordinate": "A1", "Solvent": "H₂O"}
    wells = pa.Table.from_pylist([well, dict(well, Coordinate="A2", Base="K2CO3")])
    monkeypatch.setattr(demand, "read_source", lambda _: wells)
    water = _component("reagent", ("name", "Water"), ("smiles", "O"))
    other = _component("solvent", ("name", "Water"))
    a = _component("reagent", ("name", "unknown material A"))
    b = _component("reagent", ("name", "unknown material B"))
    rare = _component("reagent", ("name", "rare material C"))
    first = _observation("original", "r1", "doc1", water, water, other)
    _write_snapshot(root, "full", [
        first,
        _observation("empty", "r2", "doc2", other, _component("reagent")),
        _observation("single", "r3", "doc1", water, a, a),
        _observation("mixed", "r4", "doc1", a, b),
        _observation("rare", "r5", "doc1", a, rare),
        _observation("pair", "r6", "doc1", a, b),
        _observation("more", "r7", "doc3", water),
        _observation("repeat", "r7", "doc3", water),
    ])
    _write_snapshot(root, "expanded-conditions", [
        first, _observation("new", "r8", "doc4", water),
    ])
    _write_snapshot(root, "patent-routes", [
        _observation("p1", "p1", "patent", _component(None, ("name", "Salt"))),
    ])
    raw = demand.build_demand(data=root, limit=limit)
    return CatalogStore(root).publish(compile_catalog(raw, portfolio=root / "absent"))


def test_replay_counts_disjoint_opportunities_and_preserves_task_fingerprints(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    board = _replay_board(tmp_path, monkeypatch)
    baseline = build_breadth(board)
    assert "record_coverage" not in baseline
    path = tmp_path / "report.json"
    result = export_breadth(board, output=path, record_data=tmp_path)
    report = json.loads(path.read_text(encoding="utf-8"))
    data = report.pop("record_coverage")
    assert report == baseline
    assert data["scopes"] == [demand.ROCHE_SCOPE, "full", "expanded-conditions"]
    assert result["record_totals"] == data["totals"] == {
        "observations": 11, "eligible": 9, "parents": 4,
        "resolved": 5, "graph": 5, "complete": 5,
        "single_task": 1, "multiple_tasks": 2, "outside_core": 1,
        "without_flagged_groups": 5, "without_flagged_identities": 5,
    }
    assert len(data["priorities"]) == 2
    assert [(p["records_affected"], p["additional_if_resolved"])
            for p in data["priorities"]] == [(4, 1), (2, 0)]
    full = next(c for c in data["corpora"] if c["scope"] == "full")
    assert full["eligible"] == 7 and full["complete"] == 3
    assert full["equal_parent_complete"] == pytest.approx((1/5 + 2/2) / 2)
    again = export_breadth(board, output=path, previous=path, record_data=tmp_path)
    assert again["changes"] == {"new": 0, "unchanged": 2, "changed": 0, "left_queue": 0}


def test_replay_withholds_flagged_claims_and_all_uses_of_flagged_identity(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    board = _replay_board(tmp_path, monkeypatch)
    ref = tmp_path / "refs.jsonl"
    ref.write_text(json.dumps({
        "schema_version": "reagent_reference.v1", "record_id": "erroneous",
        "source": "fixture", "url": "https://example.org/1", "as_of": "2025-01-02",
        "query_cas": "7732-18-5", "smiles": "CCO", "name": "Ethanol", "formula": "C2H6O",
    }), encoding="utf-8")
    report = build_breadth(board, references=ref, record_data=tmp_path)
    assert report["reference_audit"]["complete_groups_to_check"] == 2
    totals = report["record_coverage"]["totals"]
    assert totals["complete"] == 5
    assert totals["without_flagged_groups"] == totals["without_flagged_identities"] == 1


def test_replay_rejects_preview_and_changed_sources_without_overwriting_report(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    preview = _replay_board(tmp_path, monkeypatch, limit=1)
    with pytest.raises(ValueError, match="complete demand"):
        build_breadth(preview, record_data=tmp_path)
    store = CatalogStore(tmp_path)
    board = store.publish(compile_catalog(
        demand.build_demand(data=tmp_path), portfolio=tmp_path / "absent",
    ))
    path = tmp_path / "report.json"
    export_breadth(board, output=path)
    original = path.read_bytes()
    with closing(sqlite3.connect(tmp_path / "full/precedents.sqlite")) as db, db:
        db.execute("UPDATE metadata SET value='updated' WHERE key='sample_sha256'")
    with pytest.raises(ValueError, match="metadata"):
        export_breadth(board, previous=path, output=path, record_data=tmp_path)
    assert path.read_bytes() == original


def test_replay_one_task_with_two_claims_on_the_same_record_counts_once(
    tmp_path: Path,
) -> None:
    scope = "full"
    _write_snapshot(tmp_path, scope, [_observation(
        "one", "one", "parent",
        _component("catalyst", ("cas", "7440-06-4")),
        _component("reagent", ("name", "Platinum")),
    )])
    file = tmp_path / scope / "precedents.sqlite"
    metadata, rows = demand._snapshot(file, scope, None, set(), None)
    board = CatalogStore(tmp_path).publish(compile_catalog({
        "schema_version": "reagent_demand.v1", "sources": {scope: metadata}, "rows": rows,
    }, portfolio=tmp_path / "absent"))
    report = build_breadth(board, record_data=tmp_path)
    assert report["all"]["uses"] == 2
    assert report["record_coverage"]["totals"]["single_task"] == 1
    assert report["record_coverage"]["priorities"] == [{
        "task_id": "cas:7440-06-4", "additional_if_resolved": 1, "records_affected": 1,
    }]
    # A different raw identifier can have exactly the same aggregate counts.
    changed = _observation(
        "one", "one", "parent",
        _component("catalyst", ("cas", "7440-06-4")),
        _component("reagent", ("name", "Platinum oxide")),
    )
    with closing(sqlite3.connect(file)) as db, db:
        db.execute("UPDATE originals SET payload=?", (zlib.compress(json.dumps(changed).encode()),))
    with pytest.raises(ValueError, match="Material groups differ"):
        build_breadth(board, record_data=tmp_path)


def test_record_role_replay_partitions_complete_records_and_keeps_reference_flags(
    tmp_path: Path,
) -> None:
    scope = "full"
    ethanol = _component("reagent", ("cas", "64-17-5"))
    base = _component("base", ("cas", "121-44-8"))
    ambiguous = _component("reagent", ("cas", "121-44-8"))
    conflict = _component("catalyst", ("cas", "564483-18-7"))
    missing = _component("reagent", ("name", "unknown reagent A"))
    _write_snapshot(tmp_path, scope, [
        _observation("a", "a", "paper", ethanol, ethanol),
        _observation("b", "b", "paper", base),
        _observation("c", "c", "patent", ambiguous, ambiguous),
        _observation("d", "d", "patent", conflict, ethanol),
        _observation("e", "e", "patent", conflict, ambiguous, base),
        _observation("f", "f", "patent", conflict, ambiguous, missing),
    ])
    file = tmp_path / scope / "precedents.sqlite"
    meta, rows = demand._snapshot(file, scope, None, set(), None)
    board = CatalogStore(tmp_path).publish(compile_catalog({
        "schema_version": "reagent_demand.v1", "sources": {scope: meta}, "rows": rows,
    }, portfolio=tmp_path / "absent"))
    baseline = build_breadth(board, record_data=tmp_path)
    assert "role_counts" not in baseline["record_coverage"]
    refs = tmp_path / "different.jsonl"
    refs.write_text(json.dumps({
        "schema_version": "reagent_reference.v1", "source": "fixture",
        "record_id": "conflict", "url": "https://example.org/1", "as_of": "2025-08-03",
        "query_cas": "64-17-5", "name": "Methanol", "smiles": "CO", "formula": "CH4O",
    }) + "\n", encoding="utf-8")
    out = tmp_path / "roles.json"
    summary = export_breadth(board, output=out, roles=True, references=refs, record_data=tmp_path)
    report = json.loads(out.read_text(encoding="utf-8"))
    replay = report["record_coverage"]
    assert replay["totals"]["eligible"] == 6 and replay["totals"]["complete"] == 5
    expected = {
        "assigned": 2, "sole_supported": 1, "assigned_without_flagged_identities": 1,
        "ambiguous_only": 1, "conflicting_only": 1, "ambiguous_and_conflicting": 1,
    }
    assert replay["role_counts"] == replay["corpora"][0]["role_counts"] == expected
    assert summary["record_roles"] == expected
    assert summary["role_coverage"] == report["role_coverage"]["all"]
    assert summary["role_coverage"]["uses"]["assigned"] == 4
    assert summary["role_coverage"]["uses"]["ambiguous"] == 3
    assert summary["role_coverage"]["uses"]["conflicting"] == 3
    assert baseline["record_coverage"]["priorities"] == replay["priorities"]
    plain = build_breadth(board, roles=True, previous=report, record_data=tmp_path)
    assert plain["record_coverage"]["role_counts"]["assigned_without_flagged_identities"] == 2
    assert plain["role_coverage"] == report["role_coverage"]


@pytest.mark.parametrize("statuses", [{}, {"a": "unsupported"}, {"a": "conflicting", "b": "ambiguous"}])
def test_record_replay_rejects_misaligned_roles(tmp_path: Path, statuses: dict[str, str]) -> None:
    groups = [{"group_id": "a", "gap": ""}, {"group_id": "b", "gap": "identity"}]
    with pytest.raises(ValueError, match="Role decisions"):
        replay_records({"sources": {}}, groups, [], [], tmp_path, role_status=statuses)
