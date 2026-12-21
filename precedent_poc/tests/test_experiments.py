"""Verify that grouping cannot replace, combine or silently change an observation."""

from dataclasses import FrozenInstanceError, replace
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from precedent_poc import Database
from precedent_poc import experiments
from precedent_poc.experiments import Experiments
from precedent_poc.tests.test_web_search import _AMINE, _BAD_MAP, _snapshot
from precedent_poc.web.evidence import Evidence, Source, prepare


@pytest.fixture(scope="module")
def snapshot(tmp_path_factory: pytest.TempPathFactory) -> Path:
    return _snapshot(
        tmp_path_factory.mktemp("experiments"),
        [
            ("one", _AMINE, 1),
            ("two", _AMINE, 2),
            ("unresolved", _BAD_MAP, None),
        ],
    )


def test_source_rows_are_detached_and_conflicting_maps_stay_unresolved(
    snapshot: Path,
) -> None:
    book = Experiments()
    with Database(snapshot) as db:
        original = db.get("one")
        raw, graph = original.raw, original.graph
        first = book.local(db, "one")
        assert first == original.ref == book.local(db, original.ref)
        other = book.local(db, "two")
        bad = book.local(db, "unresolved")
        with pytest.raises(KeyError):
            book.local(db, "r1.1234567890")
    assert list(book) == [first, other, bad]
    item = book[first]
    assert item.raw == raw and item.graph == graph
    assert item.reaction == _AMINE and "formed " in item.center
    assert item.source == book[other].source and item.locator == "one"
    assert item.stage_count == 1 and book[other].stage_count == 2
    assert item.conditions == "EtOH" and item.evidence == "Stage 1"
    item.raw["conditions"].clear()
    assert (
        item.raw["conditions"]["components"][0]["identifiers"][1]["value"]
        == " 64-17-5 "
    )
    with pytest.raises(FrozenInstanceError):
        item.conditions = "MeOH"
    assert book[bad].center == "" and book[bad].stage_count is None
    assert book[bad].graph.status == "unresolved"
    assert "DUPLICATE_ATOM_MAP" in book[bad].uncertainty
    preview = book.preview(3)
    assert preview[0]["conditions"] == "EtOH"
    assert preview[0]["center"] == item.center
    assert preview[-1]["graph"] == "unresolved"
    assert "raw_fields" not in repr(item)


@pytest.mark.parametrize(
    "change",
    [
        {"reference": "Different paper"},
        {"ingredients": ("Different reagent",)},
        {"reaction_smiles": "CC>>CC"},
        {"observation_id": "Different ID"},
    ],
)
def test_local_fields_must_match_source_on_import_and_reload(
    snapshot: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, change: dict
) -> None:
    path = tmp_path / "book.json"
    with Database(snapshot) as db:
        book = Experiments()
        ref = book.local(db, "one")
        book.save(path)
        changed = replace(db.get(ref), **change)
        monkeypatch.setattr(db, "get", lambda _: changed)
        with pytest.raises(ValueError, match="original record disagree"):
            Experiments().local(db, ref)
        with pytest.raises(ValueError, match="original record disagree"):
            Experiments.load(path, db)


def test_exact_transcriptions_only_and_overlapping_groups(tmp_path: Path) -> None:
    book = Experiments()
    report = dict(
        source="DOI X",
        locator="Scheme 3, 5a",
        evidence="Aryl bromide",
        conditions="Pd / L, 50 °C",
        center="C–N",
        uncertainty="Yield unclear",
    )
    first = book.report(**report)
    assert book.report(**report) == first == Experiments().report(**report)
    other = book.report(**{**report, "locator": "Scheme 3, 5b"})
    conflict = book.report(**{**report, "conditions": "Pd / L, 80 °C"})
    assert len(book) == 3 and book[first].raw == {**report, "reaction": ""}
    assert book[first].graph is None and book[first].observation_id is None
    assert book[conflict].conditions != book[first].conditions
    book.assign("Pd / L", first, other)
    book.assign("Pd / L", other, conflict)
    book.assign("review", first, conflict)
    book.groups.clear()
    with pytest.raises(KeyError):
        book.assign("review", other, "bogus")
    assert book.groups == {
        "Pd / L": (first, other, conflict),
        "review": (first, conflict),
    }
    assert book[first].raw == {**report, "reaction": ""}
    path = tmp_path / "public.json"
    book.save(path)
    reopened = Experiments.load(path)
    assert reopened == book and reopened.groups == book.groups
    data = json.loads(path.read_bytes())
    duplicate = {**data, "entries": data["entries"] * 2}
    path.write_text(json.dumps(duplicate), encoding="utf-8")
    with pytest.raises(ValueError, match="Duplicate reference"):
        Experiments.load(path)
    data["entries"][0]["report"]["conditions"] = "Pd / L, 80 °C"
    path.write_text(json.dumps(data), encoding="utf-8")
    with pytest.raises(ValueError, match="disagree"):
        Experiments.load(path)


def test_ref_collision_cannot_overwrite_a_report(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(
        experiments, "sha256", lambda _: SimpleNamespace(hexdigest=lambda: "0" * 64)
    )
    book = Experiments()
    ref = book.report(source="paper", locator="1", evidence="Aryl bromide")
    with pytest.raises(ValueError, match="Different evidence"):
        book.report(source="paper", locator="2", evidence="Aryl iodide")
    assert len(book) == 1 and book[ref].evidence == "Aryl bromide"


def test_missing_details_and_compact_display() -> None:
    book = Experiments()
    text = "α" * 250
    for i in range(25):
        book.report(source="paper", locator="", evidence=text + str(i))
    preview = book.preview()
    assert len(book) == 25 and len(preview) == 5 and not book.preview(0)
    assert preview[0]["conditions"] is None and preview[0]["locator"] == ""
    assert text not in str(preview)
    assert book[preview[0]["ref"]].evidence == text + "0"
    with pytest.raises(ValueError):
        book.preview(21)
    with pytest.raises(ValueError):
        book.report(source="paper", locator="1", evidence=" ")
    with pytest.raises(ValueError):
        book.report(source="", locator="1", evidence="example")
    with pytest.raises(TypeError):
        book.report(source="paper", locator="1", evidence=["example"])
    with pytest.raises(ValueError):
        book.assign("empty")


def test_mixed_book_checks_sample_id_and_content(
    snapshot: Path, tmp_path: Path
) -> None:
    book = Experiments()
    path = tmp_path / "mixed.json"
    with Database(snapshot) as db:
        local = book.local(db, "one")
        external = book.report(
            source="Paper", locator="entry 2", evidence="Related substrate"
        )
        book.assign("compare", local, external)
        book.save(path)
        reopened = Experiments.load(path, db)
        assert reopened == book and reopened.groups == book.groups
        data = json.loads(path.read_bytes())
        assert "raw_fields" not in path.read_text("utf-8")
        assert data["entries"][0]["sample_sha256"] == db.metadata["sample_sha256"]
        for field in ("observation_id", "sha256"):
            altered = json.loads(path.read_bytes())
            altered["entries"][0][field] = "changed"
            path.write_text(json.dumps(altered), encoding="utf-8")
            with pytest.raises(ValueError, match="disagree"):
                Experiments.load(path, db)
            book.save(path)
    with pytest.raises(ValueError, match="sample"):
        Experiments.load(path)
    with Database(_snapshot(tmp_path, [("one", _AMINE, 1)])) as other:
        with pytest.raises(ValueError, match="sample"):
            Experiments.load(path, other)
        with pytest.raises(ValueError, match="sample"):
            book.local(other, "one")


def test_web_projection_keeps_agent_notes_separate(
    snapshot: Path, tmp_path: Path
) -> None:
    with Database(snapshot) as db:
        first, second = db.get("one").ref, db.get("two").ref
        prepare(tmp_path, [Source(ref=first, id="one")])
        evidence = Evidence(db, tmp_path)
        evidence.keep(second, "My proposed recipe", complements=first)
        book = evidence.experiments()
        assert list(book) == [first, second]
        assert book[second].evidence == "Stage 1"
        assert evidence[second] == [dict(why="My proposed recipe", complements=first)]
        book.assign("review", second)
        assert not evidence.experiments().groups
