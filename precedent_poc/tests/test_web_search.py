"""Exercise the browser's search and source views on small local pilot fixtures."""

from collections.abc import Iterator
import gzip
from hashlib import sha256
import json
from pathlib import Path

from pydantic import ValidationError
import pytest

from precedent_poc import Database, Observation
from precedent_poc.build import build
from precedent_poc.web.draw import draw
from precedent_poc.web.search import (
    Search,
    choose_path,
    citations,
    clear_cache,
    examples,
    matching_refs,
    record,
    search,
)

_AMINE = "C1CCNCC1.Ic1ccccc1>>c1ccc(N2CCCCC2)cc1"
_LACTAM = "O=C1CCCCN1.Ic1ccccc1>>O=C1CCCCN1c1ccccc1"
_BAD_MAP = "[CH2:1]1CCNCC1.[I:1]c1ccccc1>>c1ccc(N2CCCCC2)cc1"


def _snapshot(folder: Path, rows: list[tuple[str, str, int | None]]) -> Path:
    sample = folder / "sample.jsonl.gz"
    with gzip.open(sample, "wt", encoding="utf-8") as stream:
        for key, reaction, count in rows:
            row = {
                "schema_version": "source_observation.v1",
                "observation_id": key,
                "source": {
                    "corpus_id": "lab",
                    "reference": "O'Brien",
                    "source_record_id": key,
                },
                "reaction": {
                    "reaction_smiles": reaction,
                    "source_labels": {
                        "title": "Pilot study",
                        "citation": "Journal (2024)",
                    },
                },
                "ingestion_status": "review",
                "conditions": {
                    "components": [
                        {
                            "component_key": "s1",
                            "source_role_hint": "solvent",
                            "identifiers": [
                                {"identifier_type": "name", "value": "EtOH"},
                                {"identifier_type": "cas", "value": " 64-17-5 "},
                            ],
                        }
                    ],
                    "declared_stage_count": count,
                    "procedure_text": "Stage 1",
                    "warnings": ["a", "b"],
                },
                "outcomes": [{"value": 0.0, "unit": "percent"}],
                "warnings": ["a"],
                "raw_fields": {"notes": "β", "irrelevant": "unused"},
            }
            stream.write(json.dumps(row) + "\n")
    manifest = {
        "schema_version": "precedent_sample.v1",
        "row_count": len(rows),
        "sha256": sha256(sample.read_bytes()).hexdigest(),
    }
    (folder / "sample_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    return build(folder, workers=1)


@pytest.fixture(scope="module")
def db(tmp_path_factory: pytest.TempPathFactory) -> Iterator[Database]:
    path = _snapshot(
        tmp_path_factory.mktemp("web-search"),
        [
            ("pooled", _AMINE, 3),
            ("lactam", _LACTAM, 1),
            ("first", _AMINE, 1),
            ("unknown", _AMINE, None),
            ("duplicate", _BAD_MAP, 1),
        ],
    )
    with Database(path) as database:
        yield database
        clear_cache()


def test_snapshot_preference(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr("precedent_poc.web.search.DATA", tmp_path)
    assert choose_path() == tmp_path / "precedents.sqlite"
    (tmp_path / "precedents.sqlite").touch()
    scale = tmp_path / "scale" / "precedents.sqlite"
    scale.parent.mkdir()
    scale.touch()
    assert choose_path() == scale
    full = tmp_path / "full" / "precedents.sqlite"
    full.parent.mkdir()
    assert choose_path() == scale
    full.touch()
    assert choose_path() == full


def test_inferred_input_still_highlights_both_observed_bonds(tmp_path: Path) -> None:
    smiles = "Brc1ccc(Br)cc1.CC(N)=O>>CC(=O)Nc1ccc(NC(C)=O)cc1"
    with Database(_snapshot(tmp_path, [("double", smiles, 1)])) as db:
        bonds = record(db, "double", "[c:1]Br.[N:2]>>[c:1][N:2]")["bonds"]
    assert len(bonds) == 2
    assert sorted(b["inferred_inputs"] for b in bonds) == [[], [2]]
    # One supplied amide N, both aryl carbons and four retained product endpoints.
    assert draw(smiles, bonds).count("<ellipse") == 7


def test_source_drawing_counts_a_symmetric_bond_once(tmp_path: Path) -> None:
    smiles = "Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1"
    with Database(_snapshot(tmp_path, [("symmetric", smiles, 1)])) as db:
        query = "[c:1].[c:2]>>[c:1]-[c:2]"
        assert len(list(db.reactions().site_matches(query))) == 2
        bonds = record(db, "symmetric", query)["bonds"]
    assert len(bonds) == 1
    assert draw(smiles, bonds).count("<ellipse") == 4


def test_inline_summary_limit_does_not_discard_earlier_sources(tmp_path: Path) -> None:
    rows = [(f"one-{n}", _AMINE, 1) for n in range(24)]
    with Database(_snapshot(tmp_path, rows)) as db:
        refs = [row.ref for row in db.reactions()]
        result = citations(db, " ".join([*refs, refs[0], "r999.0000000000"]))
        assert list(result["sources"]) == refs
        assert result["unresolved"] == 1
        assert "reference" in result["sources"][refs[19]]
        assert result["sources"][refs[-1]] == {"ref": refs[-1], "id": rows[-1][0]}


def test_whole_reaction_links_require_both_component_multisets(db: Database) -> None:
    reactants, product = _AMINE.split(">>")
    expected = [db.get(key).ref for key in ("pooled", "first", "unknown")]
    assert matching_refs(db, _AMINE) == expected
    reversed_input = ".".join(reversed(reactants.split(".")))
    assert matching_refs(db, f"{reversed_input}>O>{product}") == expected
    assert matching_refs(db, f"{reactants}.O>>{product}") == []
    assert matching_refs(db, f"{reactants}>>{product}.O") == []
    assert matching_refs(db, _AMINE.replace("Ic1", "Brc1")) == []
    assert matching_refs(db, product) == []
    assert matching_refs(db, ">>") == []


def test_target_links_omit_conflicting_source_graphs_and_preserve_stereo(
    tmp_path: Path,
) -> None:
    substrate = "C[C@H](F)CCBr.N>>C[C@H](F)CCN"
    with Database(
        _snapshot(tmp_path, [("a", substrate, 1), ("bad", _BAD_MAP, 1)])
    ) as db:
        assert matching_refs(db, substrate) == [db.get("a").ref]
        assert matching_refs(db, substrate.replace("@", "@@")) == []
        assert matching_refs(db, _AMINE) == []


def test_hypotheses_and_matched_site_controls(db: Database) -> None:
    targets = examples()
    assert len({item["id"] for item in targets}) == len(targets) == 12
    c35, c36 = targets[:2]
    assert (c35["id"], c36["id"]) == ("C35", "C36")
    assert c35["broad"] == c36["broad"] and c35["site"] != c36["site"]
    assert {(t["family"], t["formed_bond"]) for t in targets} == {
        ("C–N coupling", "C-N"),
        ("Amide formation", "C-N"),
        ("Suzuki coupling", "C-C"),
    }
    assert search(db, Search(site=c35["broad"]))["total"] == 4
    assert search(db, Search(site=c36["site"]))["rows"][0]["id"] == "lactam"
    assert search(db, Search(site=c35["site"]))["total"] == 3
    hits = search(db, Search(site=c35["site"], single_stage=True))
    assert [r["id"] for r in hits["rows"]] == ["first"]
    c35["site"] = ""
    assert examples()[0]["site"]


def test_all_filters_intersect_before_paging(db: Database) -> None:
    query = {
        "formed_bond": "N-C",
        "broken_bond": "C-I",
        "reactant": "c1ccccc1I",
        "product": "c1ccc(N2CCCCC2)cc1",
        "substructure": "c-N",
        "side": "product",
        "reference": "O'Brien",
        "ingredient": "64-17-5",
        "site": "   ",
        "limit": 1,
    }
    for offset, key in enumerate(("pooled", "first", "unknown")):
        page = search(db, Search(**query, offset=offset))
        assert page["total"] == 3
        assert [r["id"] for r in page["rows"]] == [key]
    assert search(db, Search(**query, offset=3)) == {"total": 3, "rows": []}
    for change in (
        {"side": "reactant"},
        {"reference": "' OR 1=1 --"},
        {"ingredient": "etoh"},
    ):
        assert search(db, Search(**(query | change)))["total"] == 0
    assert search(db, Search(reactant="N1CCCCC1"))["rows"][-1]["status"] == "unresolved"


def test_verified_detail_preserves_original_evidence(db: Database) -> None:
    hit = search(db, Search(ingredient="EtOH"))["rows"][0]
    detail = record(db, hit["ref"])
    assert detail == record(db, "pooled")
    assert {k: detail[k] for k in hit} == hit
    assert hit["labels"] == hit["ingredients"] == ["EtOH"]
    assert hit["ids"] == [["EtOH", "64-17-5"]]
    assert hit["citation"] == "Journal (2024)" and hit["warnings"] == ["a", "b"]
    assert not ({"annotations", "notes", "identifiers", "procedure", "outcomes"} & hit.keys())
    assert detail["annotations"] == {}
    assert hit["title"] == "Pilot study" and hit["reference"] == "O'Brien"
    assert hit["stages"] == 3 and record(db, "unknown")["stages"] is None
    assert detail["identifiers"][1] == {
        "identifier_type": "cas",
        "value": " 64-17-5 ",
        "component_key": "s1",
        "source_role_hint": "solvent",
    }
    assert detail["notes"] == "β" and detail["procedure"] == "Stage 1"
    assert detail["outcomes"] == [{"value": 0.0, "unit": "percent"}]
    assert detail["ingestion_status"] == "review" and detail["warnings"] == ["a", "b"]
    assert detail["citation"] == "Journal (2024)" and "raw_fields" not in detail
    assert any(
        "DUPLICATE_ATOM_MAP" in w for w in record(db, "duplicate")["graph_warnings"]
    )
    with pytest.raises(KeyError):
        record(db, hit["ref"] + "0")


def test_unknown_component_and_annotations_stay_separate(
    db: Database, monkeypatch: pytest.MonkeyPatch
) -> None:
    raw = db.get("pooled").raw
    raw["conditions"]["components"].insert(0, {"identifiers": []})
    raw["raw_fields"].update(
        catalyst_amd="silica-supported", reagent_amd="added later", solvent_amd=""
    )
    monkeypatch.setattr(Observation, "raw", property(lambda _: raw))
    (hit,) = search(db, Search(ingredient="EtOH", limit=1))["rows"]
    assert hit["ids"] == [[], ["EtOH", "64-17-5"]]
    assert hit["labels"] == hit["ingredients"] == ["EtOH"]
    assert "annotations" not in hit
    detail = record(db, hit["ref"])
    assert detail["annotations"] == {
        "catalyst_amd": "silica-supported",
        "reagent_amd": "added later",
    }
    assert detail["notes"] == "β" and "irrelevant" not in detail


def test_search_carries_graph_warning_and_unknown_stage(db: Database) -> None:
    hits = {r["id"]: r for r in search(db, Search(ingredient="EtOH"))["rows"]}
    assert hits["unknown"]["stages"] is None
    unresolved = hits["duplicate"]
    assert unresolved["status"] == "unresolved" and unresolved["stages"] == 1
    assert unresolved["warnings"] == ["a", "b", "unresolved"]


def test_selection_cache_is_scoped_to_open_database(
    db: Database, tmp_path: Path
) -> None:
    query = Search(formed_bond="C-N")
    hit = search(db, query)["rows"][0]
    with Database(_snapshot(tmp_path, [("other", _AMINE, 1)])) as other:
        assert search(other, query)["total"] == 1
        with pytest.raises(KeyError):
            record(other, hit["ref"])
    assert search(db, query)["total"] == 4


def test_empty_and_malformed_filters_are_rejected(db: Database) -> None:
    assert Search().limit == 8
    for args in (
        {"limit": 0},
        {"limit": 21},
        {"offset": -1},
        {"side": "other"},
        {"file": "x"},
        {"site": "c" * 12_001},
        {"single_stage": "false"},
    ):
        with pytest.raises(ValidationError):
            Search(**args)
    for args in (
        {},
        {"side": "product", "ingredient": "  "},
        {"reference": None, "offset": 1},
    ):
        with pytest.raises(ValueError, match="filter"):
            search(db, Search(**args))
    for args in (
        {"site": "c"},
        {"formed_bond": "C-X"},
        {"reactant": "C.C"},
        {"substructure": "["},
    ):
        with pytest.raises(ValueError):
            search(db, Search(**args))
