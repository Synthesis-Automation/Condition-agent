"""Exercise the local reaction panel from original observations through exported wells."""

import csv
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
import sqlite3
import sys

import pytest
from precedent_poc.build import build
from reagent_poc import demand, reaction_panel, reaction_panel_csv, SimilarityEngine
from reagent_poc.contributors import build_contributors
from reagent_poc.enrich import CatalogStore, main
from reagent_poc.pipeline import compile_catalog
from reagent_poc.reaction_index import SCOPES, build_index
from reagent_poc.workbench import ReviewBoard

_AMIDE = "CC(=O)O.NCc1ccccc1>>CC(=O)NCc1ccccc1"
_ANALOGUE = "CCC(=O)O.NCc1ccccc1>>CCC(=O)NCc1ccccc1"
_OTHER = "CC(=O)Cl.NCc1ccccc1>>CC(=O)NCc1ccccc1"


def _build_source(path: Path, specs: list[tuple]) -> None:
    path.mkdir()
    sample = path / "sample.jsonl.gz"
    with gzip.open(sample, "wt", encoding="utf8") as stream:
        for oid, rxn, cas, stages, ref in specs:
            claim = [{"identifier_type": "cas", "value": cas}]
            if oid == "conflict":
                claim.append({"identifier_type": "name", "value": "XPhos"})
            row = {
                "schema_version": "source_observation.v1",
                "observation_id": oid,
                "source": {"corpus_id": "lab", "reference": ref},
                "reaction": {"reaction_smiles": rxn},
                "ingestion_status": "accepted",
                "conditions": {
                    "components": [
                        {"source_role_hint": "reagent", "identifiers": claim}
                    ],
                    "declared_stage_count": stages,
                    "stages": [],
                    "warnings": [],
                },
                "outcomes": [{"value": 0.0}],
                "warnings": [],
            }
            stream.write(json.dumps(row) + "\n")
    (path / "sample_manifest.json").write_text(
        json.dumps(
            {
                "schema_version": "precedent_sample.v1",
                "row_count": len(specs),
                "sha256": sha256(sample.read_bytes()).hexdigest(),
            }
        )
    )
    build(path, workers=1)


def _catalog(root: Path) -> ReviewBoard:
    seen = set()
    sources = {}
    groups = []
    for scope in SCOPES:
        stats, rows = demand._snapshot(
            root / scope / "precedents.sqlite", scope, None, seen, None
        )
        sources[scope] = stats
        groups.extend(rows)
    payload = {
        "schema_version": "reagent_demand.v1",
        "sources": sources,
        "rows": groups,
    }
    return CatalogStore(root).publish(compile_catalog(payload, portfolio=root / "absent"))


@pytest.fixture(scope="module")
def local_panel(tmp_path_factory):
    root = tmp_path_factory.mktemp("reaction_panel")
    index = root / "index.sqlite"
    first = ("ref", _AMIDE, "148893-10-1", 1, "paper")
    _build_source(
        root / SCOPES[0],
        [
            first,
            ("a", _ANALOGUE, "538-75-0", 1, "other"),
            ("b", _ANALOGUE, "538-75-0", 1, "other"),
            ("conflict", _AMIDE, "693-13-0", 1, "conflict"),
            ("multi", _AMIDE, "693-13-0", 2, "pooled"),
        ],
    )
    _build_source(
        root / SCOPES[1],
        [
            first,
            ("exact", _AMIDE, "94790-37-1", None, "patent"),
            ("chloride", _OTHER, "693-13-0", 1, "another"),
        ],
    )
    board = _catalog(root)
    counts = build_index(board, path=index, data=root)
    assert counts["duplicate"] == 1 and counts["multistage"] == 1
    return dict(
        engine=SimilarityEngine(board=board, source=None), index_path=index, data=root
    )


def test_reactant_contributions_keep_source_maps_and_conditions_separate(tmp_path: Path) -> None:
    methyl = "cas:74-88-4"
    amine = "cas:74-89-5"
    chloride = "cas:75-36-5"
    mapped = "[CH3:1]I.[NH2:2][CH3:3]>>[CH3:1][NH:2][CH3:3]"
    reverse = "[NH2:2][CH3:3].[CH3:1]I>>[CH3:1][NH:2][CH3:3]"
    extra = ("first", mapped, "74-88-4", 1, "one")
    _build_source(tmp_path / SCOPES[0], [
        extra, ("second", reverse, "64-17-5", 1, "two"),
        ("conflict", mapped, "74-88-4", 1, "two"),
        ("multistage", mapped, "74-88-4", 2, "three"),
        ("bad", mapped.replace("NH2:2", "NH2:1"), "64-17-5", 1, "four"),
        ("isotope", mapped.replace("CH3:1", "13CH3:1"), "64-17-5", 1, "five"),
    ])
    _build_source(tmp_path / SCOPES[1], [
        extra, ("spectator", "CC(=O)Cl.NC.CI>>CC(=O)NC", "64-17-5", 1, "six"),
        ("inferred", "CC(=O)Cl.NC>>CC(=O)NC", "75-36-5", 1, "seven"),
    ])
    board = _catalog(tmp_path)
    before = board.coverage()
    ids = (methyl, amine, chloride, methyl, "cas:26628-22-8")
    report = build_contributors(board, data=tmp_path, substance_ids=ids)
    assert board.coverage() == before
    assert report == build_contributors(board, data=tmp_path, substance_ids=ids[::-1])
    assert report["skipped"] == {"cas:26628-22-8": "disconnected_or_invalid"}
    assert report["summary"]["selected"] == 3
    rows = {r["substance_id"]: r for r in report["materials"]}
    assert rows[methyl]["counts"] == {
        "no_resolved_condition": 2, "also_in_conditions": 1, "unverified": 1,
        "no_eligible_formed_bond": 1, "multistage": 1,
    }
    absent = rows[methyl]["retained"]["no_resolved_condition"]
    assert absent["parents"] == 1 and absent["mapped"] == 2
    sample, = absent["examples"]
    assert sample["observation_id"] == "second" and not sample["fields"]
    bond, = sample["bonds"]
    assert bond["evidence"] == "supplied_atom_mapping" and bond["mapped"]
    assert [a["atom_map_number"] for a in bond["before"]] == [1, 2]
    assert [a["atom_map_number"] for a in bond["after"]] == [1, 2]
    assert bond["before"][0]["component_index"] == 1
    assert rows[methyl]["retained"]["also_in_conditions"]["examples"][0]["fields"] == ("reagent",)
    assert rows[amine]["counts"]["no_resolved_condition"] == 6
    also = rows[chloride]["retained"]["also_in_conditions"]
    assert also["mapped"] == 0 and also["inferred_or_mixed"] == 1
    assert "INFERRED_GLOBAL_ATOM_CORRESPONDENCE" in also["examples"][0]["warnings"]
    assert report["summary"]["retained"]["no_resolved_condition"]["records"] == 6
    with pytest.raises(ValueError, match="Unknown"):
        build_contributors(board, data=tmp_path, substance_ids=("bad-id",))
    board.snapshot["sources"]["full"]["sha256"] = "stale"
    with pytest.raises(ValueError, match="differs"):
        build_contributors(board, data=tmp_path, substance_ids=(methyl,))


def test_contributor_cli_does_not_replace_an_existing_report(
    local_panel, tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    root = str(local_panel["data"])
    out = tmp_path / "report.json"
    monkeypatch.setattr(sys, "argv", [
        "enrich", "--home", root, "contributors", "--data", root,
        "--output", str(out), "--substance-id", "cas:75-36-5",
    ])
    main()
    before = out.read_bytes()
    report = json.loads(before)
    sample = report["materials"][0]["retained"]["no_resolved_condition"]
    assert sample["pairs"] == sample["inferred_or_mixed"] == 1
    assert sample["mapped_without_quality_review"] == 0
    assert sample["examples"][0]["observation_id"] == "chloride"
    with pytest.raises(SystemExit) as exc:
        main()
    assert exc.value.code != 0 and out.read_bytes() == before


def test_exact_and_cross_motif_analogues_are_auditable(local_panel):
    result = reaction_panel("HATU", _AMIDE, budget=6, **local_panel)
    assert [w.material.cas for w in result.wells] == [
        "148893-10-1",
        "94790-37-1",
        "538-75-0",
    ]
    ref, same, other = result.wells
    assert result.unfilled == 3 and result.eligible == 2
    assert ref.parents == same.exact_parents == other.parents == 1
    assert not same.cross_motif and other.cross_motif
    assert not other.examples[0].exact_reaction
    assert same.examples[0].reported.outcomes[0]["value"] == 0
    assert same.examples[0].reported.observation_id == "exact"
    rows = list(csv.DictReader(io.StringIO(reaction_panel_csv(result))))
    assert rows[1]["Example observation IDs"] == "exact"
    assert rows[2]["Cross-motif proposal"] == "True"


def test_exclusions_and_no_match_never_fall_back(local_panel):
    result = reaction_panel("HATU", _AMIDE, exclude=("DCC", "HBTU"), **local_panel)
    assert not result.eligible and len(result.wells) == 1
    assert len(reaction_panel("HATU", _AMIDE, budget=1, **local_panel).wells) == 1
    with pytest.raises(ValueError, match="carboxylic"):
        reaction_panel("HATU", _OTHER, **local_panel)
    with pytest.raises(ValueError, match="reference"):
        reaction_panel("HATU", _AMIDE, exclude=("HATU",), **local_panel)


def test_general_frequency_is_opt_in_and_never_counts_as_an_analogue(local_panel):
    strict = reaction_panel("HATU", _AMIDE, **local_panel)
    result = reaction_panel("HATU", _AMIDE, frequency_fallback=True, **local_panel)
    assert not strict.frequency_fallback and result.frequency_fallback
    assert result.wells[:-1] == strict.wells
    last = result.wells[-1]
    assert last.material.cas == "693-13-0"
    assert last.general_parents == 1 and not last.examples and not last.parents
    assert last.general_example.observation_id == "chloride"
    row = list(csv.DictReader(io.StringIO(reaction_panel_csv(result))))[-1]
    assert row["Selection basis"] == "General use only"
    assert row["General use observation ID"] == "chloride"
    assert row["Example observation IDs"] == ""
    excluded = reaction_panel(
        "HATU", _AMIDE, frequency_fallback=True, exclude=("DIC",), **local_panel
    )
    assert excluded.wells == strict.wells


def test_missing_and_stale_evidence_fail_closed(local_panel, tmp_path):
    import shutil

    params = dict(local_panel, index_path=tmp_path / "index.sqlite")
    with pytest.raises(ValueError, match="index"):
        reaction_panel("HATU", _AMIDE, **params)
    with pytest.raises(ValueError, match="original precedent"):
        reaction_panel("HATU", _AMIDE, **dict(local_panel, data=tmp_path))
    shutil.copyfile(local_panel["index_path"], params["index_path"])
    with sqlite3.connect(params["index_path"]) as db:
        db.execute("UPDATE meta SET value='stale' WHERE key='revision'")
    db.close()
    with pytest.raises(ValueError, match="Stale"):
        reaction_panel("HATU", _AMIDE, **params)
