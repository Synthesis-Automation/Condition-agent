"""Exercise the local reaction panel from original observations through exported wells."""

import csv
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
import sqlite3

import pytest
from precedent_poc.build import build
from reagent_poc import demand, reaction_panel, reaction_panel_csv, SimilarityEngine
from reagent_poc.enrich import CatalogStore
from reagent_poc.pipeline import compile_catalog
from reagent_poc.reaction_index import build_index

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


@pytest.fixture(scope="module")
def local_panel(tmp_path_factory):
    root = tmp_path_factory.mktemp("reaction_panel")
    index = root / "index.sqlite"
    scopes = ("full", "expanded-conditions")
    first = ("ref", _AMIDE, "148893-10-1", 1, "paper")
    _build_source(
        root / scopes[0],
        [
            first,
            ("a", _ANALOGUE, "538-75-0", 1, "other"),
            ("b", _ANALOGUE, "538-75-0", 1, "other"),
            ("conflict", _AMIDE, "693-13-0", 1, "conflict"),
            ("multi", _AMIDE, "693-13-0", 2, "pooled"),
        ],
    )
    _build_source(
        root / scopes[1],
        [
            first,
            ("exact", _AMIDE, "94790-37-1", None, "patent"),
            ("chloride", _OTHER, "693-13-0", 1, "another"),
        ],
    )
    seen = set()
    sources = {}
    groups = []
    for scope in scopes:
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
    board = CatalogStore(root).publish(
        compile_catalog(payload, portfolio=root / "absent")
    )
    counts = build_index(board, path=index, data=root)
    assert counts["duplicate"] == 1 and counts["multistage"] == 1
    return dict(
        engine=SimilarityEngine(board=board, source=None), index_path=index, data=root
    )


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
