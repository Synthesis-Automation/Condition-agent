"""Pass graph-derived requirements between recorded condition queries."""

import json
from pathlib import Path

import pytest

from chem_coworker.scientific_workspace import ScientificWorkspace
from condition_recommender.generic_indexing import build_generic_index
from condition_recommender.processed_catalog import build_processed_catalog
from reactive_taxonomy.chemistry.smarts_cache import compile_smarts
from condition_recommender.shared_core_index import build_shared_core_index
from condition_recommender.sqlite_indexing import (
    load_sqlite_generic_index,
    save_sqlite_generic_index,
)
from tests.condition_recommender.test_shared_core_retrieval import record

ROOT = Path(__file__).resolve().parents[2]
COMPARE = "compare_condition_context"
SEARCH = "find_condition_precedents"
AMINOPYRIDINE = "[NH2;X3;+0]-[c]1[c][c][c][c][n;+0]1"


def _arylation(amine: str) -> str:
    """Keep the same ortho nitrile and competing chloride in each D03 analogue."""
    return f"N#Cc1cc(Cl)ccc1Br.{amine}>>N#Cc1cc(Cl)ccc1{amine}"


QUERY = _arylation("Nc1ccccn1")
ANILINE = _arylation("Nc1ccccc1")


def test_missing_feature_drives_a_replayable_condition_search(tmp_path: Path) -> None:
    """Only the methylated 2-aminopyridine has the right N position, despite zero yield."""
    rows = [
        record(1, ANILINE),
        record(2, _arylation("Nc1cccnc1")),  # 3-aminopyridine
        {**record(3, _arylation("Nc1ccc(C)cn1")), "yield_pct": 0},
    ]
    index = tmp_path / "conditions.sqlite"
    shared = tmp_path / "cores.sqlite"
    save_sqlite_generic_index(build_generic_index(rows), index)
    build_shared_core_index(load_sqlite_generic_index(index), shared)
    source = tmp_path / "source.jsonl"
    source.write_text("".join(json.dumps({**row, "source": {}}) + "\n" for row in rows), "utf-8")
    evidence = tmp_path / "observations.sqlite"
    build_processed_catalog(source, evidence, include_local_cores=False)
    w = ScientificWorkspace.create(
        tmp_path / "workspace", objective="Investigate a pyridyl nitrogen near the amine",
        repository=ROOT, artifacts={"condition_index": index, "shared_core_index": shared,
                                    "evidence_catalog": evidence},
    )
    query = w.conditions(QUERY)
    pair = query.compare(ANILINE)
    assert not pair.unresolved
    feature, = (
        item for item in pair.missing
        if item.kind == "heteroaryl_nitrogen" and item.distance_to_edit == 2
    )
    assert feature.query_id and feature.key
    assert any(item.kind == "nitrile" for item in pair.covered)

    pool = query.search(candidate_limit=32)
    hits = {hit.observation_id: hit for hit in pool.hits}
    assert set(hits) == {"obs-1", "obs-2", "obs-3"}
    assert feature in hits["obs-1"].missing
    assert feature in hits["obs-2"].missing
    assert feature in hits["obs-3"].covered

    focused = query.search(required_features=[feature], candidate_limit=32)
    event_count = len(w.store.events())
    local = pool.where(feature)
    assert local.hits == focused.hits
    assert local.artifact_ref == pool.artifact_ref
    assert len(w.store.events()) == event_count
    assert focused.compatibility == "not_assessed"
    assert focused.experimental_feasibility == "not_established"
    only, = focused.hits
    assert (only.reaction_id, only.observation_id, only.outcome) == (
        "reaction-3", "obs-3", "zero_yield",
    )
    assert len(pool.hits) == 3
    assert focused.artifact_ref != pool.artifact_ref
    # Apply a custom, atom-anchored RDKit predicate with no additional index access.
    amine, = (p for p in query.graph.partners if p.smiles == "Nc1ccccn1")
    pattern = compile_smarts(AMINOPYRIDINE, validate=True)

    def selected(hit):
        partner = hit.graph.partner_for(amine)
        return partner is not None and any(
            match[0] in partner.atom_indices for match in partner.mol().GetSubstructMatches(pattern)
        )

    chosen = pool.filter(selected)
    assert chosen.hits == focused.hits and len(w.store.events()) == event_count
    db = w.precedents()
    linked = db.from_search(chosen)
    assert len(linked) == 1 and len(db.from_search(pool.artifact_ref)) == 3
    record_view, = linked.observations()
    assert record_view.observation_id == only.observation_id
    assert record_view.recipe_id == "recipe-3" and record_view.recipe["temperature_c"] == 25
    assert db.from_search(only).hits[0].observation.observation_id == only.observation_id
    for detailed in (False, True):
        summary = w.call_summary(pair.artifact_ref, detailed=detailed)["result_summary"]
        assert feature.key in summary["context"]["missing"]
        assert len(summary["missing_requirement_indices"]) == len(pair.missing)
        summary = w.call_summary(focused.artifact_ref, detailed=detailed)["result_summary"]
        assert summary["candidate_truncated"] is False
        assert summary["qualified_count"] == 3 and summary["returned_count"] == 1
        assert summary["hits"][0]["outcome"] == "zero_yield"
        assert summary["hits"][0]["observation_id"] == only.observation_id

    with pytest.raises(RuntimeError, match="complete query features"):
        query.search(required_features=[feature.key])

    reopened = ScientificWorkspace(w.store.root)
    for result, operation in ((pair, COMPARE), (focused, SEARCH)):
        saved = reopened.store.read_artifact(result.artifact_ref)
        assert saved["operation"] == operation and saved["execution_status"] == "completed"
        replay = reopened.replay(result.artifact_ref)
        assert reopened.store.read_artifact(replay.artifact_ref)["matches"] is True


def test_condition_queries_discoverable_without_a_corpus(tmp_path: Path) -> None:
    """Graph comparisons work without indexes and searches report missing prerequisites."""
    w = ScientificWorkspace.create(
        tmp_path / "no-index", objective="Compare an analogue without a corpus", repository=ROOT,
    )
    helper, compare, search = w.help(["conditions", COMPARE, SEARCH])
    assert "w.conditions(" in helper["example"]
    assert compare["required_artifacts"] == []
    assert set(search["required_artifacts"]) == {"condition_index", "shared_core_index"}
    pair = w.conditions(QUERY).compare(ANILINE)
    assert pair.missing
    error = w.run_summary(SEARCH, {"reaction_smiles": QUERY})
    assert error["execution_status"] == "error"
    assert "condition_index" in error["error"]["message"]
