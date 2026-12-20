"""Controls for the frozen questions, edit alignment and sample-restricted comparison."""

from contextlib import closing
from dataclasses import dataclass, replace
from hashlib import sha256
import json
from pathlib import Path
import sqlite3
from types import SimpleNamespace

import pytest

from precedent_poc.checks.partner_check import _direct
from precedent_poc.checks.site_check import LEVELS, PANEL, _align, _questions, _scan, evaluate
from reactive_taxonomy.reaction_graph import ReactionGraph, build_reaction_graph


@dataclass(frozen=True)
class _Row:
    observation_id: str
    graph: ReactionGraph
    reaction_smiles: str = "same input"
    source: str = "corpus"
    reference: str = "ref one"
    ingredients: tuple[str, ...] = ("name",)


@pytest.fixture(scope="module")
def questions() -> dict:
    return {q.key: q for q in _questions(json.loads(PANEL.read_bytes()))}


def _target(key: str) -> ReactionGraph:
    case = json.loads(PANEL.read_bytes())["cases"][key]
    return build_reaction_graph(case["reaction"])


def test_frozen_panel_controls_and_suzuki_product_orientation(questions: dict) -> None:
    assert len(questions) == 10  # Loading verifies all seven anchored motifs on each query.
    q = questions["S3"]
    site = _align(_target(q.key), q)
    assert site.levels(q) == LEVELS
    wrong = replace(q, product_anchors={**q.product_anchors, 4: (0, 1)})
    assert site.levels(wrong) == ("local", "electrophile_detail", "either_detail")


def test_reversed_partners_remote_handle_and_incomplete_evidence(questions: dict) -> None:
    broad = build_reaction_graph("Nc1ccccc1.Clc1ccccc1>>c1ccc(Nc2ccccc2)cc1")
    remote = build_reaction_graph("Brc1ccc(Cl)cc1.Nc1ccccc1>>Clc1ccc(Nc2ccccc2)cc1")
    formed = next(e for e in broad.edits if e.edit_type == "formed")
    ambiguous = replace(broad, edits=(*broad.edits, formed))
    missing = replace(broad, edits=(replace(formed, product_atom_1=None),))
    conflict = replace(broad, status="unresolved", warnings=("SUPPLIED_MAP_CENTER_CONFLICT",))
    rows = [_Row("broad", broad), _Row("remote", remote), _Row("ambiguous", ambiguous),
            _Row("missing", missing), _Row("conflict", conflict)]
    ids, unresolved, aligned, hits = _scan(rows, [questions["C1"]])
    assert len(ids) == 5 and unresolved == 1
    assert aligned["C1"] == 2  # Broad and remote. Only one reacted at chloride.
    assert set(hits["C1"]) == {"broad"}
    assert hits["C1"]["broad"].levels == ("local",)
    assert _direct(broad, questions["C1"]) == {"local"}
    for rejected in (remote, missing, conflict):
        assert not _direct(rejected, questions["C1"])


def test_direct_site_remains_available_without_equal_partner_keys(questions: dict) -> None:
    for key in ("A3", "C1", "S3"):
        graph, question = _target(key), questions[key]
        changed = replace(graph, partners=tuple(replace(p, anchor="other") for p in graph.partners))
        assert _align(changed, question) is None
        assert _direct(changed, question) == set(LEVELS)


def test_cap_is_inclusive_and_index_misses_fail_closed(tmp_path: Path, questions: dict) -> None:
    graph = _target("A3")
    rows = {_Row("first", graph), _Row("later", graph),
            _Row("untrusted", graph, source="other", reference="")}
    db = SimpleNamespace(reactions=lambda **kw: rows, substructure=lambda *args, **kw: rows,
                         metadata={"sample_sha256": "sample", "rows": "3", "chemistry": "test"})
    metadata = {"panel_sha256": sha256(PANEL.read_bytes()).hexdigest(), "sample_sha256": "sample",
                "visit_cap": 512, "cases": dict.fromkeys(questions), "release_id": "test"}
    (tmp_path / "baseline.json").write_text(json.dumps(metadata))
    with closing(sqlite3.connect(tmp_path / "baseline.sqlite")) as baseline:
        baseline.executescript("""
            CREATE TABLE membership(observation_id, position);
            INSERT INTO membership VALUES ('first',0),('later',1),('untrusted',NULL);
            CREATE TABLE candidates(case_id, visit, observation_id);
            INSERT INTO candidates VALUES ('A3',512,'first'),('A3',513,'later');
        """)
    arm = evaluate(db, tmp_path)["cases"]["A3"]
    assert arm["exhaustive"]["joint"] == arm["accelerated"]["joint"] == 3
    assert arm["uncapped"]["joint"] == arm["trusted"]["joint"] == 2
    assert arm["capped"]["joint"] == 1
    assert arm["evidence"]["either_detail"] == {
        "by_source": {"corpus": 2, "other": 1},
        "distinct_reaction_smiles": 1, "distinct_reference_text": 1,
        "with_reference_and_ingredients": 2,
    }
    db.substructure = lambda *args, **kw: set()
    with pytest.raises(ValueError, match="A3 accelerated"):
        evaluate(db, tmp_path)
