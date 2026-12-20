"""Synthetic controls for exhaustive, prefilter-free reaction-site comparisons."""

from dataclasses import replace
from hashlib import sha256
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from precedent_poc.checks.exhaustive import CN_PANEL, _classify, _compare, _Hit, _scan, _summary, evaluate
from precedent_poc.checks.partner_check import _direct
from precedent_poc.checks.site_check import LEVELS, PANEL, _questions
from reactive_taxonomy.reaction_graph import build_reaction_graph


def test_frozen_queries_match_either_reactant_order() -> None:
    for path in (PANEL, CN_PANEL):
        panel = json.loads(path.read_bytes())
        if path == CN_PANEL:
            assert list(panel["cases"]) == [f"C{i}" for i in range(7, 13)]
        for q in _questions(panel):
            left, right = panel["cases"][q.key]["reaction"].split(">>")
            graph = build_reaction_graph(".".join(reversed(left.split("."))) + ">>" + right)
            direct, strict = _classify(graph, {q.bond: [q]})[q.key]
            assert direct == strict == LEVELS
            assert set(direct) == _direct(graph, q)


def test_detail_on_opposite_orientations_never_implies_joint_match() -> None:
    panel = json.loads(PANEL.read_bytes())
    q = next(q for q in _questions(panel) if q.key == "S3")
    graph = build_reaction_graph(panel["cases"]["S3"]["reaction"])
    # One ring bears a nitrile. Asking for nitriles on both ends should fail.
    q = replace(q, patterns=(
        "c1ccccc1", "c1(-c2ccccc2)ccccc1", "c1ccccc1",
        "c1ccc(C#N)cc1", "c1(-c2ccccc2)ccc(C#N)cc1",
        "c1ccc(C#N)cc1", "c1(-c2ccccc2)ccc(C#N)cc1",
    ))
    direct, strict = _classify(graph, {q.bond: [q]})[q.key]
    assert set(direct) == _direct(graph, q) == set(LEVELS) - {"joint"}
    assert strict == ("local", "electrophile_detail", "either_detail")


def test_missing_correspondence_and_remote_leaving_group() -> None:
    q = _questions(json.loads(PANEL.read_bytes()))[0]
    graph = build_reaction_graph("Nc1ccccc1.Clc1ccccc1>>c1ccc(Nc2ccccc2)cc1")
    assert _classify(graph, {q.bond: [q]})[q.key] == (("local",), ("local",))
    remote = build_reaction_graph("Brc1ccc(Cl)cc1.Nc1ccccc1>>Clc1ccc(Nc2ccccc2)cc1")
    formed = next(e for e in graph.edits if e.edit_type == "formed")
    missing = replace(graph, edits=(replace(formed, product_atom_1=None),))
    conflict = replace(graph, status="unresolved", warnings=("SUPPLIED_MAP_CENTER_CONFLICT",))
    for case in (remote, missing, conflict):
        assert not _classify(case, {q.bond: [q]})
    ambiguous = replace(graph, edits=(formed, formed))
    assert _classify(ambiguous, {q.bond: [q]})[q.key] == (("local",), ())


def test_repeat_observations_and_prior_differences(tmp_path: Path) -> None:
    panel = json.loads(CN_PANEL.read_bytes())
    smiles = panel["cases"]["C7"]["reaction"]
    graph = build_reaction_graph(smiles)
    altered = replace(graph, partners=tuple(replace(p, anchor="other") for p in graph.partners))
    rows = [
        SimpleNamespace(
            observation_id=key, graph=altered, reaction_smiles=smiles, reference="same title",
            source="literature_reaction_dataset", raw={"conditions": {
                "warnings": ["UNSTRUCTURED_MULTISTAGE_CONDITIONS"] if key == "b" else [],
                "declared_stage_count": 2 if key == "b" else None,
            }},
        ) for key in ("b", "a")
    ]
    rows.append(SimpleNamespace(
        observation_id="c", graph=replace(graph, status="unresolved"), reaction_smiles="invalid"
    ))
    db = SimpleNamespace(
        metadata={"sample_sha256": "sample", "rows": "3", "chemistry": "version"},
        reactions=lambda: iter(rows),
    )
    (tmp_path / "sites_hits.jsonl").write_text(json.dumps({
        "case_id": "C1", "observation_id": "missing", "source": "other", "levels": ["local"],
    }))
    summary = evaluate(db, tmp_path)
    assert summary["distinct_reaction_smiles"] == 2 and summary["unresolved_observations"] == 1
    assert summary["prior"]["differences"]["C1"]["strict_lost"] == ["missing"]
    case = summary["cases"]["C7"]
    assert case["strict"]["local"] == 0
    assert case["direct"] == case["additional"]
    assert case["direct"]["distinct_reference_text"] == 1
    assert case["direct"]["unstructured_multistage"] == case["direct"]["undeclared_stage_count"] == 1
    output = tmp_path / "followup" / "reference_hits.jsonl"
    assert summary["hits_sha256"] == sha256(output.read_bytes()).hexdigest()
    records = [json.loads(line) for line in output.read_bytes().splitlines()]
    assert [r["observation_id"] for r in records] == ["a", "b"]
    assert all(r["strict"] == [] and r["direct"] == list(LEVELS) for r in records)
    rows.reverse()
    assert summary == evaluate(db, tmp_path)
    with pytest.raises(ValueError, match="Repeated"):
        _scan(rows + rows, _questions(panel))


def test_prior_comparison_exposes_changed_coverage_and_details(tmp_path: Path) -> None:
    hits = {"first": _Hit("lab", "one", False, False, LEVELS, ("local",)),
            "new": _Hit("lab", "two", False, False, ("local",), ())}
    summary = {"sample_sha256": "test", "cases": {"C1": {
        arm: _summary(hits, arm) for arm in ("strict", "direct", "additional")
    }}}
    (tmp_path / "sites_hits.jsonl").write_text(json.dumps({
        "case_id": "C1", "observation_id": "first", "source": "lab", "levels": list(LEVELS),
    }))
    previous = {"sample_sha256": "test", "cases": {"C1": {
        "strict_local": 1, "direct_local": 2, "either_detail": 1, "joint": 0,
        "additional_by_source": {"lab": 1}, "additional_ids": ["old"],
    }}}
    path = tmp_path / "partner_check.json"
    path.write_text(json.dumps(previous))
    result = _compare(tmp_path, summary, {"C1": hits}, ["C1"])["differences"]["C1"]
    assert result["strict_changed"] == ["first"]
    assert result["extra_lost"] == ["old"] and result["extra_gained"] == ["new"]
    assert result["direct_joint"] == [0, 1]
    path.write_text(json.dumps(dict(previous, sample_sha256="changed")))
    with pytest.raises(ValueError, match="Different sample_sha256"):
        _compare(tmp_path, summary, {"C1": hits}, ["C1"])
