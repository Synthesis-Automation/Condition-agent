"""Regression controls for paired, masked single-step development studies."""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pytest

from retro_poc.agent_review import grade, packets
from retro_poc.benchmark import check_split, correct_index, evaluate, summarize
from retro_poc.candidates import check_freeze
from retro_poc.comparison import ARMS, compare_pair, evidence_for, index_support, ordering
from retro_poc.panel import Panel, save, select_cases
from condition_recommender.corpus_io import file_sha256


def _option(precursors: str, template: str, **flags: Any) -> dict[str, Any]:
    return dict(precursors=precursors, template_id=template,
                retained=[template], compatibility="pass", round_trip="verified_signature", **flags)


def _example() -> tuple[list[dict[str, Any]], dict[str, Any]]:
    cases = [{
        "id": "test", "source": "literature", "target": "CCNc1ccccc1",
        "expected": "CCBr.Nc1ccccc1", "reference": "held-out",
        "candidates": [_option("CCN.Clc1ccccc1", "a"), _option("Nc1ccccc1.CCBr", "b"),
                       _option("CCN.Brc1ccccc1", "c")],
    }]
    evidence = {
        "a": dict(product="CCNc1ccc(Cl)cc1", precursors="CCN.Clc1ccc(Cl)cc1", reference="1", templates=["a"]),
        "b": dict(product="CNC", precursors="CN.CBr", reference="2", templates=["b"]),
        "c": dict(product="CCCNCC", precursors="CCCN.CCBr", reference="3", templates=["c"]),
        "extra": dict(product="CCNc1ccccc1C", precursors="Nc1ccccc1C.CCBr", reference="4", templates=["b"]),
    }
    return cases, evidence


def test_comparison_is_permutation_invariant_and_partner_sensitive() -> None:
    a = compare_pair("CCO", "CCBr.O", "r", "CCO", "O.CCBr")
    assert a and a.score == 1
    assert compare_pair("CCO", "O.CCBr", "r", "CCO", "CCBr.O") == a
    b = compare_pair("CCO", "O.CCBr", "r", "CCO", "CCBr.CCBr")
    assert b and b.score < 1 and len(b.partner_similarities) == 2
    assert compare_pair("CCO", "O.CCBr", "r", "CCO", "CCCl") is None


def test_connected_proposal_does_not_inherit_two_partner_support() -> None:
    case, evidence = _example()
    cyclic = _option("OCCBr", "a")
    d = evidence_for("C1CO1", cyclic, index_support(evidence), evidence)
    assert d["count_mismatch"] and d["observed_counts"] == {2: 1}
    assert d["precursor_count"] == 1 and d["full"] is None
    evidence["a"]["source_transfer_blocked"] = True
    d = evidence_for("C1CO1", cyclic, index_support(evidence), evidence)
    assert not d["count_mismatch"] and not d["observed_counts"]


def test_cannot_mix_product_from_one_example_with_inputs_from_another() -> None:
    case, evidence = _example()
    option = case[0]["candidates"][1]
    evidence["b"]["product"] = case[0]["target"]
    evidence["extra"].update(product="CNC", precursors=option["precursors"])
    d = evidence_for(case[0]["target"], option, index_support(evidence), evidence)
    assert d["full"]["score"] < 1
    assert d["retained"]["reaction_id"] == "b"
    assert d["product_only"]["score"] == 1
    evidence["b"]["source_transfer_blocked"] = True
    evidence["extra"]["mode"] = "all_inputs_fallback"
    d = evidence_for(case[0]["target"], option, index_support(evidence), evidence)
    assert d["full"] is None and d["linked"] == 2 and not d["compared"]
    with pytest.raises(ValueError, match="missing"):
        evidence_for(case[0]["target"], option, {}, evidence)


def test_ordering_preserves_ties_warning_and_unknown_slots() -> None:
    details = [
        {"eligible": True, "full": {"score": 0.1}},
        {"eligible": False, "full": {"score": 1}},
        {"eligible": True, "full": None},
        {"eligible": True, "full": {"score": 0.6}},
        {"eligible": True, "full": {"score": 0.6}},
    ]
    assert ordering(details, "full") == [3, 1, 2, 4, 0]
    with pytest.raises(ValueError):
        ordering(details, "new")


def test_matching_preserves_stereo_and_component_multiplicity() -> None:
    case = {"id": "a", "expected": "F[C@H](Cl)Br.O.O", "candidates": [
        {"precursors": "O.O.F[C@@H](Cl)Br"}, {"precursors": "O.F[C@H](Cl)Br"},
        {"precursors": "O.F[C@H](Cl)Br.O"},
    ]}
    assert correct_index(case) == 2
    case["candidates"].append({"precursors": case["expected"]})
    with pytest.raises(ValueError, match="duplicate"):
        correct_index(case)


def test_exclude_heldout_reference_id_and_nonisomeric_product() -> None:
    cases, evidence = _example()
    check_split(cases, evidence)
    for change in ({"reference": "1"}, {"id": "a"}, {"target": "CCNc1ccc(Cl)cc1"}, {"reference": ""}):
        with pytest.raises(ValueError, match="overlapping"):
            check_split([{**cases[0], **change}], evidence)
    evidence["a"]["product"] = "F[C@H](Cl)Br"
    with pytest.raises(ValueError, match="overlapping"):
        check_split([{**cases[0], "target": "F[C@@H](Cl)Br"}], evidence)
    probe = SimpleNamespace(product_smiles="F[C@@H](Cl)Br", precursor_smiles="CC", reference_id="p")
    with pytest.raises(ValueError, match="Not enough"):
        select_cases({"literature": {"new": probe}}, evidence, Panel(targets=1, min_atoms=1))


def test_unrecoverable_targets_stay_in_denominator() -> None:
    values = [
        dict(details=[], ranks={arm: None for arm in ARMS}, orders={arm: [] for arm in ARMS}),
        dict(details=[], ranks={arm: 1 for arm in ARMS}, orders={arm: [] for arm in ARMS}),
    ]
    result = summarize(values)
    assert result["targets"] == 2 and result["out_of_list"] == 1
    assert result["arms"]["full"]["mrr"] == 0.5


def test_complete_replay_and_masked_review(tmp_path: Path) -> None:
    cases, evidence = _example()
    save(tmp_path / "cases.json", cases)
    save(tmp_path / "evidence.json", evidence)
    save(tmp_path / "freeze.json", {"sha256": {"evidence.json": file_sha256(tmp_path / "evidence.json")}})
    digest = file_sha256(tmp_path / "freeze.json")
    save(tmp_path / "assays.json", {rid: {"outcomes": []} for rid in evidence})
    save(tmp_path / "assay_audit.json", {"panel": digest, "sha256": file_sha256(tmp_path / "assays.json")})
    save(tmp_path / "search.json", {"panel": digest, "cases_sha256": file_sha256(tmp_path / "cases.json")})
    result = evaluate(tmp_path)["all"]
    assert result["arms"]["original"]["top1"] == 0 and result["arms"]["original"]["top3"] == 1
    assert result["arms"]["full"]["top3"] == 1
    packets(tmp_path)
    root = tmp_path / "reviewers"
    a, b = [json.loads((root / f"packet_{label}.json").read_bytes())["Q01"] for label in "AB"]
    assert set(a) == {"target", "options", "analogues"}
    assert set(b) == {"target", "options"} and b["options"] == a["options"]
    assert "held-out" not in str(a) and "held-out" not in str(b)
    key = json.loads((root / "key.json").read_bytes())["Q01"]
    save(root / "answers_A.json", {"Q01": key["correct"]})
    save(root / "answers_B.json", {})
    with pytest.raises(ValueError, match="Missing"):
        grade(tmp_path)
    save(root / "answers_B.json", {"Q01": next(s for s in "abc" if s != key["correct"])})
    assert grade(tmp_path)["paired"]["gains"] == 1
    with pytest.raises(ValueError, match="responses"):
        packets(tmp_path)
    save(root / "packet_A.json", {})
    with pytest.raises(ValueError, match="changed"):
        grade(tmp_path)
    save(tmp_path / "evidence.json", {})
    with pytest.raises(ValueError, match="changed"):
        check_freeze(tmp_path)
