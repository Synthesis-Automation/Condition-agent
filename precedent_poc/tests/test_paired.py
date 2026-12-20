"""Synthetic evidence and abstention controls for the paired trial scorer."""

from types import SimpleNamespace

import pytest

from precedent_poc.checks.paired import _compare, _counts, _evidence

RUNS = {"a": {"arm": "base", "cases": ["C13", "C14"]},
        "b": {"arm": "site", "cases": ["C13", "C14"]}}


def _row(i: int, **fields: object) -> dict:
    return {"case": "C13", "session": "a", "rank": i, "alias": f"P{i}", "id": f"obs{i}",
            "stages": 1, "valid": True, "literature": True, "reference": "same text",
            "levels": ["local", "either_detail"], "strict": False, **fields}


def _decision(group: str, stage: str = "single", supported: bool = True) -> dict:
    return {"group": group, "stage": stage, "supported": supported, "reason": "synthetic"}


def test_group_counts_are_separate_from_reference_and_id_counts() -> None:
    rows = [_row(1), _row(2), _row(3), _row(4, id="obs1")]
    review = {"P1": _decision("L1"), "P2": _decision("L1"),
              "P3": _decision("L2"), "P4": _decision("L3")}
    assert _counts(rows[::-1], review) == {
        "selected": 4, "valid": 3, "literature": 3, "references": 1, "single": 3,
        "strict": 0, "local": 3, "local_single": 3, "detail": 3, "joint": 0,
        "supported": 3, "systems": 2, "supported_detail": 3,
    }


def test_stage_and_claim_evidence_do_not_override_structural_criteria() -> None:
    rows = [_row(1, stages=2), _row(2, stages=None), _row(3, stages=2),
            _row(4, literature=False), _row(5, levels=[]), _row(6, valid=False),
            _row(7), _row(8), _row(9, session="b", case="C14")]
    review = {r["alias"]: _decision(r["id"]) for r in rows}
    review["P3"] = _decision("explicit step", stage="explicit")
    review["P7"] = _decision("stage conflict", stage="unclear")
    review["P8"] = _decision("", supported=False)
    report = _compare(RUNS, rows, review)
    assert report["totals"]["base"]["local"] == 5
    assert report["totals"]["base"]["systems"] == 1
    assert report["totals"]["site"]["systems"] == 1
    assert report["cases"]["C13"]["site"]["selected"] == 0
    assert report["site_wins"] == report["site_losses"] == 1
    assert report["ties"] == 0


def test_empty_shortlists_and_incomplete_reviews() -> None:
    assert _compare(RUNS, [], {})["ties"] == 2
    with pytest.raises(ValueError, match="review keys"):
        _compare(RUNS, [_row(1)], {})
    with pytest.raises(ValueError, match="Invalid condition review"):
        _compare(RUNS, [_row(1)], {"P1": _decision("   ")})
    with pytest.raises(ValueError, match="Invalid condition review"):
        _compare(RUNS, [_row(1)], {"P1": _decision("L", "probably")})


def test_masked_packet_preserves_competing_products_and_hides_allocation() -> None:
    raw = {"conditions": {"warnings": [], "procedure_text": ""},
           "raw_fields": {"yield_pct": "10", "notes": "two products"},
           "outcomes": [{"outcome_type": "reported_product_yield_pct", "value": v,
                         "metadata": {"product_smiles": s}} for s, v in [("NCCl", 10), ("NCBr", 65)]]}
    row = SimpleNamespace(raw=raw, reaction_smiles="ClCBr.N>>NCCl.NCBr", reference="reported",
                          ingredients=(), ingredient_names=(), stage_count=1, observation_id="private",
                          arm="site", levels=["local"])
    packet = _evidence(row)
    assert packet["product_outcomes"] == [{"smiles": "NCCl", "reported_pct": 10},
                                         {"smiles": "NCBr", "reported_pct": 65}]
    assert not {"observation_id", "arm", "levels", "yield_pct"}.intersection(packet)
