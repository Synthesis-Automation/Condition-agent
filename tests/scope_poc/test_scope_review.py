"""Advisory scope review contracts. All fixtures are local, synthetic observations."""

from __future__ import annotations

import sqlite3
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import orjson
import pytest

from scope_poc.assessment import Holdout, ScopeReview, outcome, product_key
from scope_poc.context import features
from scope_poc.index import VERSION, Evidence, create, insert
from scope_poc.priority import review_order
from scope_poc.review import concise, review_saved, review_step
from scope_poc.step import analyze

RXN = "CCBr.Oc1ccccc1>>CCOc1ccccc1"
MAPPED = "[CH3:1][CH2:2]Br.[OH:3][c:4]1[cH:5][cH:6][cH:7][cH:8][cH:9]1>>[CH3:1][CH2:2][O:3][c:4]1[cH:5][cH:6][cH:7][cH:8][cH:9]1"
ETHYL = "C[CH2:1]Br"
PHENOL = "c1ccc([OH:1])cc1"
EDITS = ("broken:Br-C:SINGLE>NONE", "formed:C-O:NONE>SINGLE", "hydrogen_change:O-H:SINGLE>NONE")
BASE = Evidence(
    RXN,
    "test",
    "paper",
    "series",
    "recipe",
    "listed",
    "reported_yield_pct",
    (80.0,),
    ("obs",),
    EDITS,
    (ETHYL, PHENOL),
    "rxn",
    "replayed",
)


def _make(root: Path, *rows: Evidence, holdout: Holdout = Holdout()) -> ScopeReview:
    path = root / "pilot.sqlite"
    db = sqlite3.connect(path)
    create(db)
    with db:
        db.execute(
            "INSERT INTO metadata VALUES(?)", (orjson.dumps(dict(version=VERSION, catalog_id="a")),)
        )
        insert(db, iter(rows))
    db.close()
    return ScopeReview(path, holdout=holdout)


def _other(idx: int, y: float = 80, *, recipe: str = "recipe") -> Evidence:
    rxns = [
        "CCCBr.Oc1ccccc1>>CCCOc1ccccc1",
        "CCCCBr.Oc1ccccc1>>CCCCOc1ccccc1",
        "CCBr.Cc1ccc(O)cc1>>CCOc1ccc(C)cc1",
        "CCBr.Fc1ccc(O)cc1>>CCOc1ccc(F)cc1",
        "BrCc1ccccc1.Oc1ccccc1>>c1ccc(COc2ccccc2)cc1",
    ]
    p = analyze(rxns[idx])
    assert p.status == "replayed"
    return replace(
        BASE, reaction=p.reaction, sites=p.sites, ids=(f"o{idx}",), values=(y,), recipe=recipe
    )


def test_order_mapping_and_contradiction() -> None:
    plain = analyze(RXN)
    mapped = analyze("Oc1ccccc1.BrCC>>CCOc1ccccc1", MAPPED)
    assert mapped.status == plain.status == "replayed"
    assert mapped.reaction == plain.reaction and mapped.sites == plain.sites
    assert analyze(RXN, MAPPED.replace("Br", "Cl")).status == "mapping_conflict"
    assert analyze(RXN, MAPPED.replace("[CH3:1]", "[CH3:2]")).status == "mapping_conflict"


def test_feature_compatibility_distinguishes_activated_sites() -> None:
    assert "benzylic" in features("Br[CH2:1]c1ccccc1")
    assert "benzylic" not in features(ETHYL)
    assert "beta-H" in features(ETHYL)
    assert features("Br[CH2:1]C(C)=O") != features(ETHYL)


def test_invalid_or_inconsistent_query_never_promoted(tmp_path: Path) -> None:
    with _make(tmp_path, BASE) as db:
        for x in ("nonreaction", "CCBr>>CCBr", "CCBr.Oc1ccccc1>O>CCOc1ccccc1"):
            r = db.review(x)
            assert r["tier"] == "unresolved" and not r["axes"]
        r = db.review(RXN, mapped=MAPPED.replace("Br", "Cl"))
        assert r["tier"] == "unresolved"
        assert not r["exact"]["records"]


@pytest.mark.parametrize(
    ("values", "expected"),
    [
        ([None], "missing"),
        ([0], "zero"),
        ([4], "low"),
        ([20], "positive"),
        ([0, 40], "conflicting"),
        ([19, 20], "conflicting"),
        ([21, 90], "conflicting"),
    ],
)
def test_numeric_status(values: list, expected: str) -> None:
    assert outcome(values, "reported_yield_pct") == expected


def test_direct_assays_and_recipe_filter(tmp_path: Path) -> None:
    uv = replace(
        BASE,
        source="other",
        recipe="uv",
        values=(0,),
        ids=("uv_zero",),
        measure="uv_area_yield_pct",
    )
    with _make(tmp_path, BASE, uv, replace(uv, recipe="uv2", values=(45,), ids=("uv_high",))) as db:
        r = db.review(RXN)
        assert r["tier"] == "direct_caution"
        assert r["exact"]["counts"] == dict(positive=1, zero=1, uv_detected=1)
        assert db.review(RXN, recipe="uv2")["tier"] == "direct_other"
        assert db.review(RXN, recipe="recipe")["tier"] == "direct_positive"
        assert db.review(RXN, recipe="absent")["exact"]["other_recipe_records"] == 3
        assert "uv_zero" in concise(review_step(db, RXN))


def test_replicates_are_not_independent_successes(tmp_path: Path) -> None:
    with _make(tmp_path, BASE, replace(BASE, values=(0,), ids=("b",))) as db:
        result = db.review(RXN)
        assert result["exact"]["counts"] == {"conflicting": 1}
        assert result["tier"] == "direct_caution"


def test_analogue_repeats_keep_every_id_and_flag_disagreement(tmp_path: Path) -> None:
    first = _other(1)
    with _make(tmp_path, first, replace(first, values=(0,), ids=("failed",))) as db:
        report = db.review(RXN)
        axis = report["axes"][1]
        assert axis["counts"] == {"conflicting": 1}
        assert axis["examples"]["counterexample"][0]["ids"] == ["o1", "failed"]
        assert not axis["favourable_structures"]


def test_isotope_only_change_is_not_independent_support(tmp_path: Path) -> None:
    carbon13 = replace(
        BASE, reaction="[13CH3]CBr.Oc1ccccc1>>[13CH3]COc1ccccc1", sites=("[13CH3][CH2:1]Br", PHENOL)
    )
    with _make(tmp_path, carbon13) as db:
        axis = db.review(RXN)["axes"][1]
        assert not axis["favourable_structures"]
        assert axis["examples"]["context_differs"][0]["context_warning"]


def test_counterexample_is_not_transferable_support(tmp_path: Path) -> None:
    with _make(tmp_path, BASE, _other(4)) as db:
        axis = db.review(RXN)["axes"][1]
        assert axis["counts"] == {"context_differs": 1}
        change = axis["same_protocol_controls"][0]
        assert "benzylic" in change["source_only"]
        assert change["matched_to"] == [["obs"]]
        assert not axis["favourable_structures"]


def test_two_sides_require_identical_protocol(tmp_path: Path) -> None:
    rows = [_other(i, recipe="r1" if i < 2 else "r2") for i in range(4)]
    with _make(tmp_path, *rows) as db:
        report = db.review(RXN)
        assert not report["shared_protocols"] and not report["exact"]["records"]
        assert report["tier"] == "one_side"


def test_interpolation_is_not_direct(tmp_path: Path) -> None:
    with _make(tmp_path, *[_other(i) for i in range(4)]) as db:
        result = db.review(RXN)
        assert result["tier"] == "both_sides"
        assert not result["exact"]["records"] and len(result["shared_protocols"]) == 1


def test_alternate_site_is_separate_from_direct_and_analogue_evidence(tmp_path: Path) -> None:
    probe = analyze("CCBr.OCc1ccc(O)cc1>>CCOCc1ccc(O)cc1")
    other = analyze("CCBr.OCc1ccc(O)cc1>>CCOc1ccc(CO)cc1")
    assert probe.status == other.status == "replayed"
    records = [
        replace(BASE, reaction=p.reaction, sites=p.sites, ids=(str(i),))
        for i, p in enumerate((probe, other))
    ]
    with _make(tmp_path, *records) as db:
        report = db.evaluate(probe)
        assert report["exact"]["records"] == 1
        assert not any(a["counts"] for a in report["axes"])
        (rival,) = report["other_sites"]
        assert rival["reaction"] == other.reaction
        assert rival["same_listed_protocol"]


def test_measurement_conflict_shows_paired_control(tmp_path: Path) -> None:
    with _make(tmp_path, _other(0), _other(1, 0)) as db:
        r = db.review(RXN)
        assert r["tier"] == "analogue_caution"
        contrast = r["axes"][1]["matched_contrast"]
        assert contrast["positive"]["ids"] == ["o0"]
        assert contrast["adverse"]["ids"] == ["o1"]


def test_holdout_binds_product_reference_and_ids(tmp_path: Path) -> None:
    exclude = Holdout(
        frozenset([product_key("CCOc1ccccc1")]), frozenset(["training"]), frozenset(["test"])
    )
    with _make(
        tmp_path,
        BASE,
        replace(_other(1), reference="training"),
        replace(_other(2), reaction_id="test"),
        holdout=exclude,
    ) as db:
        r = db.review(RXN)
        assert not r["exact"]["records"]
        assert not any(a["counts"] for a in r["axes"])


def test_reordering_preserves_every_slot_and_gate() -> None:
    tiers = ["unknown", "unresolved", "one_side", "direct_positive", "both_sides"]
    eligible = [True, True, True, False, True]
    assert review_order(tiers, eligible) == [4, 1, 2, 3, 0]
    assert review_order(tiers, eligible, conservative=True) == [4, 1, 0, 3, 2]


def test_saved_search_preserves_all_realizations_and_gates(tmp_path: Path) -> None:
    row = dict(
        realization_id="a",
        target_smiles=RXN.split(">>")[1],
        precursor_smiles=RXN.split(">>")[0],
        condition_query_reaction_smiles=MAPPED,
        forward_validation_status="verified_signature",
        precursor_compatibility_disposition="pass",
        reaction_compatibility_disposition="pass",
        template_id="t",
    )
    strategy = dict(
        strategy_id="A",
        representative=row,
        alternate_realizations=[
            dict(row, realization_id="b", precursor_compatibility_disposition="demote")
        ],
    )
    payload = dict(
        operation="disconnect_target",
        execution_status="completed",
        result=dict(
            valid=True,
            strategies=[strategy],
            displaced_baseline=[dict(strategy, strategy_id="C", alternate_realizations=[])],
        ),
    )
    store = SimpleNamespace(
        events=lambda: [SimpleNamespace(artifact_ref="ref", kind="call")],
        read_artifact=lambda ref: payload,
    )
    with _make(tmp_path, BASE) as db:
        r = review_saved(db, SimpleNamespace(store=store), "ref")
        assert [x["eligible_for_experimental_order"] for x in r["candidates"]] == [
            True,
            False,
            True,
        ]
        assert r["candidates"][-1]["pool"] == "displaced_baseline"
        assert len(r["direct_evidence"]) == 3
        assert r["candidates"][0]["proposal"]["saved_candidate"]["source_ref"] == "ref"
        with pytest.raises(ValueError):
            review_saved(db, SimpleNamespace(store=store), "unrecorded")
