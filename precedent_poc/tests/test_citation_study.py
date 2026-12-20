"""Controls for incremental evidence, repeated records, attribution and abstention."""

from copy import deepcopy

import pytest

from precedent_poc.checks.citation_study import _compare, _identity, _judge


def _entry() -> tuple[dict, dict, dict]:
    sources = [
        {"id": "i", "key": "S1", "identity": [["a", "b"], ["ab"]], "literature": True,
         "sites": [["aryl", "aryl_detail"]], "reference": "first paper", "stages": 1,
         "status": "resolved"},
        {"id": "j", "key": "S2", "identity": [["c", "d"], ["cd"]], "literature": True,
         "sites": [["amine", "amine_detail"]], "reference": "second paper", "stages": 1,
         "status": "resolved"},
    ]
    link = {"case": "C15", "session": "T", "alias": "L1", "sources": sources}
    individual = {s["key"]: {"stage": "single", "supported": True, "group": "ligand",
                             "reason": "recorded"} for s in sources}
    decision = {"lead_ok": True, "same": True, "adds": True, "clean": True, "reason": "new context"}
    return link, individual, decision


def test_repeated_reaction_key_ignores_map_order_and_reagent_column() -> None:
    key = _identity("Brc1ccccc1.NC>>CNc1ccccc1")
    assert key and key == _identity("[NH2:7]C.c1ccccc1Br>CCO>c1ccccc1NC")
    assert key != _identity("Clc1ccccc1.NC>>CNc1ccccc1")


def test_two_partial_records_never_become_a_local_or_joint_hit() -> None:
    link, individual, decision = _entry()
    runs = {"T": {"arm": "optional", "cases": ["C15", "C19"]}}
    score = _compare(runs, [link], individual, {"L1": decision})
    counts = score["totals"]["optional"]
    assert counts["gain"] == counts["gain_frozen"] == counts["gain_reference"] == 1
    assert counts["first_groups"] == counts["either_groups"] == counts["joint"] == 0
    assert score["cases"]["C19"]["optional"]["proposed"] == 0


@pytest.mark.parametrize("change", ["id", "identity", "sites", "literature", "stage",
                                    "same", "adds", "clean", "lead_ok", "group", "support"])
def test_failed_checks_block_incremental_credit(change: str) -> None:
    link, individual, decision = _entry()
    a, b = link["sources"]
    if change in ("id", "identity"):
        b[change] = a[change]
    elif change == "sites":
        b["sites"] = []
    elif change == "literature":
        b["literature"] = False
    elif change == "stage":
        b["stages"] = 2
    elif change == "group":
        individual["S2"]["group"] = "different ligand"
    elif change == "support":
        individual["S1"]["supported"] = False
    else:
        decision[change] = False
    assert not _judge(link, individual, decision)["gain"]


def test_explicit_step_and_additional_local_record_from_same_paper() -> None:
    link, individual, decision = _entry()
    a, b = link["sources"]
    b.update(sites=[["aryl", "amine", "local"]], reference=a["reference"], stages=2)
    individual["S2"]["stage"] = "explicit"
    grade = _judge(link, individual, decision)
    assert grade["gain"] and grade["either_supported"]
    assert not grade["first_supported"] and not grade["different_reference"]
    assert grade["new_tags"] == ["amine"]
    decision["clean"] = False
    assert not _judge(link, individual, decision)["either_supported"]


def test_groups_count_once_and_review_coverage_is_required() -> None:
    link, individual, decision = _entry()
    link["sources"][0]["sites"] = [["aryl", "amine", "local"]]
    other = deepcopy(link)
    other["alias"] = "L2"
    other["sources"] = [dict(link["sources"][0], id="m", key="S3")]
    individual["S3"] = individual["S1"].copy()
    runs = {"T": {"arm": "optional", "cases": ["C15"]}}
    with pytest.raises(ValueError, match="review keys"):
        _compare(runs, [link, other], individual, {"L1": decision})
    with pytest.raises(ValueError, match="single citation"):
        _compare(runs, [link, other], individual, {"L1": decision, "L2": decision})
    single = dict(decision, same=False, adds=False)
    result = _compare(runs, [link, other], individual, {"L1": decision, "L2": single})
    counts = result["totals"]["optional"]
    assert counts["first_supported"] == 2 and counts["first_groups"] == 1
    assert counts["either_groups"] == counts["pair"] == 1


def test_ambiguous_feature_attribution_and_splicing_receive_no_pair_credit() -> None:
    link, individual, decision = _entry()
    link["sources"][0]["sites"] = [["aryl", "amine", "local"]]
    link["sources"][1]["sites"].append(["aryl"])
    grade = _judge(link, individual, decision)
    assert not grade["gain"] and not grade["new_tags"]
    decision["clean"] = False
    grade = _judge(link, individual, decision)
    assert grade["first_supported"] and not grade["either_supported"]

