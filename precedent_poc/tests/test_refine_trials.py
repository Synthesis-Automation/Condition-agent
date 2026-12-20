"""Scientific controls for the second-pass search comparison without any private data."""

import pytest

from precedent_poc.checks.refine_trials import _case, _query, _slots


def test_edits_are_simultaneous_and_slots_are_never_silently_truncated() -> None:
    initial = ["a", "b", "c"]
    assert _slots(initial, []) == initial
    assert _slots(initial, [(5, "e"), (4, "d")]) == [*initial, "d", "e"]
    assert _slots(initial, [(1, "x"), (4, "y")]) == ["x", "b", "c", "y"]
    assert initial == ["a", "b", "c"]
    for bad in (
        [(0, "x")],
        [(5, "x")],
        [(1, "x"), (1, "y")],
        [(True, "x")],
        [(1, "x"), (3, "y"), (4, "z")],
        [(6, "x")],
    ):
        with pytest.raises(ValueError):
            _slots(initial, bad)
    with pytest.raises(ValueError):
        _slots(initial + ["d", "e"], [(6, "f")])


def _slot(name: str, rank: int, oid: str, stage: int = 1) -> dict:
    return {
        "case": "X",
        "rank": rank,
        "session": name,
        "sources": [{"valid": True, "id": oid, "stages": stage}],
    }


def _vote(group: str, stage: str = "single") -> dict:
    return dict(supported=True, group=group, stage=stage, extra="none", reason="test")


def test_change_preserves_empty_attempt_and_regrades_lost_or_upgraded_systems() -> None:
    links = {
        "a": _slot("base", 1, "a"),
        "b": _slot("base", 2, "b"),
        "c": _slot("swap", 2, "c"),
        "d": _slot("swap", 1, "d"),
        "e": _slot("duplicate", 3, "b"),
        "f": _slot("pool", 2, "f", stage=2),
        "g": _slot("pool", 3, "g", stage=2),
    }
    votes = {
        "a": _vote("Pd/L"),
        "b": _vote("Cu"),
        "c": _vote("Ni"),
        "d": _vote("Pd/L"),
        "e": _vote("different name"),
        "f": _vote("Cu", "unclear"),
        "g": _vote("Ni", "explicit"),
    }
    hits = {("X", k): ["local"] for k in "abdfg"}
    hits["X", "d"].extend(["either_detail", "joint"])
    case = _case(
        "X",
        links,
        votes,
        dict.fromkeys(("unchanged", "swap", "duplicate", "pool")),
        hits,
    )
    a = case["attempts"]
    assert a["unchanged"]["slots"] == case["base"]["slots"]
    assert a["unchanged"]["delta"] == 0
    assert a["swap"]["delta"] == -1 and a["swap"]["detail_delta"] == 1
    assert a["swap"]["lost"] == ["Cu"] and a["swap"]["upgraded"] == ["Pd/L"]
    assert a["swap"]["joint"] == ["Pd/L"]
    assert a["duplicate"]["delta"] == 0 and a["duplicate"]["counts"]["repeated"] == 1
    assert a["pool"]["lost"] == ["Cu"] and a["pool"]["gained"] == ["Ni"]
    assert a["pool"]["counts"]["single_groups"] == 1


def test_site_query_must_be_executed_and_cover_target_independently_of_hits() -> None:
    target = "Brc1ccccc1.NC>>CNc1ccccc1"
    good = "[c:1]Br.[NH2:2]C>>[c:1]-[NH:2]C"
    bad = good.replace("Br", "Cl")
    events = [
        dict(call="at_site", args=[good], positions=[], count=0),
        dict(
            call="at_site", args=[], kwargs={"smarts": bad}, positions=[1, 4], count=2
        ),
    ]
    assert _query(good, events, target) == dict(
        smarts=good, executed=True, covers=True, rows=[]
    )
    assert _query(bad, events, target) == dict(
        smarts=bad, executed=True, covers=False, rows=[1, 4]
    )
    assert not _query(good, [], target)["executed"]
    assert not _query("", events, target)["covers"]
    events[1]["count"] = 3
    with pytest.raises(ValueError, match="positions"):
        _query(bad, events, target)
