"""Regression controls for paired nitrogen contexts and reversible slot changes."""

import pytest

from reactive_taxonomy.reaction_graph import build_reaction_graph

from precedent_poc.checks.retention import BLOCKS, panel, revise
from precedent_poc.checks.retention_trials import _assess, _plans
from precedent_poc.sites import _SiteQuery


def test_single_stage_retention_does_not_discard_proposal_or_block_additions() -> None:
    start = ["first", "second"]
    edits = [(3, "additional"), (1, "pooled")]
    stages = {"first": 1, "second": 1, "pooled": 2, "additional": None}
    result = revise(start, edits, stages)
    assert result.submitted == ("pooled", "second", "additional")
    assert result.retained == ("first", "second", "additional")
    assert result.pending == ((1, "pooled"),)
    assert start == ["first", "second"]
    assert revise(start, [], stages).retained == tuple(start)


@pytest.mark.parametrize(
    ("old", "new", "hold"),
    [
        (1, 1, False),
        (1, None, True),
        (1, 3, True),
        (None, 1, False),
        (2, 1, False),
        (2, None, False),
    ],
)
def test_stage_pairs(old: int | None, new: int | None, hold: bool) -> None:
    trial = revise(["a"], [(1, "b")], {"a": old, "b": new})
    assert trial.retained == (("a",) if hold else ("b",))
    assert trial.pending == (((1, "b"),) if hold else ())


def test_invalid_edits_are_never_published() -> None:
    for edits in ([(1, "x"), (1, "y")], [(3, "x")], [(0, "y")], [(1, "unresolved")]):
        with pytest.raises(ValueError):
            revise(["a"], edits, {"a": 1, "x": 1, "y": 1})


def test_pair_controls_and_input_site_specificity() -> None:
    data = panel()
    queries = data["queries"]
    assert len(queries) == 12
    for amine, lactam in zip(BLOCKS[0], BLOCKS[1], strict=True):
        assert queries[amine]["broad"] == queries[lactam]["broad"]
        for key in (amine, lactam):
            target = build_reaction_graph(data["cases"][key]["reaction"])
            assert _SiteQuery.parse(queries[amine]["broad"]).matches(target)
            assert _SiteQuery.parse(queries[amine]["controlled"]).matches(target) == (
                key == amine
            )
            assert _SiteQuery.parse(queries[lactam]["controlled"]).matches(target) == (
                key == lactam
            )
    for k in BLOCKS[2]:
        assert queries[k]["broad"] == queries[k]["controlled"]
    for k in BLOCKS[3]:
        # A newly formed amide, or a protecting group at another nitrogen, does not classify the incoming N as acylated.
        assert queries[k]["carbonyl"] is False
        assert _SiteQuery.parse(queries[k]["controlled"]).matches(
            build_reaction_graph(data["cases"][k]["reaction"])
        )


def test_same_stage_rule_can_protect_a_lead_or_hide_an_explicitly_supported_alternative() -> (
    None
):
    def link(kind: str, rank: int, stage: int, identifier: str) -> dict:
        return dict(
            case="X",
            session=kind,
            rank=rank,
            sources=[dict(stages=stage, valid=True, id=identifier)],
        )

    links = {
        "a": link("initial", 1, 1, "u"),
        "b": link("initial", 2, 1, "v"),
        "c": link("ordinary", 1, 2, "w"),
        "d": link("targeted", 2, 2, "x"),
    }
    plan = _plans(["X"], links)["X"]
    votes = {
        k: dict(supported=True, stage=stage, group=group, extra="none", reason="test")
        for k, stage, group in [
            ("a", "single", "Pd"),
            ("b", "single", "Cu"),
            ("c", "unclear", "Cu"),
            ("d", "explicit", "Ni"),
        ]
    }
    hits = {("X", k): ["local"] for k in "uwx"}
    result = _assess(plan, links, votes, hits)
    assert result["ordinary"]["delta"] == 1
    assert result["ordinary"]["preserved"] == ["Pd"]
    assert result["targeted"]["delta"] == -1
    assert result["targeted"]["foregone"] == ["Ni"]
    assert result["targeted"]["pending"] == ["d"]
    assert result["targeted"]["retained"]["slots"] == ["a", "b"]
