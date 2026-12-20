"""Test the nested trial accounting without access to the private corpus."""

import json
from pathlib import Path

import pytest

from precedent_poc.checks.scale import BLOCKS, freeze
from precedent_poc.checks.scale_trials import _grade


def _entry(i: int, *, stage: int | None = 1, oid: str = "", extra: bool = False) -> dict:
    item = {"id": oid or f"source{i}", "valid": True, "stages": stage}
    sources = [item, dict(item, id="secondary")] if extra else [item]
    return {"case": "C21", "rank": i, "sources": sources}


def _vote(group: str = "Pd/L", **fields: object) -> dict:
    return {"supported": True, "stage": "single", "reason": "synthetic",
            "extra": "none", "group": group, **fields}


def test_scale_targets_valid_and_distinct_in_both_orders(tmp_path: Path) -> None:
    path = tmp_path / "panel.json"
    freeze(path)
    panel = json.loads(path.read_bytes())
    assert len(panel["cases"]) == 30
    assert panel["assignment"]["blocks"] == BLOCKS
    assert len({k for block in BLOCKS for k in block}) == 30
    path.write_text("changed")
    with pytest.raises(FileExistsError):
        freeze(path)


def test_disjoint_groups_unseen_evidence_and_duplicate_lead_ids() -> None:
    items = {"a": _entry(1), "b": _entry(2), "c": _entry(3), "d": _entry(4, oid="source1")}
    votes = {"a": _vote(), "b": _vote(), "c": _vote("Ni/L"), "d": _vote("Cu")}
    hits = {("C21", f"source{i}"): ["local", "either_detail"] for i in range(1, 4)}
    counts, rows = _grade(items, votes, hits, {"source1"})
    assert counts["groups"] == counts["detailed_groups"] == 2
    assert counts["new_supported"] == 2 and counts["groups_only_new"] == 1
    assert counts["supported"] == 3 and counts["repeated"] == 1
    assert not rows["d"]["supported"]


def test_partial_or_unattributed_claims_do_not_qualify() -> None:
    items = {"a": _entry(1, stage=2), "b": _entry(2, stage=None), "c": _entry(3, extra=True),
             "d": _entry(4), "e": _entry(5, stage=3)}
    votes = {"a": _vote(), "b": _vote(stage="unclear"), "c": _vote(extra="useful"),
             "d": _vote(supported=False), "e": _vote(stage="explicit")}
    hits = {("C21", f"source{i}"): ["local"] for i in (1, 2, 4, 5)}
    hits["C21", "secondary"] = ["local"]
    counts, rows = _grade(items, votes, hits, set())
    assert counts["groups"] == 1 and counts["single_groups"] == 0
    assert counts["supported"] == 1 and counts["unclear"] == 2
    assert rows["e"]["supported"] and not rows["c"]["supported"]
    assert counts["extra"] == counts["useful"] == 1


def test_empty_and_malformed_reviews() -> None:
    assert _grade({}, {}, {}, set())[0]["groups"] == 0
    with pytest.raises(ValueError, match="review keys"):
        _grade({"a": _entry(1)}, {}, {}, set())
    for bad in [_vote(extra="useful"), _vote(supported="yes"), _vote(group="")]:
        with pytest.raises(ValueError, match="Invalid grade"):
            _grade({"a": _entry(1)}, {"a": bad}, {}, set())
