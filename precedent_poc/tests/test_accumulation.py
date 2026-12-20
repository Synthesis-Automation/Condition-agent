"""Synthetic evidence replay with no archived data or model calls."""

from pathlib import Path

import pytest

from precedent_poc import Database
from precedent_poc.build import build
from precedent_poc.checks.accumulation import (
    _complement,
    _retention,
    _verify,
    retention_attempts,
)
from precedent_poc.tests.test_database import _CN, _sample


def test_replay_preserves_sources_without_pooling_arms_or_crediting_every_edit() -> (
    None
):
    """A repeated condition system can displace another one in a ranked list."""
    initial = dict(slots=["a", "b"], groups=["Pd", "Cu"])
    row = dict(
        initial=initial,
        ordinary=dict(
            edits=["c"],
            submitted=dict(slots=["a", "c"], groups=["Pd"]),
            retained=initial,
        ),
        targeted=dict(
            edits=["d"],
            submitted=dict(slots=["d", "b"], groups=["Ni", "Cu"]),
            retained=initial,
        ),
    )
    scores = dict(
        cases={"X": {"controlled": row}},
        records={tag: {"sources": [{"id": tag}]} for tag in "abcd"},
    )
    attempts = list(retention_attempts(scores))
    assert attempts[0][2] == attempts[1][2] == [{"id": "a"}, {"id": "b"}]
    assert [a[3] for a in attempts] == [[{"id": "c"}], [{"id": "d"}]]
    counts = _retention(scores)
    assert counts["ordinary"]["groups_union"] == 2
    assert counts["targeted"]["groups_union"] == 3
    total = counts["total"]
    assert total["groups_start"] == total["groups_with_holds"] == 4
    assert total["groups_submitted"] == 3
    assert total["groups_lost"] == 2 and total["groups_gained"] == 1
    assert total["sources_start"] == total["sources_submitted"] == 4
    assert total["sources_union"] == 6
    row["ordinary"]["edits"] = []
    with pytest.raises(ValueError, match="edits"):
        _retention(scores)


def test_complement_counts_context_and_local_support_separately() -> None:
    """A source can recur for another target or add context to a partial lead."""
    links, grades = [], {}
    for alias, case, ids, local, gain in (
        ("a", "X", "pq", True, True),
        ("b", "X", "qr", True, False),
        ("c", "Y", "pq", True, False),
        ("d", "Y", "st", False, True),
    ):
        links.append(
            dict(
                session="run", case=case, alias=alias, sources=[{"id": i} for i in ids]
            )
        )
        grades[alias] = dict(
            first_supported=local,
            either_supported=local,
            group="Pd" if local else "Cu",
            pair=True,
            gain=gain,
        )
    scores = dict(
        links=links, runs={"run": {"arm": "optional"}}, primary={"grades": grades}
    )
    result = _complement(scores, "primary")["optional"]
    assert result["sources_first"] == 4 and result["sources_union"] == 7
    assert result["credited_pairs"] == 2 and result["credited_on_supported"] == 1
    assert result["credited_groups"] == 2 and result["credited_on_partial"] == 1
    assert result["groups_first"] == result["groups_either"] == 2
    assert result["groups_gained"] == result["groups_lost"] == 0


def test_sample_and_identity_checks(tmp_path: Path) -> None:
    """Verify both references and IDs even for repeated citations."""
    _sample(tmp_path, [("a", _CN), ("b", _CN)])
    with Database(build(tmp_path, workers=1)) as db:
        source = {"id": "a", "ref": db.get("a").ref}
        records = [{"sources": [source, {"id": "a"}]}]
        assert _verify(db, db.metadata, records) == {"a"}
        with pytest.raises(ValueError, match="sample"):
            _verify(db, {}, records)
        records[0]["sources"].append({"id": "a", "ref": db.get("b").ref})
        with pytest.raises(ValueError, match="original ID"):
            _verify(db, db.metadata, records)
