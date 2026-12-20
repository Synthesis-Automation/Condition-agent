"""Reversible local groups preserve source-level outcomes, cautions and original IDs."""

from dataclasses import replace

import pytest

from chem_coworker.scientific_workspace import ScientificWorkspace
from chem_coworker.scientific_workspace.condition_reviews import ConditionReview
from tests.chem_coworker import test_workspace_condition_reviews as fixtures


indexes = fixtures.indexes
review_indexes = fixtures.review_indexes
workspace = fixtures.workspace


@pytest.fixture
def review(workspace: ScientificWorkspace) -> ConditionReview:
    query = workspace.conditions(fixtures.QUERY)
    return query.review(query.search())


def test_grouping_is_reversible_and_never_credits_an_unlinked_measurement(
    workspace: ScientificWorkspace, review: ConditionReview,
) -> None:
    before = len(workspace.store.events())
    groups = review.groups(lambda row: row.lead.recipe_id)
    group, = groups
    assert group.group_id == 1 and group.key == review.get(1).lead.recipe_id
    assert groups.get(1) is group.members and group.members == review
    assert groups.ungrouped() == review.select([])
    assert all(group.members.get(row.row_id) is row for row in review)
    stats = group.fields()
    assert stats["n"] == 4 and stats["refs"] == 3
    assert stats["review_ids"] == (1, 2, 3, 4)
    assert stats["measured"] == 2 and stats["unverified"] == stats["unreported"] == 1
    assert stats["adverse"] == 1 and stats["blocked"] == 2
    assert {row.lead.observation_id for row in review.select(stats["measured_ids"])} == {"obs-1", "obs-4"}
    assert [row.lead.observation_id for row in review.select(stats["unreported_ids"])] == ["obs-2"]
    assert [row.lead.observation_id for row in review.select(stats["adverse_ids"])] == ["obs-1"]
    assert groups.preview().splitlines()[1] == "group_id | key | n | refs | review_ids | flags"
    text = groups.preview(columns=["key"])
    for label in ("group_id", "refs", "review_ids", "1, 2, 3 +1", "blocked=2", "adverse=1",
                  "measured=2", "zero=1", "unreported=1", "unverified=1", "uncertain="):
        assert label in text
    assert "recipe" not in repr(groups)
    assert len(workspace.store.events()) == before


def test_filtered_review_keeps_holes_and_each_none_is_a_separate_group(review: ConditionReview) -> None:
    filtered = review.filter(lambda row: row.row_id != 2)
    groups = filtered.groups(lambda row: 0 if row.row_id == 3 else None)
    assert len(groups) == 3 and groups.ungrouped_count == 2
    assert [g.key for g in groups] == [None, 0, None]
    assert [g.group_id for g in groups] == [1, 2, 3]
    assert groups.get(2).get(3) is review.get(3)
    assert groups.get(3).get(4) is review.get(4)
    assert groups.ungrouped() == review.select([1, 4])
    reordered = filtered.select([4, 3, 1]).groups(lambda row: 0 if row.row_id == 3 else None)
    assert reordered.ungrouped() == review.select([4, 1])
    assert reordered.ungrouped().get(4) is review.get(4)
    page = groups.preview(limit=1, offset=1)
    assert "ungrouped=2" in page and "2-2 of 3" in page
    for invalid in (0, True, 4):
        with pytest.raises(ValueError):
            groups.get(invalid)
    with pytest.raises(ValueError):
        groups.preview(columns=["unrecognized"])
    empty = review.filter(lambda _: False).groups(lambda row: row.lead.recipe_id)
    assert not empty and "0 of 0" in empty.preview()
    assert empty.ungrouped() == review.select([])


def test_trace_source_repetition_conflict_and_screen_uncertainty_remain_visible(
    review: ConditionReview,
) -> None:
    zero = next(row for row in review if row.lead.observation_id == "obs-1")
    other = next(row for row in review if row.lead.observation_id == "obs-2")
    reference = zero.observation.reference_id
    trace = replace(other.observation.report, outcome_status="trace", reference_id=reference)
    uncertain = replace(
        other, observation=replace(other.observation, report=trace, reference_id=reference),
        lead=replace(other.lead, outcome="trace", reference_id=reference, excluded_by_low_yield=True),
        compatibility={"status": "no_known_conflict", "coverage": {"capability_status": "not_covered"}},
    )
    conflict = replace(zero, compatibility={"status": "conflict", "hard_conflicts": ["TEST"]})
    selected = replace(review, candidate_truncated=True, rows=(uncertain, conflict))
    groups = selected.groups(lambda row: ("same", row.lead.reference_id))
    group, = groups
    fields = group.fields()
    assert fields["refs"] == 1
    assert fields["unreported_ids"] == ()
    assert fields["measured_ids"] == (zero.row_id,)
    assert fields["adverse_ids"] == (other.row_id, zero.row_id)
    assert groups.get(1).rows == (uncertain, conflict)
    text = groups.preview(columns=["measured_ids", "unreported_ids", "adverse_ids"])
    for label in ("search capped", "trace=1", "measured=1", "conflict=1", "uncertain=1"):
        assert label in text
    assert f"| {zero.row_id} | - | {other.row_id}, {zero.row_id} |" in text


def test_outcome_id_samples_preserve_selection_order_and_all_flags(review: ConditionReview) -> None:
    zero = next(row for row in review if row.lead.observation_id == "obs-1")
    unknown = next(row for row in review if row.lead.observation_id == "obs-2")
    missing = next(row for row in review if row.observation is None)
    conflict = replace(zero, compatibility={"status": "conflict"})
    # One indexed exclusion has no attached source measurement.
    missing = replace(missing, row_id=21, lead=replace(missing.lead, excluded_by_low_yield=True))
    measured_ids, unreported_ids = (19, 12, 8, 4), (13, 9, 7, 6, 3)
    selected = replace(review, rows=(
        missing, *(replace(conflict, row_id=i) for i in measured_ids),
        *(replace(unknown, row_id=i) for i in unreported_ids),
    ))
    groups = selected.groups(lambda _: "all")
    group, = groups
    stats = group.fields()
    assert stats["measured_ids"] == measured_ids
    assert stats["unreported_ids"] == unreported_ids
    assert stats["adverse_ids"] == (21, *measured_ids)
    for name in ("measured", "unreported", "adverse"):
        assert len(stats[f"{name}_ids"]) == stats[name]
    text = groups.preview(columns=["measured_ids", "unreported_ids", "adverse_ids"])
    assert "| 19, 12, 8 +1 | 13, 9, 7 +2 | 21, 19, 12 +2 |" in text
    for label in ("unverified=1", "blocked=1", "conflict=4", "uncertain="):
        assert label in text
