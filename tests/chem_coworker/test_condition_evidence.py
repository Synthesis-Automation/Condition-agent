"""Citation packets retain occurrence-level reports and independent target screens."""

import json
from dataclasses import replace

import pytest

from chem_coworker.scientific_workspace import ScientificWorkspace
from chem_coworker.scientific_workspace.condition_evidence import evidence_packet
from chem_coworker.scientific_workspace.condition_reviews import ConditionReview
from tests.chem_coworker import test_workspace_condition_reviews as fixtures


indexes = fixtures.indexes
review_indexes = fixtures.review_indexes
workspace = fixtures.workspace


@pytest.fixture
def review(workspace: ScientificWorkspace) -> ConditionReview:
    query = workspace.conditions(fixtures.QUERY)
    return query.resume_review(query.review(query.search()).artifact_ref)


def test_packet_retains_order_and_source_attribution(review: ConditionReview) -> None:
    rows = tuple(reversed(review.rows))
    data = evidence_packet(replace(review, rows=rows, candidate_truncated=True))
    assert json.loads(json.dumps(data, allow_nan=False)) == data
    assert data["schema_version"] == "condition_evidence.v1"
    assert data["review_ref"] == review.artifact_ref and data["search_ref"] == review.search_ref
    assert data["query"] == fixtures.QUERY and data["candidate_truncated"]
    assert data["experimental_feasibility"] == "not_established"
    assert [r["row_id"] for r in data["records"]] == [row.row_id for row in rows]
    zero, unknown, missing, blocked = sorted(data["records"], key=lambda r: r["observation_id"])
    assert zero["yield_pct"] == 0 and zero["excluded_by_low_yield"]
    assert zero["outcome_status"] == "measured" and "isolated" in zero["measurement_bases"]
    assert zero["source_locator"]["source_record_id"] == "obs-1"
    assert zero["raw_identifiers"] == ["CO"]
    assert unknown["outcome_status"] == "unreported" and unknown["yield_pct"] is None
    assert missing["link_status"] == "missing_observation" and missing["source_transfer_blocked"]
    assert missing["outcome_status"] == "unverified" and missing["yield_pct"] is None
    assert missing["literature_status"] == "unverified" and not missing["ingredients"]
    assert blocked["link_status"] == "source_blocked" and blocked["source_transfer_blocked"]
    assert blocked["raw_identifiers"] == ["CO"] and blocked["yield_pct"] == 45
    assert blocked["compatibility"] == "not_checked" and not blocked["target_conflict"]


def test_literal_occurrences_and_stage_evidence_survive_a_target_conflict(review: ConditionReview) -> None:
    row = next(r for r in review if r.lead.observation_id == "obs-1")
    report = row.observation.report
    first = replace(report.components[0], name="MeOH", stage_index=None, name_basis="source")
    citation = "Authors. Full citation " + "x" * 300 + " doi:10.5555/test."
    report = replace(
        report, reference={"raw_reference": citation, "doi": "10.5555/test"},
        source_url="https://doi.org/10.5555/test",
        components=(first, replace(first, stage_index=2, amount=3)), declared_stage_count=2,
        stages=({"stage_index": 1, "temperature_c": 0, "source_text": "private text"},
                {"stage_index": 2, "time_h": 0.5}),
        unassigned_conditions={"pressure_bar": 2}, procedure_text="private text",
    )
    row = replace(row, observation=replace(row.observation, report=report),
                  compatibility={"status": "conflict", "hard_conflicts": ["test_conflict"]})
    record, = evidence_packet(replace(review, rows=(row,)))["records"]
    assert record["target_conflict"] and record["hard_conflicts"] == ["test_conflict"]
    assert not record["source_transfer_blocked"]
    assert record["citation"] == citation and record["doi"] == "10.5555/test"
    assert record["source_url"] == report.source_url
    assert record["ingredients"] == ["MeOH", "MeOH"] and record["raw_identifiers"] == ["CO", "CO"]
    assert record["ingredient_stages"] == [None, 2] and record["ingredient_amounts"][1][0] == 3
    assert record["stages"] == [{"stage_index": 1, "temperature_c": 0}, {"stage_index": 2, "time_h": 0.5}]
    assert record["unassigned_conditions"] == {"pressure_bar": 2}
    assert record["procedure_available"] and "private text" not in json.dumps(record)


def test_unverified_links_cannot_borrow_a_report_or_indexed_yield(review: ConditionReview) -> None:
    row = next(r for r in review if r.lead.observation_id == "obs-1")
    report = replace(row.observation.report, source_url=None, reference={})
    row = replace(row, observation=replace(row.observation, report=report))
    valid, = evidence_packet(replace(review, rows=(row,)))["records"]
    assert valid["literature_status"] == "missing" and valid["citation"] is None
    assert valid["ingredients"] and valid["yield_pct"] == 0
    for status in ("outcome_conflict", "identity_conflict", "ambiguous_observation", "unverified_report"):
        conflict = replace(row, link_status=status, source_transfer_blocked=True, compatibility=None)
        record, = evidence_packet(replace(review, rows=(conflict,)))["records"]
        assert record["source_transfer_blocked"] and record["link_status"] == status
        assert record["ingredients"] == record["raw_identifiers"] == record["stages"] == []
        assert record["yield_pct"] is None and record["measurement_bases"] == []
        assert record["source_locator"] == {} and record["literature_status"] == "unverified"
