"""Batch checks preserve individual observation links and canonical rule coverage."""

from copy import deepcopy
from dataclasses import asdict
from pathlib import Path

import pytest

from condition_recommender import assess_reaction_recipe, condition_lead_review as review
from condition_recommender.condition_exploration import find_condition_precedents
from condition_recommender.precedent_access import read_precedent_observations
from condition_recommender.processed_catalog import ProcessedCatalog
from tests.condition_recommender.test_reported_experiments import catalog
from tests.condition_recommender.test_shared_core_retrieval import QUERY, engine, record


TARGET = "BrCCc1ccc(C=O)cc1.N>>NCCc1ccc(C=O)cc1"


def _pair(oid: str = "obs-A") -> tuple[dict, dict]:
    ids = {"observation_id": oid, "reaction_id": "rx", "reference_id": "paper"}
    lead = {
        **ids, "reaction_smiles": "CCBr.N>>CCN", "recipe_id": "recipe",
        "level": "whole_reaction", "yield_pct": 0, "outcome": "zero_yield",
        "yield_measurement_bases": ("isolated",), "excluded_by_low_yield": True,
    }
    report = {
        **ids, "reaction_smiles": "N.BrCC>O>NCC", "source_transfer_blocked": False,
        "yield_pct": 0, "outcome_status": "measured", "measurement_bases": ("isolated",),
    }
    row = {
        **ids, "reaction_smiles": "N.BrCC>>NCC", "catalog_id": "catalog",
        "source_transfer_blocked": False, "reported": report, "recipe_id": "recipe",
        "resolved_recipe": {
            "recipe_id": "recipe", "stages": [{"stage_index": 1, "temperature_c": 0}],
            "oxidants": [{"identity_status": "resolved", "role_status": "assigned",
                          "primary_role": "oxidant", "roles": [{"role_id": "oxidant"}]}],
        },
    }
    return lead, row


def test_real_index_and_hydrated_catalog_preserve_the_intact_recipe(tmp_path: Path) -> None:
    source = record(1, QUERY)
    data = engine(tmp_path, [source], sqlite=True)
    leads = find_condition_precedents(QUERY, data.index, data.shared_core_index)["hits"]
    database = ProcessedCatalog(catalog(tmp_path, [source]))
    rows = read_precedent_observations([database], ["obs-1"])["records"]
    original = deepcopy(rows)
    result, = review.review_condition_leads(QUERY, leads, rows)
    assert rows == original and result["catalog_id"] == database.catalog_id
    assert result["link_status"] == "linked" and result["reported_yield_pct"] == 70
    assert result["compatibility"] == asdict(assess_reaction_recipe(QUERY, source["resolved_recipe"]))
    assert result["compatibility"]["coverage"]["condition_identity_status"] == "no_components"


def test_one_analysis_preserves_order_repeats_and_unfavorable_outcomes(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    lead, row = _pair()
    other, second = _pair("obs-B")
    other.update(recipe_id="other", outcome="unreported", yield_pct=None,
                 yield_measurement_bases=(), excluded_by_low_yield=False)
    second["reported"].update(outcome_status="unreported", yield_pct=None, measurement_bases=())
    second.update(recipe_id="other", resolved_recipe={
        "recipe_id": "other", "other_components": [{"identity_status": "unresolved"}],
    })
    calls = []
    featurize = review.featurize_reaction

    def observe(smiles: str):
        calls.append(smiles)
        return featurize(smiles)

    monkeypatch.setattr(review, "featurize_reaction", observe)
    inputs = [lead, other, lead], [second, row]
    original = deepcopy(inputs)
    first, unknown, repeated = review.review_condition_leads(TARGET, *inputs)
    assert inputs == original and calls == [TARGET]
    assert first == repeated and first["observation_id"] == "obs-A"
    assert first["link_status"] == "linked" and first["reported_yield_pct"] == 0
    assert first["reported_measurement_bases"] == ("isolated",)
    assert first["compatibility"] == asdict(assess_reaction_recipe(TARGET, row["resolved_recipe"]))
    assert first["compatibility"]["status"] == "conflict"
    assert first["compatibility"]["hard_conflicts"]
    assert "STAGES_RECORDED_NOT_EVALUATED" in first["warnings"]
    assert "stage 1 time_h" in first["missing_operating_fields"]
    assert unknown["observation_id"] == "obs-B" and unknown["reported_yield_pct"] is None
    assert unknown["compatibility"]["status"] == "unknown"
    assert unknown["compatibility"]["coverage"]["condition_identity_status"] == "unresolved"


def test_missing_and_duplicate_observation_ids_never_fall_back_to_reaction_ids() -> None:
    lead, row = _pair()
    leads = [{**lead, "observation_id": oid} for oid in (None, "missing", "obs-A")]
    results = review.review_condition_leads(TARGET, leads, [row, deepcopy(row)])
    assert [r["link_status"] for r in results] == [
        "missing_observation_id", "missing_observation", "ambiguous_observation",
    ]
    assert all(r["source_transfer_blocked"] and r["compatibility"] is None for r in results)


@pytest.mark.parametrize(("section", "changes", "expected"), [
    ("lead", {"reaction_id": "different"}, "identity_conflict"),
    ("row", {"reference_id": "other"}, "identity_conflict"),
    ("reported", {"observation_id": "swapped"}, "identity_conflict"),
    ("row", {"reference_id": ""}, "missing_identity"),
    ("lead", {"reaction_smiles": "CCN>>CCBr.N"}, "identity_conflict"),
    ("row", {"reaction_smiles": "N.N.CCBr>>CCN"}, "identity_conflict"),
    ("reported", {"reaction_smiles": "CCCl.N>>CCN"}, "identity_conflict"),
    ("reported", {"reaction_smiles": "CCBr.N>>"}, "unverified_report"),
    ("row", {"recipe_id": "other"}, "identity_conflict"),
    ("resolved_recipe", {"recipe_id": "other"}, "identity_conflict"),
    ("row", {"resolved_recipe": None}, "missing_recipe"),
    ("resolved_recipe", {"oxidants": "malformed"}, "invalid_recipe"),
    ("row", {"reported": None}, "unverified_report"),
    ("row", {"source_transfer_blocked": True}, "source_blocked"),
    ("reported", {"source_transfer_blocked": True}, "source_blocked"),
    ("lead", {"yield_pct": 80}, "outcome_conflict"),
    ("reported", {"measurement_bases": ["UV area"]}, "outcome_conflict"),
    ("reported", {"outcome_status": "trace", "yield_pct": None}, "outcome_conflict"),
])
def test_failed_links_stay_visible_and_block_recipe_checks(
    section: str, changes: dict, expected: str,
) -> None:
    lead, row = _pair()
    {"lead": lead, "row": row, **row}[section].update(changes)
    result, = review.review_condition_leads(TARGET, [lead], [row])
    assert result["link_status"] == expected
    assert result["source_transfer_blocked"] and result["warnings"]
    assert result["compatibility"] is None


def test_unresolved_target_still_returns_full_canonical_coverage() -> None:
    lead, row = _pair()
    result, = review.review_condition_leads("CC>>CCC", [lead], [row])
    assert result["link_status"] == "linked"
    assert result["compatibility"]["status"] == "unknown"
    assert result["compatibility"]["coverage"]["assessment_status"] == "not_assessed"
    assert not result["compatibility"]["hard_conflicts"]
