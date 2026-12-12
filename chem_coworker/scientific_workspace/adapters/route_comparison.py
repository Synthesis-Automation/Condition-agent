"""Compare the evidence recorded for individual steps without regrading chemistry."""

from __future__ import annotations

from collections import Counter
from typing import Any


def input_summary(reference: str, review: dict[str, Any]) -> dict[str, Any]:
    """Distinguish local list membership from other terminal decisions and availability."""
    leaves = review["leaves"]
    assessments = [leaf["starting_material_assessment"] for leaf in leaves]
    return {
        "artifact_ref": reference,
        "leaf_count": len(leaves),
        "local_list_count": sum(a.get("stop_reason") == "local_stock_list" for a in assessments),
        "status_counts": dict(Counter(a.get("status", "unknown") for a in assessments)),
        "unsearched_count": sum(leaf.get("source_search_status") != "searched" for leaf in leaves),
    }


def _example(match: dict[str, Any] | None) -> dict[str, Any] | None:
    if match is None:
        return None
    return {key: match[key] for key in (
        "observation_id", "reaction_id", "reference_id", "source_group_id", "reaction_smiles",
        "source_yield_pct", "yield_measurement_bases", "yield_attribution",
        "outcome", "contributes_to_support", "level", "differences", "context", "missing_source_fields",
    ) if key in match}


def _step_evidence(review: dict[str, Any]) -> dict[str, Any]:
    p = review.get("precedent", {})
    counts = p.get("support_counts", {})
    exact = review.get("exact_experiments", {})
    nearest = p.get("closest_match")
    supporting = p.get("closest_supporting_match")
    if not supporting and nearest and nearest.get("contributes_to_support"):
        supporting = nearest
    return {
        "step_id": review["step_id"],
        "structural_status": review.get("structural_status"),
        "status": p.get("status", "not_assessed"),
        "grade": p.get("grade"), "evidence_rank": p.get("evidence_rank"),
        "measured_evidence_status": p.get("measured_evidence_status"),
        "source_groups": counts.get("supporting_source_group_count"),
        "at_or_above_threshold": counts.get("at_or_above_threshold_yield_count"),
        "exact_status": exact.get("status", "not_assessed"),
        "exact_observations": exact.get("records", []),
        "exact_lookup_complete": exact.get("lookup_complete"),
        "candidate_truncated": p.get("candidate_truncated"),
        "stereo_transfer_unverified": "ANALOGUE_STEREOCHEMICAL_TRANSFER_UNVERIFIED" in p.get("warnings", []),
        "closest_match": _example(nearest),
        "closest_supporting_match": _example(supporting),
        "closest_adverse_match": _example(p.get("closest_adverse_match")),
        "has_adverse": bool(p.get("closest_adverse_match") or any(
            counts.get(k) for k in ("low_yield_count", "zero_yield_count", "trace_count")
        )),
        "alerts": review.get("compatibility", {}).get("alerts", []),
        "recipe_conflicts": review.get("recipe_conflicts", []),
        "recipe_status": review.get("recipe_status", "not_assessed"),
    }


def comparison_evidence(record: dict[str, Any], inventory: dict[str, Any]) -> dict[str, Any]:
    """Project separate structural, outcome, and coverage axes for one assessed route.

    A source group can qualify without any measured yield. Never infer a
    numeric result from its presence or a missing measurement from its absence.
    """
    ids = [row["external_step_id"] for row in record["assessment"]["step_assessments"]]
    reviews = record.get("step_reviews", [])
    if len(set(ids)) != len(ids) or Counter(ids) != Counter(row["step_id"] for row in reviews):
        return {"status": "incomplete_or_ambiguous_reviews", "steps": [], "summary": {}}
    steps = [_step_evidence(row) for row in reviews]
    key = {c["step_id"] for c in inventory["key_constructions"]}
    graded = [row["evidence_rank"] for row in steps if row["evidence_rank"] is not None]
    lowest = min(graded, default=None)
    summary = {
        "graded_count": len(graded),
        "lowest_assessed_step_ids": [s["step_id"] for s in steps
                                     if lowest is not None and s["evidence_rank"] == lowest],
        "ungraded_step_ids": [s["step_id"] for s in steps if s["evidence_rank"] is None],
        "operator_example_step_ids": [s["external_step_id"] for s in record["assessment"]["step_assessments"]
                                      if s["assessment"].get("precedent_matches")],
        "conflict_step_ids": [s["step_id"] for s in steps if s["recipe_conflicts"]
                              or s["structural_status"] in {"invalid", "rejected_by_compatibility"}],
        "alert_step_ids": [s["step_id"] for s in steps if s["alerts"]],
        "exact_observation_step_ids": [s["step_id"] for s in steps if s["exact_observations"]],
        "supported_step_ids": [s["step_id"] for s in steps if s["source_groups"]],
        "measured_at_threshold_step_ids": [s["step_id"] for s in steps if s["at_or_above_threshold"]],
        "adverse_step_ids": [s["step_id"] for s in steps if s["has_adverse"]],
        "capped_step_ids": [s["step_id"] for s in steps if s["candidate_truncated"]],
        "stereo_gap_step_ids": [s["step_id"] for s in steps if s["stereo_transfer_unverified"]],
        "construction_review_step_ids": [s["step_id"] for s in steps if s["step_id"] in key and (
            not s["source_groups"] or s["alerts"] or s["has_adverse"] or s["recipe_conflicts"]
            or s["candidate_truncated"] or not s["at_or_above_threshold"]
        )],
    }
    return {"status": "recorded", "summary": summary, "steps": steps}
