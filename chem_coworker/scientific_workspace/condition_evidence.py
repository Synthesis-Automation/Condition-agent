"""Compact source evidence for exact, ordered rows of a recorded condition review."""

from __future__ import annotations

from typing import Any

from condition_recommender.reported_experiments import ReportedExperiment

from .condition_reviews import ConditionReview, ReviewedLead


def _citation(report: ReportedExperiment | None) -> dict[str, Any]:
    reference = report.reference if report else {}
    locator = report.source_locator if report else {}
    citation = reference.get("raw_reference") or None
    doi, patent = reference.get("doi"), reference.get("patent_number")
    if report is None:
        status = "unverified"
    elif "AMBIGUOUS_PUBLICATION_IDENTIFIER" in report.warnings:
        status = "ambiguous"
    elif citation or doi or patent or report.source_url or reference.get("normalized_citation"):
        status = "recorded"
    else:
        status = "missing"
    return {
        "literature_status": status, "citation": citation,
        "doi": doi, "patent_number": patent, "source_url": report.source_url if report else None,
        **({"normalized_citation": reference["normalized_citation"]}
           if not citation and reference.get("normalized_citation") else {}),
        "source_locator": {k: v for k, v in locator.items()
                           if k not in {"source_path", "source_file", "source_file_sha256"}},
    }


def _conditions(report: ReportedExperiment | None) -> dict[str, Any]:
    # All ingredient arrays use occurrence order. Registry buckets have a different order.
    components = report.components if report else ()
    stages = report.stages if report else ()
    return {
        "ingredients": [c.name for c in components],
        "name_bases": [c.name_basis for c in components],
        "raw_identifiers": [c.raw_identifier for c in components],
        "identifier_types": [c.identifier_type for c in components],
        "ingredient_stages": [c.stage_index for c in components],
        "ingredient_amounts": [[c.amount, c.amount_unit] for c in components],
        "declared_absences": list(report.declared_absences) if report else [],
        "declared_stage_count": report.declared_stage_count if report else None,
        "stages": [{k: v for k, v in stage.items() if k != "source_text" and v is not None}
                   for stage in stages],
        "unassigned_conditions": dict(report.unassigned_conditions) if report else {},
        "procedure_available": bool(report and report.procedure_text),
    }


def _record(row: ReviewedLead) -> dict[str, Any]:
    lead = row.lead
    # The saved review already checked directed graphs, IDs and outcome attribution.
    # A target conflict or source block does not erase the original experiment.
    attached = row.link_status in {"linked", "source_blocked", "missing_recipe", "invalid_recipe"}
    obs = row.observation if attached else None
    report = obs.report if obs else None
    check = row.compatibility or {}
    coverage = check.get("coverage") or {}
    blocked = bool(
        row.link_status != "linked" or row.source_transfer_blocked or not obs or not report
        or obs.source_transfer_blocked or report.source_transfer_blocked
    )
    conflict = row.screen == "conflict" or bool(check.get("hard_conflicts"))
    return {
        "row_id": row.row_id, "observation_id": lead.observation_id, "reference_id": lead.reference_id,
        "reaction_id": lead.reaction_id, "reaction_smiles": lead.reaction_smiles, "recipe_id": lead.recipe_id,
        "link_status": row.link_status, "source_transfer_blocked": blocked, "target_conflict": conflict,
        "condition_status": obs.condition_status if obs else None,
        "admission_tier": obs.admission_tier if obs else None,
        **_citation(report), **_conditions(report),
        "outcome_status": report.outcome_status if report else "unverified",
        "yield_pct": report.yield_pct if report and report.outcome_status == "measured" else None,
        "measurement_bases": list(report.measurement_bases) if report else [],
        "yield_attribution": lead.yield_attribution, "excluded_by_low_yield": lead.excluded_by_low_yield,
        "level": lead.level, "context": lead.status, "reverse_context": lead.reverse_status,
        "structurally_comparable": lead.structurally_comparable,
        "minimum_partner_similarity": lead.minimum_partner_similarity,
        "covered": [r.key for r in lead.covered], "missing": [r.key for r in lead.missing],
        "unresolved": [r.key for r in lead.unresolved], "source_only": list(lead.source_only),
        "source_unresolved": list(lead.source_unresolved), "differences": list(lead.differences),
        "compatibility": row.screen, "capability_coverage": coverage.get("capability_status"),
        "coverage_limits": list(coverage.get("limitations", ())),
        "hard_conflicts": list(check.get("hard_conflicts", ())),
        "penalty_ids": list(check.get("penalty_ids", ())),
        "unresolved_requirements": list(check.get("unresolved_requirements", ())),
        "missing_operating_fields": list(row.missing_operating_fields),
        "missing_source_fields": list(report.missing_fields if report else lead.missing_source_fields),
        "warnings": list(dict.fromkeys((*row.warnings, *lead.warnings, *check.get("analysis_warnings", ())))),
    }


def evidence_packet(review: ConditionReview) -> dict[str, Any]:
    """Project a restored selection without ranking, combining recipes or inferring stage order."""
    summary = review.summary()
    return {
        "schema_version": "condition_evidence.v1",
        "review_ref": review.artifact_ref, "search_ref": review.search_ref,
        "candidate_truncated": review.candidate_truncated, "query": summary["reaction_smiles"],
        "warnings": list(summary["warnings"]), "experimental_feasibility": "not_established",
        "target_limits": (
            "Ingredients and outcomes describe individual source reports, including blocked records. "
            "Compatibility screens the target against available rules. No transfer or target yield is established."
        ),
        "records": [_record(row) for row in review],
    }
