"""Verify exact observation links and check each intact recipe on one target."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import asdict
from functools import lru_cache
from math import isclose
from typing import Any

from condition_registry import CONDITION_RECIPE_COMPONENT_BUCKETS
from reactive_taxonomy import featurize_reaction

from .conversion.outcomes import TargetYield
from .protocols import missing_operating_fields
from .reaction_precedent_support import ReactionPrecedentEvidence
from .recipe_assessment import _assess_analyzed_recipe
from .reported_experiments import experiment_query
from .step_plausibility import _classify_outcome, load_step_plausibility_policy


_IDS = ("observation_id", "reaction_id", "reference_id")


def _outcome_agrees(lead: dict, report: dict, threshold: float) -> bool:
    """Compare the assay on the reported product, keeping zero, trace and absence distinct."""
    status = report.get("outcome_status")
    measured = report.get("yield_pct")
    indexed = lead.get("yield_pct")
    if status == "measured":
        if not (
            type(measured) in (float, int) and type(indexed) in (float, int)
            and 0 <= measured <= 100 and 0 <= indexed <= 100
            and isclose(measured, indexed, rel_tol=1e-6)
        ):
            return False
    elif status not in {"trace", "unreported", "unusable"} or measured is not None or indexed is not None:
        return False
    # Older indexes need not carry an assay basis. Never fill it from a different run.
    indexed_bases = set(lead.get("yield_measurement_bases") or ())
    reported_bases = set(report.get("measurement_bases") or ())
    if indexed_bases and reported_bases and indexed_bases != reported_bases:
        return False
    source = ReactionPrecedentEvidence(
        reaction_id=lead["reaction_id"], reference_id=lead["reference_id"],
        observation_id=lead["observation_id"], reaction_smiles=report["reaction_smiles"],
        level=lead["level"], differences=tuple(lead.get("differences") or ()),
        warnings=tuple(report.get("warnings") or ()), source="reported_observation",
        yield_pct=measured, outcome_status=TargetYield(status, measured).outcome_status,
    )
    return _classify_outcome(source, threshold) == lead.get("outcome")


def _recipe_shape_valid(recipe: dict) -> bool:
    """Reject malformed component containers before handing them to the normal rules."""
    for key in (*CONDITION_RECIPE_COMPONENT_BUCKETS, "stages"):
        entries = recipe.get(key, ())
        if not isinstance(entries, (tuple, list)) or any(not isinstance(c, dict) for c in entries):
            return False
    return True


def review_condition_leads(
    reaction_smiles: str, leads: list[dict], records: list[dict],
) -> list[dict]:
    """Check leads in order against exact, previously hydrated source observations.

    Link status concerns source attribution only. Compatibility concerns the submitted
    target. Neither implies structural transfer, a favorable outcome or a ranking.
    """
    if not leads:
        return []
    analysis = featurize_reaction(reaction_smiles)
    threshold = load_step_plausibility_policy().low_yield_below_pct
    by_id: dict[str, list[dict]] = defaultdict(list)
    for row in records:
        if row.get("observation_id"):
            by_id[row["observation_id"]].append(row)
    query = lru_cache(maxsize=None)(experiment_query)

    def review(lead: dict) -> dict[str, Any]:
        warnings = list(lead.get("warnings") or ())
        result = {
            **{key: lead.get(key) for key in (*_IDS, "recipe_id")},
            "catalog_id": None, "compatibility": None,
            "reported_outcome_status": None, "reported_yield_pct": None,
            "reported_measurement_bases": (), "missing_operating_fields": (),
        }

        def finish(status: str, *issues: str) -> dict[str, Any]:
            return {
                **result, "link_status": status, "source_transfer_blocked": status != "linked",
                "warnings": tuple(dict.fromkeys((*warnings, *issues))),
            }

        identity = lead.get("observation_id")
        if not isinstance(identity, str) or not identity.strip():
            return finish("missing_observation_id", "OBSERVATION_ID_UNAVAILABLE")
        matches = by_id.get(identity, ())
        if not matches:
            return finish("missing_observation", "INDEXED_OBSERVATION_MISSING_FROM_CATALOG")
        if len(matches) != 1:
            return finish("ambiguous_observation", "AMBIGUOUS_CATALOG_OBSERVATION_ID")
        row, = matches
        result["catalog_id"] = row.get("catalog_id")
        warnings.extend(row.get("warnings") or ())
        report = row.get("reported")
        if not isinstance(report, dict):
            return finish("unverified_report", "EXACT_SOURCE_MATERIALS_UNVERIFIED")
        warnings.extend(report.get("warnings") or ())
        for key in _IDS:
            values = [item.get(key) for item in (lead, row, report)]
            if not all(isinstance(v, str) and v.strip() for v in values):
                return finish("missing_identity", f"SOURCE_{key.upper()}_UNAVAILABLE")
            if len(set(values)) != 1:
                return finish("identity_conflict", f"SOURCE_{key.upper()}_MISMATCH")
        if "CONFLICTING_REFERENCE_IDENTITY" in warnings:
            return finish("identity_conflict")
        # Compare directed material multisets. Atom numbering, serialization and
        # reagent fields may differ, but stereo, charge and multiplicity must agree.
        try:
            graphs = [query(item.get("reaction_smiles")) for item in (lead, row, report)]
        except ValueError:
            return finish("unverified_report", "EXACT_SOURCE_MATERIALS_UNVERIFIED")
        for graph in graphs:
            warnings.extend(graph.warnings)
        if len({g.materials for g in graphs}) != 1:
            return finish("identity_conflict", "SOURCE_MATERIALS_MISMATCH")
        recipe = row.get("resolved_recipe")
        if recipe is not None and not isinstance(recipe, dict):
            return finish("invalid_recipe", "SOURCE_RECIPE_UNINTERPRETABLE")
        recipe_ids = (lead.get("recipe_id"), row.get("recipe_id"), (recipe or {}).get("recipe_id"))
        if len({value for value in recipe_ids if value}) > 1:
            return finish("identity_conflict", "SOURCE_RECIPE_ID_MISMATCH")
        result.update(
            reported_outcome_status=report.get("outcome_status"),
            reported_yield_pct=report.get("yield_pct"),
            reported_measurement_bases=tuple(report.get("measurement_bases") or ()),
        )
        if (
            row.get("source_transfer_blocked") is not False
            or report.get("source_transfer_blocked") or lead.get("source_transfer_blocked")
            or "SUPPLIED_MAPPING_CONFLICT" in warnings
        ):
            return finish("source_blocked", "SOURCE_EVIDENCE_REQUIRES_REVIEW")
        if not _outcome_agrees(lead, report, threshold):
            return finish("outcome_conflict", "SOURCE_OUTCOME_MISMATCH")
        if not recipe:
            return finish("missing_recipe", "SOURCE_RECIPE_UNAVAILABLE")
        if not _recipe_shape_valid(recipe):
            return finish("invalid_recipe", "SOURCE_RECIPE_UNINTERPRETABLE")
        if not all(recipe_ids):
            return finish("missing_identity", "SOURCE_RECIPE_ID_UNAVAILABLE")
        result["missing_operating_fields"] = missing_operating_fields(recipe)
        if recipe.get("stages"):
            warnings.append("STAGES_RECORDED_NOT_EVALUATED")
        try:
            assessment = _assess_analyzed_recipe(analysis, recipe)
        except (TypeError, ValueError, OverflowError):
            return finish("invalid_recipe", "SOURCE_RECIPE_UNINTERPRETABLE")
        result["compatibility"] = asdict(assessment)
        return finish("linked")

    return [review(lead) for lead in leads]
