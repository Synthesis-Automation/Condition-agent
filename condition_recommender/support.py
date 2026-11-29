"""Independent evidence-unit accounting for generic precedents."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import json
from math import isfinite
from pathlib import Path
from typing import Any, Iterable

from .models import RetrievalLevelTrace
from .generic_indexing import GenericIndexedReaction
from .weak_label_indexing import WeakLabelIndexedObservation


@dataclass(frozen=True)
class EvidenceSupport:
    """Support counts that distinguish correlated rows from replication."""

    observation_count: int
    reaction_count: int
    condition_series_count: int
    reference_count: int
    dataset_count: int
    independent_count: int
    mapping_equivalence_count: int
    mapping_equivalence_row_count: int
    mapping_deduplicated_independent_count: int


_RULES_PATH = (
    Path(__file__).with_name("definitions") / "evidence_support.v1.json"
)


@lru_cache(maxsize=1)
def load_evidence_support_rules() -> dict[str, Any]:
    """Load the deterministic independent-support identity policy."""
    with _RULES_PATH.open("r", encoding="utf-8") as handle:
        rules = dict(json.load(handle))
    if str(rules.get("schema_version") or "") != "1.0":
        raise ValueError("unsupported evidence-support schema")
    if str(rules.get("definition_id") or "") != "evidence_support.v1":
        raise ValueError("unexpected evidence-support definition ID")
    if tuple(rules.get("independence_priority") or ()) != (
        "reference_id",
        "reaction_core.mapping_equivalence_key",
        "canonical_reaction_id",
        "observation_id",
        "reaction_id",
    ):
        raise ValueError("evidence-support independence priority is invalid")
    if rules.get("preserve_all_observations") is not True:
        raise ValueError("evidence-support policy must preserve observations")
    if rules.get("mapping_equivalence_applies_without_reference") is not True:
        raise ValueError("mapping equivalence must deduplicate unreferenced rows")
    if rules.get("zero_yield_policy") != "historical_outcome_only":
        raise ValueError("unsupported zero-yield evidence policy")
    if rules.get("positive_recipe_support") != "measured_positive_target_yield":
        raise ValueError("unsupported positive recipe support policy")
    return rules


def mapping_equivalence_key(row: GenericIndexedReaction) -> str:
    """Return a validated map-number-independent core key when available."""
    value = str(row.reaction_core.get("mapping_equivalence_key") or "")
    return value if value.startswith("RME1:") else ""


def _legacy_evidence_unit(row: GenericIndexedReaction) -> str:
    if row.reference_id:
        return f"reference:{row.reference_id}"
    return "reaction:" + (
        row.canonical_reaction_id or row.observation_id or row.reaction_id
    )


def evidence_unit(row: GenericIndexedReaction) -> str:
    """Use publication identity, then mapping-equivalent reaction identity."""
    load_evidence_support_rules()
    if row.reference_id:
        return f"reference:{row.reference_id}"
    equivalence = mapping_equivalence_key(row)
    if equivalence:
        return f"mapping_equivalence:{equivalence}"
    return "reaction:" + (
        row.canonical_reaction_id or row.observation_id or row.reaction_id
    )


def supports_condition_recipe(row: GenericIndexedReaction | WeakLabelIndexedObservation) -> bool:
    """A positive usable target yield contributes a vote for the observed recipe."""
    return condition_outcome_kind(row) == "positive_yield"


def condition_outcome_kind(row: GenericIndexedReaction | WeakLabelIndexedObservation) -> str:
    """Classify reported use separately from measured target outcomes."""
    status = getattr(row, "outcome_status", "usable")
    if status in {"invalid", "conflicting", "ambiguous", "unverified"}:
        return "unusable"
    if status == "reported_trace":
        return "trace"
    if row.yield_pct is None:
        return "reported_use"
    value = row.yield_pct
    if (status not in {"usable", ""} or type(value) not in (int, float)
            or not isfinite(value) or not 0 <= value <= 100):
        return "unusable"
    return "positive_yield" if value > 0 else "zero_yield"


def outcome_abstention(rows: Iterable[GenericIndexedReaction]) -> str:
    """Explain a nonempty compatible pool with no measured positive target outcomes."""
    kinds = {condition_outcome_kind(row) for row in rows}
    if kinds == {"zero_yield"}:
        return "only_zero_yield_outcomes"
    return "no_measured_positive_yield"


def outcome_abstention_level(traces: Iterable[RetrievalLevelTrace], default: str) -> str:
    """Combine tier abstentions without describing a mixed pool as entirely failed."""
    statuses = {item.status for item in traces}
    if "no_measured_positive_yield" in statuses:
        return "no_measured_positive_yield"
    if "only_zero_yield_outcomes" in statuses:
        return "only_zero_yield_outcomes"
    return default


def outcome_abstention_error(level: str) -> str | None:
    """Return the error code for an outcome-limited retrieval result."""
    return {
        "only_zero_yield_outcomes": "ONLY_ZERO_YIELD_CONDITION_OUTCOMES",
        "no_measured_positive_yield": "NO_MEASURED_POSITIVE_CONDITION_OUTCOME",
    }.get(level)


def summarize_recipe_support(rows: Iterable[GenericIndexedReaction]) -> EvidenceSupport:
    """Count independent support without turning failed trials into votes."""
    return summarize_evidence_support(row for row in rows if supports_condition_recipe(row))


def summarize_evidence_support(
    rows: Iterable[GenericIndexedReaction],
) -> EvidenceSupport:
    """Count raw and independent support without treating scope rows as papers."""
    values = tuple(rows)
    reactions = {
        row.canonical_reaction_id or row.observation_id or row.reaction_id
        for row in values
    }
    series = {
        row.reference_condition_series_id
        for row in values
        if row.reference_condition_series_id
    }
    references = {row.reference_id for row in values if row.reference_id}
    datasets = {row.source_dataset for row in values if row.source_dataset}
    independent = {evidence_unit(row) for row in values}
    legacy_independent = {_legacy_evidence_unit(row) for row in values}
    mapping_rows = tuple(
        row for row in values if mapping_equivalence_key(row)
    )
    mapping_equivalences = {
        mapping_equivalence_key(row) for row in mapping_rows
    }
    return EvidenceSupport(
        observation_count=len(values),
        reaction_count=len(reactions),
        condition_series_count=len(series),
        reference_count=len(references),
        dataset_count=len(datasets),
        independent_count=len(independent),
        mapping_equivalence_count=len(mapping_equivalences),
        mapping_equivalence_row_count=len(mapping_rows),
        mapping_deduplicated_independent_count=max(
            0,
            len(legacy_independent) - len(independent),
        ),
    )


__all__ = [
    "EvidenceSupport",
    "evidence_unit",
    "load_evidence_support_rules",
    "mapping_equivalence_key",
    "summarize_evidence_support",
    "summarize_recipe_support",
    "supports_condition_recipe",
]
