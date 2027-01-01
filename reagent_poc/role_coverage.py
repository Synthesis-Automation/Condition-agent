"""Audit the registry's role choices for resolved, graph-bearing source claims.

The field is a hint. It cannot change a material ID or prove a function in a
specific experiment. Keep these diagnostics separate from the curation queue.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import asdict

from condition_registry.contextual_roles import (
    load_role_resolution_rules,
    resolve_contextual_component,
)
from condition_registry.loader import load_role_definitions

from .pipeline import digest

_NEUTRAL_FIELD = "reported_input"
ROLE_OUTCOMES = ("sole_supported", "selected_by_hint", "ambiguous", "conflicting")


def _decision(group: dict) -> dict:
    """Keep the exact workbench assignment, even for a source-scoped spelling."""
    sid = group["substance_id"]
    hint = group["field"].strip().casefold().replace(" ", "_")
    result = resolve_contextual_component(
        sid, identifier_type="substance_id",
        source_field=_NEUTRAL_FIELD, source_role_hint=hint,
    )
    if (
        result.identity_status != "resolved" or result.substance_id != sid
        or {r.role_id for r in result.roles} != set(group["roles"])
        or result.role_status not in {"assigned", "ambiguous", "conflicting"}
    ):
        raise ValueError(f"Role evidence differs from the material group {group['group_id']}")
    outcome = result.role_status
    if outcome == "assigned":
        outcome = "sole_supported" if len(result.roles) == 1 else "selected_by_hint"
    return {
        **{k: group[k] for k in (
            "group_id", "workbench_id", "scope", "corpus", "field", "identifiers",
            "examples", "uses", "parents", "substance_id", "name",
        )},
        "hint": hint, "status": outcome, "primary_role": result.primary_role,
        "primary_confidence": result.primary_role_confidence,
        "possible_roles": [
            {**asdict(r), "evidence": list(r.evidence)} for r in result.roles
        ],
        "warnings": list(result.warnings),
    }


def _counts(groups: list[dict], statuses: dict[str, str]) -> dict:
    keys = ("eligible", "complete", "assigned", *ROLE_OUTCOMES)
    counts = {unit: dict.fromkeys(keys, 0) for unit in ("groups", "uses")}
    for group in groups:
        for unit, weight in (("groups", 1), ("uses", group["uses"])):
            tally = counts[unit]
            tally["eligible"] += weight
            if not group["gap"]:
                status = statuses[group["group_id"]]
                tally["complete"] += weight
                tally[status] += weight
                if status in {"sole_supported", "selected_by_hint"}:
                    tally["assigned"] += weight
    return counts


def build_role_coverage(groups: list[dict]) -> dict:
    """Partition passing uses across all eligible fields, including rare claims."""
    rules = load_role_resolution_rules()
    vocab = load_role_definitions()
    if rules["source_role_preferences"].get(_NEUTRAL_FIELD):
        raise ValueError("The role audit requires a neutral source field")
    by_field = defaultdict(list)
    decisions = []
    for group in groups:
        by_field[group["scope"], group["corpus"], group["field"]].append(group)
        if not group["gap"]:
            decisions.append(_decision(group))
    statuses = {d["group_id"]: d["status"] for d in decisions}
    return {
        "schema_version": "reagent_role_coverage.v1",
        "definition_id": rules["definition_id"],
        "vocabulary_id": vocab["definition_id"],
        "definitions_sha256": digest([rules, vocab]),
        "source_field": _NEUTRAL_FIELD,
        "all": _counts(groups, statuses),
        "fields": [
            {"scope": scope, "corpus": corpus, "field": name, **_counts(rows, statuses)}
            for (scope, corpus, name), rows in sorted(by_field.items())
        ],
        "decisions": sorted(decisions, key=lambda d: (-d["uses"], d["group_id"])),
    }
