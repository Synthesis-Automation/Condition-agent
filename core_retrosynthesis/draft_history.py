"""Project retained joins from each draft onto all occurrences of the chosen core."""

from __future__ import annotations

from dataclasses import replace
from typing import Any

from condition_recommender.route_distinctions import validate_draft_routes
from reactive_taxonomy.construction_sites import Bond, ConstructionSites, construction_sites
from reactive_taxonomy.route_joins import trace_route_joins

from .alternative_constructions import _Options, _Region, _json_options


def _project(
    route: dict[str, Any], region: _Region, sites: ConstructionSites, peripheral: set[Bond],
) -> tuple[dict[str, Any], _Options]:
    """Restore submitted atom order before intersecting a whole plan with each core."""
    trace = trace_route_joins(route["reactions"], region.canonical)
    steps = trace.to_dict()["steps"]
    warnings = list(trace.warnings)
    if trace.status == "invalid":
        warnings.append("INVALID_DRAFT")
        unresolved = list(range(1, len(route["reactions"]) + 1))
    else:
        if trace.target_smiles != region.canonical:
            raise ValueError("Inconsistent target coordinates in the draft trace")
        unresolved = [s.step for s in trace.steps if not s.resolved]

    projected: set[Bond] = set()
    comparable = False
    in_core = frozenset().union(*region.edges)
    for step in steps:
        for join in step["joins"]:
            # Project the set as a unit. The trace can certify a site set
            # while the pairing to individual product edges is ambiguous.
            for edge in join["target_bonds"]:
                i, j = edge
                edge[:] = sorted((region.original_order[i], region.original_order[j]))
                pair = tuple(edge)
                if pair in in_core:
                    projected.add(pair)
                    if (i, j) in sites.strategic and pair not in peripheral:
                        comparable = True
    # Repeated occurrences may overlap. Do not combine bonds from separate
    # copies of the same motif into an impossible construction on one copy.
    groups = tuple(sorted({
        tuple(sorted(projected.intersection(occurrence)))
        for occurrence in region.edges if not projected.isdisjoint(occurrence)
    }))
    if not comparable:
        warnings.append("NO_STRATEGIC_CORE_JOIN")
    return {
        "route_id": route["route_id"], "status": trace.status,
        "comparison_complete_in_model": comparable and not unresolved and bool(sites.symmetries),
        "unresolved_steps": unresolved, "core_joins": _json_options(groups),
        "steps": steps, "warnings": warnings, "trace_definition_version": trace.definition_version,
    }, groups


def project_draft_history(
    region: _Region, routes: list[dict[str, Any]], peripheral: set[Bond],
) -> tuple[_Region, dict[str, Any]]:
    """Retain every route's coverage while deduplicating only the search exclusions."""
    validate_draft_routes(routes, minimum=1)
    sites = construction_sites(region.canonical)
    records = []
    observed = set()
    for route in routes:
        record, groups = _project(route, region, sites, peripheral)
        records.append(record)
        observed.update(groups)
    warnings = []
    if not sites.symmetries:
        warnings.append("Target symmetry enumeration incomplete.")
    if any(s["status"] == "partial" for row in records for s in row["steps"]):
        warnings.append("Some retained joins depend on skeleton hypotheses. Check atom origins.")
    complete = all(row["comparison_complete_in_model"] for row in records)
    if not complete:
        warnings.append("Draft coverage is incomplete. Possible alternatives require review against all drafts.")
    return replace(region, known_routes=tuple(sorted(observed))), {
        "schema_version": "draft_history.v1", "definition_version": "draft_history_rules.v1",
        "comparison_complete_in_model": complete, "routes": records, "warnings": warnings,
        "coordinates": "Zero-based indices in the submitted target and each returned step product.",
    }
