"""Bounded result projections preserving statuses, evidence and truncation metadata."""

from __future__ import annotations

from collections.abc import Callable, Mapping
from itertools import islice
from typing import Any

_COMMON = (
    "status", "valid", "error", "warnings", "schema_version", "review_status",
    "origin", "experimental_feasibility", "limitations", "ranking",
)

_COMPATIBILITY = (
    "status", "analysis_status", "compatible", "hard_conflicts",
    "unresolved_requirements", "checked_requirements", "evidence",
    "analysis_warnings", "penalty_ids", "schema_version",
    "coverage", "reaction_completeness",
)

_STEP = (
    "status", "strongest_evidence_tier", "actionable", "admission_eligible",
    "warnings", "canonical_target_smiles", "canonical_precursor_smiles",
    "assessment_id", "proposal_id", "ranking_influence",
)

_ROUTE = (
    "status", "actionable", "admission_eligible", "warnings", "route_id",
    "canonical_target_smiles", "unresolved_step_ids", "disconnected_step_ids",
    "leaf_smiles", "ranking_influence",
)

_RECOMMENDATION = (
    "rank", "recipe_id", "compatibility_status", "match_label", "match_level",
    "evidence_relation", "retrieval_level", "cautions", "compatibility_evidence",
    "match_details", "explanation", "support", "reference_support",
    "observation_support", "precedent_reaction_ids", "precedent_reference_ids",
    "historical_yield_pct",
)

_PRECEDENT = (
    "reaction_id", "reference_id", "observation_id", "source_uri", "source_url",
    "match_level", "match_label", "evidence_relation", "warnings", "status",
    "admission_status", "product_similarity", "precursor_similarity",
)

_MIGRATION_GEOMETRY = ("audit_id", "status", "summary", "alternative_product_smiles")


def material_preview(
    source: Mapping[str, Any], *, limit: int, view: _Projection | None = None,
) -> dict[str, Any]:
    """Keep identifier uncertainty and distinct stock sources visible in compact views."""
    projection = view or _Projection()
    identity = ("query", "kind", "status", "name", "smiles", "cas", "substance_id", "warnings")
    result = projection.pick(source, (*identity, "scope", "source_ref", "observation_id",
                                     "recipe_id", "source_transfer_blocked", "declared_absences",
                                     "returned_count", "availability_verified", "unpinned_indexes",
                                     "mode", "method", "matched_count", "scanned_count", "truncated"), "$.result")

    def check(row: Mapping[str, Any], path: str) -> dict[str, Any]:
        fields = projection.pick(row["identity"], identity, path + ".identity")
        projection.add_nested(fields, row, "component", ("name", "source_role", "stage_index"), path)
        stock = row["stock"]
        fields["stock_status"] = stock["status"]
        fields["reason"] = stock["reason"]
        fields["sources"] = {item["source"]: item["status"] for item in stock["sources"]}
        fields["supplier_in_stock"] = stock["supplier_in_stock"]
        return fields

    if "checks" in source:
        result["checks"] = projection.preview(source["checks"], "$.result.checks", check, limit=limit)
    for key in ("hits", "candidates"):
        projection.add_list(result, source, key, ("source", "source_kind", "name", "smiles", "canonical_smiles",
                                                  "cas", "material_id", "substance_id", "similarity"),
                            "$.result", limit=limit)
    for key in ("hits", "candidates", "checks"):
        if key in source:
            result[f"{key}_omitted"] = max(0, len(source[key]) - limit)
    return result


def precedent_preview(
    source: Mapping[str, Any], *, limit: int, view: _Projection | None = None,
) -> dict[str, Any]:
    """Keep observation identity, material conflicts, measurement basis and scope visible."""
    projection = view or _Projection()
    result = projection.pick(source, (
        "index_id", "scope", "match_scope", "search_side", "offset", "next_offset", "has_more",
        "truncated", "returned_count", "missing_observation_ids", "status", "reference_id",
        "evidence", "reason", "component_index", "atom_indices", "side", "observation_scope",
    ), "$.result")
    for key in ("before", "after"):
        projection.add_nested(result, source, key, ("order", "bond_index", "state_kind"), "$.result")

    def observation(row: Mapping[str, Any], path: str) -> dict[str, Any]:
        fields = projection.pick(row, (
            "observation_id", "reaction_id", "reference_id", "component_index", "matched_side",
            "condition_status", "recipe_id", "source_transfer_blocked", "warnings",
        ), path)
        if "reported" in row:
            report = row.get("reported") or {}
            fields["report_available"] = bool(report)
            fields["procedure_available"] = bool(report.get("procedure_text"))
            fields.update(projection.pick(report, ("outcome_status", "yield_pct", "measurement_bases"),
                                          f"{path}.reported"))
        return fields

    for key in ("records", "hits"):
        if key in source:
            result[key] = projection.preview(source[key], f"$.result.{key}", observation, limit=limit)
            result[f"{key}_omitted"] = max(0, len(source[key]) - limit)
    return result


def condition_review_preview(
    source: Mapping[str, Any], *, limit: int, view: _Projection | None = None,
) -> dict[str, Any]:
    """Show source checks and target rule coverage without counting a truncated preview."""
    projection = view or _Projection()
    result = projection.pick(source, (
        "source_ref", "scope", "candidate_count", "candidate_truncated", "pool_count", "reviewed_count",
        "link_counts", "outcome_counts", "compatibility_counts", "missing_observation_ids",
        "experimental_feasibility", "warnings",
    ), "$.result")

    def check(row: Mapping[str, Any], path: str) -> dict[str, Any]:
        fields = projection.pick(row, (
            "position", "observation_id", "reference_id", "recipe_id", "link_status",
            "source_transfer_blocked", "reported_outcome_status", "reported_yield_pct",
            "reported_measurement_bases", "missing_operating_fields", "warnings",
        ), path)
        assessment = row["compatibility"] or {}
        fields["compatibility"] = assessment.get("status", "not_checked")
        fields["capability_coverage"] = (assessment.get("coverage") or {}).get("capability_status")
        return fields

    checks = source.get("reviews", [])
    result["reviews"] = projection.preview(checks, "$.result.reviews", check, limit=limit)
    result["reviews_omitted"] = max(0, len(checks) - limit)
    return result


def condition_context_preview(
    source: Mapping[str, Any], *, limit: int, view: _Projection | None = None,
) -> dict[str, Any]:
    """Expose the decisive gaps, observation outcomes and bounds on the visited pool."""
    projection = view or _Projection()
    result = projection.pick(source, (
        "scope", "definition_version", "compatibility", "candidate_count", "candidate_limit",
        "candidate_truncated", "qualified_count", "returned_count", "required_keys",
    ), "$.result")

    def gaps(context: Mapping[str, Any], path: str) -> dict[str, Any]:
        fields = projection.pick(context, ("status", "reverse_status"), path)
        for key in ("missing", "unresolved", "source_only", "source_unresolved"):
            fields[f"{key}_count"] = len(context[key])
            fields[key] = projection.preview(context[key], f"{path}.{key}", limit=limit)
        return fields

    def observation(row: Mapping[str, Any], path: str) -> dict[str, Any]:
        fields = projection.pick(row, (
            "reaction_id", "observation_id", "reference_id", "level", "outcome",
            "yield_pct", "yield_attribution", "structurally_comparable", "missing_source_fields",
        ), path)
        fields["context"] = gaps(row["context"], f"{path}.context")
        return fields

    if "context" in source:
        result["context"] = gaps(source["context"], "$.result.context")
        missing = set(source["context"]["missing"])
        result["missing_requirement_indices"] = [
            i for i, feature in enumerate(source["requirements"]) if feature["key"] in missing
        ][:limit]
    if "hits" in source:
        result["hits"] = projection.preview(source["hits"], "$.result.hits", observation, limit=limit)
        result["hits_omitted"] = len(source["hits"]) - len(result["hits"])
    return result


def route_evidence_preview(source: Mapping[str, Any], *, limit: int) -> dict[str, Any]:
    """Keep adverse claims, uncertain lookups and missing pointers visible in a bounded summary."""
    groups = source.get("groups", [])
    entries = source.get("citations", [])
    adverse = [i for i, item in enumerate(entries) if item["assessment"] == "adverse"]
    concerns = [i for i, group in enumerate(groups) if
                group["adverse_indices"] or group["zero_or_trace"] or group["blocked_observations"]]
    mismatches = [i for i, group in enumerate(groups)
                  if any(p.get("construction_mismatch_indices") for p in group["positions"])]
    missing = [i for i, group in enumerate(groups) if any(p["pointer"] == "none" for p in group["positions"])]
    incomplete = [i for i, group in enumerate(groups) if group["incomplete_lookup"]]
    order = list(dict.fromkeys([*concerns, *mismatches, *incomplete, *missing, *range(len(groups))]))
    preview = []
    for i in order[:limit]:
        group = groups[i]
        preview.append({
            "group_path": ["result", "groups", i],
            "positions": [[p["route_id"], p["step"], p["pointer"]] for p in group["positions"][:4]],
            "position_count": len(group["positions"]), "citation_count": len(group["citation_indices"]),
            "citation_indices": group["citation_indices"][:4],
            "mixed_exact_claims": group["mixed_exact_claims"], "adverse_indices": group["adverse_indices"][:4],
            "zero_or_trace_count": len(group["zero_or_trace"]), "blocked_count": len(group["blocked_observations"]),
            "lookup_indices": group["lookup_indices"][:4],
        })
    return {
        "group_count": len(groups), "citation_count": len(entries), "lookup_count": len(source.get("lookups", [])),
        "unresolved_count": len(source.get("unresolved_positions", [])),
        "unmatched_count": len(source.get("unmatched", [])),
        "detached_count": len(source.get("detached_citation_indices", [])),
        "detached_lookup_count": len(source.get("detached_lookup_indices", [])),
        "unmatched_adverse_count": sum(e["citation"]["assessment"] == "adverse" for e in source.get("unmatched", [])),
        "adverse_count": len(adverse), "adverse_indices": adverse[:20],
        "review_group_indices": concerns, "incomplete_group_indices": incomplete, "missing_group_indices": missing,
        "construction_mismatch_group_indices": mismatches,
        "groups": preview, "groups_omitted": len(groups) - len(preview),
        "hint": "Inspect saved groups, citations, lookups and unmatched claims by original index. "
                "Each group previews up to four positions and locators. Missing evidence is neutral.",
    }


def reported_experiments_preview(
    source: Mapping[str, Any], *, limit: int, view: _Projection | None = None,
    locators_only: bool = False,
) -> dict[str, Any]:
    """Keep target assay exceptions visible even when the console pages source records."""
    projection = view or _Projection()
    result = {key: source[key] for key in (
        "schema_version", "status", "scope", "lookup_complete", "truncated",
        "candidates_examined", "query_warnings",
    ) if key in source}
    records = source.get("records", [])
    result["record_count"] = len(records)
    zeros = [i for i, r in enumerate(records) if r["outcome_status"] == "measured" and r["yield_pct"] == 0]
    traces = [i for i, r in enumerate(records) if r["outcome_status"] == "trace"]
    warned = [i for i, r in enumerate(records) if r.get("warnings")]
    result.update(zero_yield_indices=zeros, trace_indices=traces, warning_indices=warned)

    # Include examples of both outcomes and each warning before filling the
    # preview. All paths refer to the unmodified order of the saved records.
    by_warning: dict[str, int] = {}
    for i in warned:
        for warning in records[i]["warnings"]:
            by_warning.setdefault(warning, i)
    order = list(dict.fromkeys([*zeros[:1], *traces[:1], *by_warning.values(), *range(len(records))]))

    def row(index: int, _: str) -> dict[str, Any]:
        record = records[index]
        path = ["result", "records", index]
        item = {key: record[key] for key in (
            "observation_id", "reaction_id", "reference_id", "outcome_status",
            "yield_pct", "measurement_bases", "warnings",
        ) if key in record}
        item["record_index"] = index
        item["record_path"] = path
        if record.get("procedure_text"):
            item["procedure_path"] = [*path, "procedure_text"]
        if not locators_only:
            item["source_url"] = record.get("source_url")
            item["reference"] = projection.pick(record.get("reference", {}), (
                "doi", "patent_number", "raw_reference",
            ), f"$.result.records[{index}].reference")
            if view is not None:
                item["source_locator"] = projection.pick(record.get("source_locator", {}), (
                    "source_dataset", "source_record_id", "source_row_number", "source_location",
                    "table", "entry", "plate", "well",
                ), f"$.result.records[{index}].source_locator")
                item["missing_fields"] = record.get("missing_fields", [])
                item["reported_outcome_count"] = len(record.get("reported_outcomes", []))
        return item

    result["records"] = projection.preview(order, "$.result.records", row, limit=limit)
    result["records_omitted"] = len(records) - len(result["records"])
    result["hint"] = (
        "Indices refer to saved result.records. The preview prioritizes zero, trace and warnings. "
        "Inspect each record_path for the procedure, assays and citation. "
        "A graph match may be an unsuccessful attempt. Missing records are neutral."
    )
    if source.get("truncated"):
        result["hint"] += (
            " Truncated results can omit failures. Increase limit up to 512 and recheck lookup_complete"
            " before interpreting the range of outcomes."
        )
    return result


def experimental_sequence_preview(
    source: Mapping[str, Any], *, limit: int, view: _Projection | None = None,
    locators_only: bool = False,
) -> dict[str, Any]:
    """Keep ordered paths intact so a rejected step cannot disappear between two leads."""
    projection = view or _Projection()
    result = {key: source[key] for key in (
        "schema_version", "definition_version", "strategic_definition", "observation_id", "reference_id",
        "citation", "search_status", "stop_reason", "returned_count", "coverage", "limits", "exclusions",
        "warnings", "limitations",
    ) if key in source}
    step_keys = ("observation_id", "role", "gap_reasons", "admission_tier")
    if not locators_only:
        result.update({k: source[k] for k in ("precursor_smiles", "target_smiles") if k in source})
        step_keys += (
            "reaction_id", "source_row_number", "reaction_smiles", "product_smiles", "admission_reasons",
            "formed_bonds", "yield_pct", "outcome_status", "warnings",
        )
        if view is not None:
            step_keys += (
                "conditions", "condition_stage_status", "procedure_excerpt", "procedure_truncated",
                "source_dataset", "source_route_hint",
            )

    def step(item: Mapping[str, Any]) -> dict[str, Any]:
        fields = {key: item[key] for key in step_keys if key in item}
        if "procedure_excerpt" in item and not locators_only:
            fields["has_procedure_excerpt"] = bool(item["procedure_excerpt"])
        return fields

    def path(item: Mapping[str, Any], _: str) -> dict[str, Any]:
        row = {key: item[key] for key in ("status", "step_count", "gap_count", "strategic_steps") if key in item}
        if "precursor_smiles" in item and not locators_only:
            row["precursor_smiles"] = item["precursor_smiles"]
        row["steps"] = [step(s) for s in item["steps"]]
        return row

    if isinstance(source.get("seed"), Mapping):
        result["seed"] = step(source["seed"])
    paths = source.get("paths", [])
    result["paths"] = projection.preview(paths, "$.result.paths", path, limit=limit)
    result["paths_omitted"] = len(paths) - len(result["paths"])
    result["hint"] = (
        "Inspect result.paths[i].steps[j] with zero-based indices for source details. "
        "Verify each original experiment and treat leads beyond a gap separately."
    )
    return result


def intermediate_alternative_preview(
    source: Mapping[str, Any], *, limit: int, view: _Projection | None = None,
    locators_only: bool = False,
) -> dict[str, Any]:
    """Keep source reviews visible and page whole branches without clipping reaction strings."""
    projection = view or _Projection()

    def fields(item: Mapping[str, Any], keys: tuple[str, ...]) -> dict[str, Any]:
        return {key: item[key] for key in keys if key in item}

    def step(item: Mapping[str, Any]) -> dict[str, Any]:
        row = fields(item, (
            "step", "observation_id", "citation", "reference_id", "review_status", "outcome_status",
            "yield_pct", "gap_reasons", "source_url",
        ))
        row["review_count"] = len(item.get("reviews", []))
        if not locators_only:
            row.update(fields(item, (
                "reaction_smiles", "depends_on", "admission_tier", "admission_reasons", "warnings",
                "source_locator", "source_warnings", "measurement_bases",
            )))
            row["reviews"] = [fields(r, ("verdict", "url", "locator")) for r in item.get("reviews", [])[:limit]]
            row["reviews_omitted"] = row["review_count"] - len(row["reviews"])
        return row

    def card(item: Mapping[str, Any], path: str) -> dict[str, Any]:
        row = fields(item, ("route_id", "citation", "status", "reasons"))
        row["steps"] = [step(s) for s in item.get("steps", [])]
        replacements = item.get("replacements", [])
        row["replacement_count"] = len(replacements)
        if not locators_only:
            row.update(fields(item, ("product_smiles", "connectivity_scope", "warnings")))
            row["comparisons"] = [
                fields(c, ("route_id", "step", "relation", "comparison_complete_in_model", "alignment_ambiguous",
                           "draft_unresolved_steps", "source_unresolved_steps", "source_distinguishing_steps",
                           "identical_reactions", "draft_only", "source_only", "shared_in_draft_coordinates"))
                for c in item.get("comparisons", [])
            ]
            row["replacement_checks"] = [
                fields(c, ("route_id", "step", "status", "warnings")) for c in item.get("replacement_checks", [])
            ]
            row["replacements"] = projection.preview(
                replacements, path + ".replacements",
                lambda r, _: fields(r, (
                    "route_id", "step", "status", "warnings", "inserted_steps", "kept_steps",
                    "removed_steps", "reactions", "combined_prefix_steps",
                )), limit=limit,
            )
            row["replacements_omitted"] = len(replacements) - len(row["replacements"])
        return row

    result = fields(source, (
        "schema_version", "definition_version", "search_status", "stop_reason", "warnings", "limitations",
        "index_id", "limits", "strategic_definition", "ranking", "experimental_feasibility", "exclusions",
        "screened_count", "counts", "returned_count",
    ))
    selection = source.get("selection", {})
    result["selected_count"] = len(selection.get("intermediates", []))
    result["omitted_position_count"] = len(selection.get("omitted", []))
    result["unmatched_review_count"] = len(source.get("unmatched_reviews", []))
    blocked = source.get("blocked_observations", [])
    result["blocked_observations"] = projection.preview(
        blocked, "$.result.blocked_observations", lambda oid, _: oid, limit=limit * 4,
    )
    result["blocked_observations_omitted"] = len(blocked) - len(result["blocked_observations"])
    if not locators_only:
        result.update(fields(source, ("target_smiles", "coverage")))
        result["selection"] = fields(selection, ("intermediates", "omitted", "warnings"))
        result["selection"]["positions"] = [
            fields(p, ("route_id", "step", "product_smiles", "prefix_steps", "strategic_join_count"))
            for p in selection.get("positions", [])
        ]
    cards = source.get("cards", [])
    result["cards"] = projection.preview(cards, "$.result.cards", card, limit=limit)
    result["cards_omitted"] = len(cards) - len(result["cards"])
    result["hint"] = (
        "Inspect result.cards[i].steps for source reviews and result.unmatched_reviews for unbound claims. "
        "Each replacement is a proposal for the complete draft."
    )
    return result


def analogue_construction_preview(
    source: Mapping[str, Any], *, limit: int, view: _Projection | None = None,
    locators_only: bool = False,
) -> dict[str, Any]:
    """Keep complete placements, per-core coverage and separate unverified lead lists."""
    projection = view or _Projection()

    def fields(item: Mapping[str, Any], keys: tuple[str, ...]) -> dict[str, Any]:
        # A partial structure or bond set can suggest a different construction.
        return {key: item[key] for key in keys if key in item}

    result = fields(source, (
        "schema_version", "definition_version", "strategic_definition", "scope", "search_status", "stop_reason",
        "returned_count", "review_only_count", "excluded", "sources", "warnings", "limitations",
        "ranking", "experimental_feasibility",
    ))
    if not locators_only:
        result.update(fields(source, ("target_smiles", "focus_smiles", "planned_cores")))
    result["hint"] = (
        "Unverified analogues. Bond options use zero-based indices on focus_smiles. "
        "Inspect each query's draft_history and each lead's transfer_context.alignments. "
        "Verify the original procedure and transfer. review_only is excluded from returned_count."
    )

    def query(item: Mapping[str, Any], _: str) -> dict[str, Any]:
        row = fields(item, ("search_status", "stop_reason", "screened", "excluded", "query_id"))
        if not locators_only:
            row.update(fields(item, ("core_smiles", "warnings", "retrieval_exclusions")))
        row["sources"] = {
            name: fields(meta, ("search_status", "stop_reason", "returned_count", "index_id",
                                "source_scope", "source_coverage_complete"))
            for name, meta in item.get("sources", {}).items()
        }
        history = item.get("draft_history")
        if isinstance(history, Mapping):
            overview = fields(history, ("comparison_complete_in_model", "warnings"))
            keys = ("route_id", "comparison_complete_in_model", "unresolved_steps")
            if not locators_only:
                keys += ("core_joins",)
            overview["routes"] = [fields(route, keys) for route in history.get("routes", [])]
            row["draft_history"] = overview
        return row

    def lead(item: Mapping[str, Any], _: str) -> dict[str, Any]:
        row = fields(item, (
            "observation_id", "reference_id", "citation", "comparison", "needs_comparison_review",
            "source_warnings", "transfer_cautions", "review_reasons", "evidence_scope",
        ))
        if not locators_only:
            row.update(fields(item, (
                "core_smiles", "source_url", "reactants_smiles", "product_smiles", "product_bonds",
                "target_bond_options", "possible_new_bond_options",
            )))
        context = item.get("transfer_context")
        if isinstance(context, Mapping):
            flags = fields(context, (
                "join_environment_match", "changes_at_join", "changes_adjacent_to_join",
                "stereo_review", "ring_review", "max_different_sites",
            ))
            flags["alignment_count"] = len(context.get("alignments", []))
            if view is not None and not locators_only:
                flags.update(fields(context, ("alignments",)))
            row["transfer_context"] = flags
        return row

    # Keep every selected core when paging the lead lists independently.
    result["queries"] = projection.preview(source.get("queries", []), "$.result.queries", query, limit=4)
    for key in ("leads", "review_only"):
        items = source.get(key, [])
        result[key] = projection.preview(items, f"$.result.{key}", lead, limit=limit)
        result[f"{key}_omitted"] = len(items) - len(result[key])
    return result


def alternative_branch_preview(
    source: Mapping[str, Any], *, limit: int, view: _Projection | None = None,
    locators_only: bool = False,
) -> dict[str, Any]:
    """Keep complete join sets and reaction strings. Page whole examples and steps."""
    projection = view or _Projection()

    def fields(item: Mapping[str, Any], keys: tuple[str, ...]) -> dict[str, Any]:
        # A clipped SMILES or the first few bonds of a placement can describe
        # different chemistry. The console byte limit falls back to locators.
        return {key: item[key] for key in keys if key in item}

    result = fields(source, (
        "schema_version", "definition_version", "query_id", "search_status", "stop_reason",
        "returned_count", "review_only_count", "sources", "excluded", "screened_patterns", "retrieval_exclusions",
        "fragment_definition_version", "strategic_definition", "document_lead_count", "warnings", "limitations",
    ))
    if "intermediate_search" in source:
        result["intermediate_search"] = fields(source["intermediate_search"], (
            "search_status", "stop_reason", "returned_count", "warnings", "exclusions",
        )) if locators_only else source["intermediate_search"]
    if not locators_only:
        result.update(fields(source, (
            "target_smiles", "core_smiles", "known_route_joins", "intermediates",
        )))

    def draft(item: Mapping[str, Any], path: str) -> dict[str, Any]:
        row = fields(item, (
            "route_id", "status", "comparison_complete_in_model", "unresolved_steps", "trace_definition_version",
        ))
        row["saved_step_count"] = len(item.get("steps", []))
        if not locators_only:
            row.update(fields(item, ("core_joins",)))
            warnings = item.get("warnings", [])
            row["warnings"] = projection.preview(warnings, path + ".warnings", limit=limit)
            row["warnings_omitted"] = len(warnings) - len(row["warnings"])
        return row

    history = source.get("draft_history")
    if isinstance(history, Mapping):
        result["draft_history"] = fields(history, (
            "schema_version", "definition_version", "comparison_complete_in_model", "coordinates", "warnings",
        ))
        # Show unresolved steps for every draft even when paging the source leads.
        result["draft_history"]["routes"] = projection.preview(
            history.get("routes", []), "$.result.draft_history.routes", draft, limit=5,
        )
        result["hint"] = (
            "Inspect result.draft_history.routes[i].steps for bond assignments. "
            "Review-only leads have uncertain novelty and are excluded from returned_count."
        )

    def alternative(item: Mapping[str, Any], _: str) -> dict[str, Any]:
        row = fields(item, (
            "observation_id", "reaction_id", "reference_id", "citation", "admission_tier", "comparison",
            "needs_comparison_review",
        ))
        if not locators_only:
            row.update(fields(item, (
                "reactants_smiles", "product_smiles", "product_bonds", "admission_reasons",
                "target_bond_options", "new_bond_options", "possible_new_bond_options",
                "transfer_cautions", "route_context", "warnings", "sources",
            )))
            if "transfer_context" in item:
                context = item["transfer_context"]
                row["transfer_context"] = fields(context, (
                    "max_different_sites", "changes_at_join", "stereo_review",
                ))
                row["transfer_context"]["alignment_count"] = len(context.get("alignments", []))
        return row

    def branch(item: Mapping[str, Any], child: str) -> dict[str, Any]:
        row = fields(item, ("route_id", "citation", "reference_id", "observation_id"))
        steps = item.get("steps", [])
        row["saved_step_count"] = len(steps)
        if not locators_only:
            row.update(fields(item, (
                "product_smiles", "reaction_count", "connectivity_scope", "transfer_cautions", "warnings",
            )))
            def step_fields(step: Mapping[str, Any], _: str) -> dict[str, Any]:
                return fields(step, (
                    "step", "step_id", "depends_on", "observation_id", "reaction_id", "reaction_smiles",
                    "reference_id", "citation", "admission_tier", "admission_reasons", "warnings",
                ))

            row["steps"] = projection.preview(steps, child + ".steps", step_fields, limit=limit)
            row["steps_omitted"] = len(steps) - len(row["steps"])
            if row["steps_omitted"]:
                row["terminal_step"] = step_fields(steps[-1], child + ".steps[-1]")
        return row

    def document(item: Mapping[str, Any], _: str) -> dict[str, Any]:
        row = fields(item, ("observation_id", "citation", "reference_id", "scope", "caution", "admission_tier"))
        if not locators_only:
            row.update(fields(item, ("reactants_smiles", "product_smiles", "admission_reasons", "warnings")))
        return row

    for key, project in (
        ("alternatives", alternative), ("review_only", alternative), ("branches", branch), ("document_leads", document),
    ):
        if key in source:
            result[key] = projection.preview(source[key], f"$.result.{key}", project, limit=limit)
            result[f"{key}_omitted"] = len(source[key]) - len(result[key])
    return result


def route_distinction_preview(
    source: Mapping[str, Any], *, limit: int, view: _Projection | None = None,
    locators_only: bool = False,
) -> dict[str, Any]:
    """Preserve each draft and check status. Page only complete follow-up searches."""
    projection = view or _Projection()

    def fields(item: Mapping[str, Any], keys: tuple[str, ...]) -> dict[str, Any]:
        return {key: item[key] for key in keys if key in item}

    result = fields(source, (
        "schema_version", "definition_version", "strategic_policy", "symmetry_limit_reached",
        "promoted_route_ids", "ranking", "experimental_feasibility", "limitations",
    ))
    if not locators_only:
        result.update(fields(source, ("target_smiles",)))
    result["groups"] = [fields(g, (
        "route_ids", "representative", "comparison_complete_in_model",
    )) for g in source.get("groups", [])]
    result["pairs"] = [fields(p, (
        "left", "right", "relation", "observed_relation", "comparison_complete_in_model", "alignment_ambiguous",
    )) for p in source.get("pairs", [])]

    def check(item: Mapping[str, Any], path: str) -> dict[str, Any]:
        row = fields(item, ("step", "status", "pairing_ambiguous", "distinguishes_from", "possible_difference_from"))
        row["review_count"] = len(item.get("reviews", []))
        searches = item.get("searches", [])
        if not locators_only:
            row.update(fields(item, ("product_smiles", "product_bonds", "target_bonds", "basis")))
            # A clipped SMILES or partial bond pair can select another structure.
            row["searches"] = projection.preview(
                searches, path + ".searches", lambda query, _: query, limit=limit,
            )
        row["searches_omitted"] = len(searches) - len(row.get("searches", []))
        return row

    def route(item: Mapping[str, Any], path: str) -> dict[str, Any]:
        row = fields(item, (
            "route_id", "status", "comparison_complete_in_model", "distinguishing_steps",
            "possible_distinguishing_steps", "unresolved_steps",
        ))
        row["unmatched_review_count"] = len(item.get("unmatched_reviews", []))
        warnings = item.get("warnings", [])
        row["warnings"] = projection.preview(warnings, path + ".warnings", limit=limit)
        row["warnings_omitted"] = len(warnings) - len(row["warnings"])
        row["checks"] = [
            check(entry, f"{path}.checks[{i}]") for i, entry in enumerate(item.get("checks", []))
        ]
        return row

    result["routes"] = projection.preview(source.get("routes", []), "$.result.routes", route)
    result["hint"] = (
        "Inspect result.routes[i].checks[j] for each distinguishing step. "
        "Searches are suggestions only. Submitted evidence reflects the reviewer's judgment."
    )
    return result


def route_consistency_preview(
    source: Mapping[str, Any], *, limit: int, view: _Projection | None = None,
) -> dict[str, Any]:
    """Keep urgent findings visible, with indices into the original saved list."""
    projection = view or _Projection()
    overview = projection.pick(source, (
        "schema_version", "definition_version", "rdkit_version", "step_count",
        "target_match", "ranking_impact",
    ), "$.result")
    findings = source.get("findings", [])
    priorities = {"error": 0, "review": 1, "notice": 2}
    ordered = sorted(enumerate(findings), key=lambda pair: priorities.get(pair[1]["severity"], 3))

    def finding(pair: tuple[int, Mapping[str, Any]], _: str) -> dict[str, Any]:
        index, item = pair
        fields = ("step", "severity", "code", "message") + tuple(
            name for name in ("reactant_atom", "product_atom") if item.get(name) is not None
        )
        return {"finding_index": index, **projection.pick(item, fields, f"$.result.findings[{index}]")}

    overview["findings"] = projection.preview(ordered, "$.result.findings", finding, limit=limit)
    overview["finding_count"] = len(findings)
    overview["findings_omitted"] = len(findings) - len(overview["findings"])
    overview["severity_counts"] = {
        level: sum(item["severity"] == level for item in findings) for level in priorities
    }
    return overview


def validity_migration_geometry(validity: Mapping[str, Any]) -> Mapping[str, Any] | None:
    """Read the structural review from current and historical validity payloads."""
    assessment = validity.get("structural_assessment") or {}
    compatibility = assessment.get("compatibility_evidence") or {}
    return compatibility.get("migration_geometry")


class _Projection:
    """Per-call bounds and inspection metadata; never retains mutable globals."""

    def __init__(self) -> None:
        self.collections: list[dict[str, Any]] = []
        self.truncations: list[dict[str, Any]] = []
        self.truncation_count = 0
        self.remaining_nodes = 450
        self.remaining_text = 12000
        self.text_limit = 400

    def truncated(self, path: str, reason: str, **counts: Any) -> None:
        self.truncation_count += 1
        if len(self.truncations) < 30:
            self.truncations.append({"path": path, "reason": reason, **counts})

    def value(self, value: Any, path: str, depth: int = 0) -> Any:
        """Bound a selected JSON value and disclose every omitted subtree."""
        # Preserve short status/validity values even if surrounding evidence used
        # the preview budget. These keys are selected by the fixed views below.
        key = path.rsplit(".", 1)[-1]
        if (key.endswith("status") or key in {"valid", "compatible", "actionable", "admission_eligible"}) and (
            value is None or isinstance(value, bool) or isinstance(value, str) and len(value) <= 80
        ):
            return value
        self.remaining_nodes -= 1
        if self.remaining_nodes < 0:
            self.truncated(path, "summary_node_budget")
            return {"summary_omitted": True}
        if isinstance(value, str):
            size = min(self.text_limit, self.remaining_text)
            shown = value[:size]
            self.remaining_text -= len(shown)
            if len(value) > size:
                self.truncated(path, "text_preview", total_characters=len(value), shown_characters=size)
                return shown + "…"
            return value
        if value is None or isinstance(value, (bool, int, float)):
            return value
        if depth >= 3:
            self.truncated(path, "nested_detail")
            return {"summary_omitted": True, "value_type": type(value).__name__}
        if isinstance(value, Mapping):
            keys = list(islice(value, 12))
            if len(value) > len(keys):
                self.truncated(path, "mapping_preview", total_fields=len(value), shown_fields=len(keys))
            projected = {}
            for key in keys:
                if not isinstance(key, str) or len(key) > 80:
                    self.truncated(path, "unexpected_or_long_mapping_key")
                    continue
                projected[key] = self.value(value[key], f"{path}.{key}", depth + 1)
            return projected
        if isinstance(value, (list, tuple)):
            return self.preview(value, path, lambda item, child: self.value(item, child, depth + 1),
                                describe_collection=False)
        self.truncated(path, "unexpected_value_type")
        return {"summary_omitted": True, "value_type": type(value).__name__}

    def pick(self, value: Any, fields: tuple[str, ...], path: str) -> Any:
        if not isinstance(value, Mapping):
            return self.value(value, path)
        return {key: self.value(value[key], f"{path}.{key}") for key in fields if key in value}

    def preview(
        self, value: Any, path: str,
        project: Callable[[Any, str], Any] | None = None, *, limit: int = 5,
        describe_collection: bool = True,
    ) -> Any:
        if not isinstance(value, (list, tuple)):
            return self.value(value, path)
        shown = min(limit, len(value))
        if (describe_collection or len(value) > shown) and len(self.collections) < 40:
            self.collections.append({"path": path, "total": len(value), "shown": shown,
                                     "omitted": len(value) - shown, "count_scope": "saved_result"})
        if len(value) > shown:
            self.truncated(path, "collection_preview", total=len(value), shown=shown)
        project = project or self.value
        return [project(item, f"{path}[{index}]") for index, item in enumerate(value[:shown])]

    def add_nested(
        self, target: dict[str, Any], source: Mapping[str, Any], key: str,
        fields: tuple[str, ...], path: str,
    ) -> None:
        if key in source:
            target[key] = self.pick(source[key], fields, f"{path}.{key}")

    def add_list(
        self, target: dict[str, Any], source: Mapping[str, Any], key: str,
        fields: tuple[str, ...], path: str, *, limit: int = 5,
    ) -> None:
        if key in source:
            target[key] = self.preview(source[key], f"{path}.{key}",
                                       lambda item, child: self.pick(item, fields, child), limit=limit)

    def gates(self, target: dict[str, Any], source: Mapping[str, Any], key: str, path: str) -> None:
        self.add_list(target, source, key, ("gate_id", "status", "summary", "warnings", "evidence_ids"),
                      path, limit=16)

    def assessment(self, value: Any, path: str, *, route: bool = False) -> Any:
        summary = self.pick(value, _ROUTE if route else _STEP, path)
        if not isinstance(value, Mapping):
            return summary
        self.gates(summary, value, "topology_gates" if route else "gates", path)
        if route:
            def step(item: Any, child: str) -> Any:
                result = self.pick(item, ("external_step_id",), child)
                if isinstance(item, Mapping):
                    self.add_nested(result, item, "assessment", (
                        "status", "strongest_evidence_tier", "actionable", "admission_eligible", "warnings",
                    ), child)
                return result
            if "step_assessments" in value:
                summary["step_assessments"] = self.preview(
                    value["step_assessments"], f"{path}.step_assessments", step, limit=10,
                )
        else:
            self.add_list(summary, value, "precedent_matches", _PRECEDENT, path)
            self.add_nested(summary, value, "forward_assessment", (
                "targeted_replay_status", "intended_match", "disposition", "validity", "advisory_only", "warnings",
            ), path)
            self.add_nested(summary, value, "condition_evidence", (
                "status", "recommender_valid", "retrieval_level", "recommendation_mode",
                "candidate_count", "compatible_candidate_count", "warnings", "error",
            ), path)
            if "compatibility_evidence" in value:
                evidence = value["compatibility_evidence"]
                if isinstance(evidence, Mapping):
                    compact: dict[str, Any] = {}
                    for key in ("precursor", "reaction"):
                        self.add_nested(compact, evidence, key, ("disposition", "warning_strength"), f"{path}.compatibility_evidence")
                    self.add_nested(compact, evidence, "functional_group_competition", (
                        "code", "message", "assessment_mode", "conditions_evaluated", "ranking_impact",
                    ), f"{path}.compatibility_evidence")
                    if evidence.get("migration_geometry"):
                        self.add_nested(compact, evidence, "migration_geometry", _MIGRATION_GEOMETRY,
                                        f"{path}.compatibility_evidence")
                    summary["compatibility_evidence"] = compact
                else:
                    summary["compatibility_evidence"] = self.value(evidence, f"{path}.compatibility_evidence")
        return summary
