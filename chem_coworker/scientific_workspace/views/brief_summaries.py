"""Brief decision views projected directly from complete saved results."""

from __future__ import annotations

from collections.abc import Mapping
from itertools import islice
import json
from typing import Any

from core_retrosynthesis.route_constructions import shared_construction_coverage

from ..adapters.route_step_review import CLOSEST_MATCH_FIELDS
from .projection import (
    _MIGRATION_GEOMETRY, alternative_branch_preview, analogue_construction_preview,
    condition_context_preview, experimental_sequence_preview, intermediate_alternative_preview, precedent_preview,
    reported_experiments_preview, route_consistency_preview, route_distinction_preview, route_evidence_preview,
    condition_review_preview, material_preview, validity_migration_geometry,
)


def summarize_call_brief(payload: Mapping[str, Any]) -> dict[str, Any]:
    """Project saved results directly; never count or select from an earlier preview."""
    operation = payload.get("operation")
    source = payload.get("result")
    source = source if isinstance(source, Mapping) else {}
    result = {"summary_schema_version": "scientific_call_brief.v2"}
    result.update(_brief_fields(payload, (
        "operation", "execution_status", "error", "duration_seconds", "result_bytes",
    )))
    if payload.get("schema_version") in {"scientific_question.v1", "scientific_step_dossier.v1"}:
        result["result_summary"] = _brief_fields(payload, (
            "schema_version", "question_id", "source_ref", "step_id", "question", "status",
            "resolution_criterion", "next_check", "rationale", "resolution_refs", "contradicting_refs",
            "proposal", "experimental_feasibility", "review_status", "limitations",
        ))
        if payload.get("schema_version") == "scientific_step_dossier.v1":
            overview = result["result_summary"]
            checks = payload["assessments"]
            overview["assessment_status"] = checks["status"]
            if "embedded_step_review" in checks:
                overview["embedded_step_review"] = _brief_step_review(checks["embedded_step_review"])
            for name in ("structural_assessments", "recipe_assessments"):
                overview[name] = [_brief_fields(item, (
                    "artifact_ref", "status", "admission_eligible", "recipe_id", "hard_conflicts",
                    "unresolved_requirements", "gates", "warnings", "coverage",
                )) for item in checks[name][:3]]
                overview[f"{name}_count"] = len(checks[name])
            if "step_plausibility" in checks:
                evidence = checks["step_plausibility"]
                overview["step_plausibility"] = evidence[:3]
                overview["step_plausibility_count"] = len(evidence)
            questions = payload["questions"]
            overview["questions"] = [_brief_fields(item, (
                "revision_ref", "question", "status", "next_check", "contradicting_refs", "review_status",
            )) for item in questions["items"][:3]]
            overview["question_count"] = questions["total"]
            overview["questions_omitted"] = questions["total"] - len(overview["questions"])
            overview["source_summary_ref"] = payload["source_ref"]
            overview["linked_evidence_count"] = len(payload["linked_evidence"]["items"]) if payload["linked_evidence"] else 0
        result["inspection"] = {"result_path": "$", "projection_only": True, "detail_available": True,
                                "hint": "Inspect root sections source_summary, linked_evidence, assessments or questions; cite underlying science."}
        return result
    if payload.get("schema_version") == "captured_source_image.v1":
        result["result_summary"] = _brief_fields(payload, (
            "source_ref", "locator", "mime_type", "width", "height", "source_bytes",
            "source_sha256", "assignment_verification", "limitations",
        ))
        result["inspection"] = {"projection_only": True, "detail_available": True,
                                "hint": "Captured image bytes remain saved; link this ref with scheme_refs."}
        return result
    if payload.get("schema_version") in {"literature_source.v1", "literature_excerpt.v1"}:
        result["result_summary"] = _brief_fields(payload, (
            "source_url", "title", "acquisition", "retrieval_status", "text_characters",
            "text_sha256", "reported_locator", "reported_reference_id", "capture_file",
            "error", "recovery", "claim_support", "review_status", "network_request_skipped", "blocked_by_ref",
        ))
        result["result_summary"]["extraction"] = _brief_fields(payload.get("extraction", {}), (
            "status", "method", "limitations", "error",
        ))
        result["inspection"] = {"projection_only": True, "detail_available": True,
                                "hint": "Use inspect_source for exact bounded source passages."}
        return result
    if not isinstance(payload.get("result"), Mapping):
        result["result_summary"] = {}
        result["inspection"] = {"result_path": "$.result", "projection_only": True,
                                "detail_available": True, "result_present": "result" in payload}
        return result
    overview = _brief_fields(source, (
        "status", "valid", "error", "warnings", "limitations", "review_status",
        "experimental_feasibility", "ranking", "search_status", "stop_reason",
        "canonical_smiles", "canonical_target_smiles", "retrieval_level",
        "candidate_count", "compatible_candidate_count", "returned_count",
        "definition_version", "selection_mode", "generated_count", "rejected_count",
        "query", "target_smiles", "source_ref", "step_id",
        "source_coverage_complete", "group_count_scope", "ranking_scope",
    ))
    if "warnings" in source and source["warnings"] in ([], ()):
        # Keep the existing root-level warning contract for workspace clients.
        overview["warnings"] = []
    if operation == "check_level1_stock_access":
        overview.update(_brief_fields(source, ("path", "scope", "registry_included")))
    elif operation == "check_route_consistency":
        overview.update(route_consistency_preview(source, limit=4))
    elif operation == "review_condition_leads":
        overview.update(condition_review_preview(source, limit=3))
    elif operation in {"compare_condition_context", "find_condition_precedents"}:
        overview.update(condition_context_preview(source, limit=3))
    elif operation in {"resolve_material", "check_materials", "check_recipe_materials", "search_materials"}:
        overview.update(material_preview(source, limit=3))
    elif operation in {"read_precedent_observations", "find_molecule_occurrences", "find_related_experiments",
                       "analyze_bond_fate", "prepare_precedent_search"}:
        overview.update(precedent_preview(source, limit=3))
    elif operation == "compare_route_constructions":
        overview.update(route_distinction_preview(source, limit=2))
    elif operation == "collect_route_evidence":
        overview.update(route_evidence_preview(source, limit=4))
    elif operation == "search_captured_sources":
        overview.update({key: source.get(key) for key in ("total", "offset", "next_offset", "scope")})
        overview["matches"] = [{**_brief_fields(item, ("source_ref", "query", "start", "end", "claim_support")),
                                "text": item["text"][:800], "text_truncated": len(item["text"]) > 800}
                               for item in source.get("matches", [])[:3]]
        overview["returned_match_count"] = len(source.get("matches", []))
        overview["matches_omitted"] = max(0, len(source.get("matches", [])) - 3)
    elif operation == "inspect_route_inputs":
        overview["scope"] = source.get("scope")
        overview["leaves"] = [{"smiles": item["smiles"],
                               "starting_material_status": item["starting_material_assessment"].get("status"),
                               "warnings": item["starting_material_assessment"].get("warnings", []),
                               "source_search_status": item["source_search_status"],
                               "source_match_count": (item.get("captured_source_search") or {}).get("total"),
                               "source_search_next_offset": (item.get("captured_source_search") or {}).get("next_offset")}
                              for item in source.get("leaves", [])]
    elif operation == "assess_proposed_recipe":
        overview["reaction_smiles"] = source.get("reaction_smiles")
        overview["process_coverage"] = source.get("process_coverage")
        overview["proposed_recipe"] = _brief_recipe(source.get("proposed_recipe", {}))
        overview["compatibility"] = _brief_fields(source.get("compatibility", {}), (
            "status", "compatible", "hard_conflicts", "coverage", "analysis_warnings", "unresolved_requirements",
            "reaction_completeness",
        ))
        overview["hint"] = "Attach with w.attach_recipe_check(draft, step_id, ref); inspect full coverage/stages before relying on it."
    elif operation == "inspect_step_precedents":
        overview.update(_brief_fields(source, ("assessment_proposal",)))
        overview.update(_brief_fields(source, ("scope", "saved_match_count", "available_template_records",
                                              "retrieval_truncated", "page", "distinct_references_on_page",
                                              "observation_page", "reference_catalog_status", "procedure_catalog_status",
                                              "assessment_status", "assessment_warnings")))
        overview["selection"] = _brief_fields(source.get("selection", {}), (
            "step_id", "realization_id", "strategy_id", "target_smiles", "precursor_smiles",
        ))
        overview["precedents"] = [_brief_fields(item, (
            "match_id", "reaction_id", "reference_id", "reaction_smiles", "support_kind",
            "product_similarity", "precursor_similarity", "same_recorded_product", "same_recorded_precursors",
            "limitations",
        )) for item in source.get("precedents", [])[:3]]
        for brief, item in zip(overview["precedents"], source.get("precedents", [])):
            brief["transfer_review"] = _brief_fields(item.get("transfer_review", {}), (
                "structure_scope", "experimental_transfer", "warnings", "coverage",
                "proposed_only_components", "recorded_only_components",
            ))
            brief["product_comparison"] = _brief_fields(item.get("product_comparison", {}), (
                "status", "same_constitution", "stereo_relationship", "left_coverage", "right_coverage",
                "alignment_ambiguous", "search_timed_out", "warnings",
            ))
            brief["observation_count"] = len(item.get("observations", []))
            brief["procedure_count"] = len(item.get("procedures", []))
    elif operation == "analyze_molecule":
        overview.update(_brief_fields(source, (
            "formal_charge", "stereocenters", "molecular_formula", "molecular_weight",
            "atom_index_scope", "motif_site_index_scope", "coverage", "rdkit_version",
        )))
        overview["ring_count"] = len(source.get("rings", []))
        overview["carbonyl_nitrogen_observation_count"] = len(source.get("carbonyl_nitrogen_observations", []))
        for key, fields in (("motifs", ("motif_id", "chemist_label")),
                            ("reactive_sites", ("chemist_label", "availability", "warnings"))):
            overview[f"{key}_count"] = len(source.get(key, []))
            overview[f"{key}_omitted"] = max(0, len(source.get(key, [])) - 3)
            overview[key] = [_brief_fields(item, fields) for item in source.get(key, [])[:3]]
    elif operation == "assess_starting_material":
        overview.update(_brief_fields(source, (
            "stop_expansion", "availability", "molecular_weight", "mw_threshold",
            "unavailable_starting_materials", "stock_check",
        )))
        for key in ("registry", "literature"):
            overview[key] = _brief_fields(source.get(key, {}), (
                "status", "reason", "candidates", "matched_identifier", "index_id",
                "source_scope", "source_coverage_complete", "precedents", "has_more",
                "error_type", "message", "warnings",
            ))
    elif operation == "compare_molecules":
        overview.update(_brief_fields(source, (
            "same_constitution", "stereo_relationship", "core_method", "core_atom_count",
            "left_coverage", "right_coverage", "alignment_count_observed", "alignment_ambiguous",
            "embeddings_truncated", "alignments_truncated", "search_timed_out",
        )))
        for side in ("left", "right"):
            overview[side] = _brief_fields(source.get(side, {}), ("canonical_smiles", "warnings"))
    elif operation == "inspect_reactive_sites":
        overview.update(_brief_fields(source, ("selected_atom_ids", "radius")))
        overview["sites_count"] = len(source.get("sites", []))
        overview["other_sites_count"] = len(source.get("other_sites", []))
        overview["molecule"] = _brief_fields(source.get("molecule", {}), ("canonical_smiles", "warnings"))
        overview["sites"] = [
            _brief_fields(item, ("hypothesis_id", "chemist_label", "atom_indices", "availability", "warnings"))
            for item in source.get("sites", [])[:3] if isinstance(item, Mapping)
        ]
        overview["other_sites"] = [
            _brief_fields(item, ("hypothesis_id", "chemist_label", "atom_indices", "warnings"))
            for item in source.get("other_sites", [])[:3] if isinstance(item, Mapping)
        ]
        overview["site_profiles"] = []
        for item in source.get("environments", [])[:2]:
            profile = item.get("reactivity_profile", {})
            compact = _brief_fields(item, ("hypothesis_id", "center_atom_index"))
            compact.update(_brief_fields(profile, ("status", "context_kind", "flags")))
            for key, field in (("steric", "accessibility_class"), ("electronic", "activation_class")):
                descriptor = profile.get(key, {})
                compact[key] = _brief_fields(descriptor, (field,))
                if isinstance(descriptor.get("evidence"), Mapping):
                    compact[key]["evidence"] = _brief_fields(descriptor["evidence"], (
                        "source", "method", "confidence", "warnings",
                    ))
            overview["site_profiles"].append(compact)
    elif operation == "analyze_reaction":
        overview.update(_brief_fields(source, ("evidence_quality", "transformation_class", "named_family")))
        for key in ("observation", "interpretation", "reaction_completeness"):
            if isinstance(source.get(key), Mapping):
                overview[key] = _brief_fields(source[key], ("status", "valid", "evidence_quality", "warnings"))
        if isinstance(source.get("reaction_signature"), Mapping):
            signature = source["reaction_signature"]
            overview["bond_changes"] = _brief_fields(signature, ("formed_bond_types", "broken_bond_types"))
            overview["bond_changes"].update({
                f"{key}_count": len(signature.get(key, []))
                for key in ("order_changes", "hydrogen_changes", "stereo_changes")
                if key in signature
            })
    elif operation == "disconnect_composite":
        overview.update(_brief_fields(source, ("catalog_id", "diagnostics")))
        overview["actions"] = []
        for item in source.get("actions", [])[:3]:
            if not isinstance(item, Mapping):
                continue
            action = _brief_fields(item, (
                "action_id", "strategy_id", "intermediate_smiles", "terminal_precursor_smiles",
                "physical_step_count", "physical_step_cost", "condition_compatibility_status", "one_pot_status",
            ))
            action["dependency"] = _brief_fields(item.get("dependency", {}), (
                "admitted", "status", "relationship_class", "dependency_class", "lineage_status", "warnings",
            ))
            action["physical_steps"] = [_brief_fields(step, (
                "forward_step_number", "reaction_smiles", "operator_id", "precedent_reaction_ids",
                "forward_validation_status", "condition_status", "evidence_kind",
                "precursor_compatibility_disposition", "reaction_compatibility_disposition",
            )) for step in item.get("physical_steps", [])]
            overview["actions"].append(action)
        overview["dependency_reviews"] = source.get("dependency_reviews", [])[:3]
    elif operation == "predict_retrochimera":
        candidates = source.get("candidates", [])
        overview.update(_brief_fields(source, ("supplier", "request", "raw_candidate_count", "config_sha256")))
        overview["candidate_count"] = len(candidates)
        overview["rejected_count"] = len(source.get("rejected", []))
        overview["duplicate_count"] = len(source.get("duplicates", []))
        overview["candidates"] = [_brief_fields(item, (
            "candidate_id", "supplier_rank", "proposed_reaction_smiles", "model_score",
            "model_probability", "component_ranks", "validation_status",
        )) for item in candidates[:10]]
        overview["candidates_omitted"] = max(0, len(candidates) - 10)
        overview["execution"] = _brief_fields(source.get("execution", {}), (
            "model_reused", "model_load_seconds", "inference_seconds", "elapsed_seconds", "worker_pid",
        ))
    elif operation == "disconnect_target":
        overview.update(_brief_fields(source, ("bond_focus",)))
        if source.get("search_diagnostics"):
            diagnostics = source["search_diagnostics"]
            overview["search_diagnostics"] = _brief_fields(diagnostics, (
                "levels_attempted", "proposed_action_count", "validation_attempt_count", "valid_action_count",
                "budget_limited", "strategy_target_met", "max_templates_per_level", "max_validations_per_level",
            ))
            if diversity := diagnostics.get("construction_diversity"):
                overview["search_diagnostics"]["construction_diversity"] = {
                    k: v for k, v in diversity.items() if k != "selections"
                }
            overview["search_diagnostics"]["level_diagnostics"] = {
                level: _brief_fields(item, (
                    "applied_template_count", "validation_attempt_count", "valid_candidate_count",
                    "focus_matched_count", "focus_rejected_count", "focus_unresolved_count",
                    "focus_validation_rejected_count", "unsupported_acyl_donor_count", "template_budget_excluded_count",
                    "validation_budget_excluded_count",
                )) for level, item in diagnostics.get("level_diagnostics", {}).items()
            }
        strategies = source.get("strategies", [])
        overview["strategy_count"] = len(strategies)
        overview["strategies"] = []
        for strategy in strategies[:3]:
            item = _brief_fields(strategy, ("strategy_id", "strategy_rank", "independent_reference_support",
                                            "returned_realization_count", "total_realization_count"))
            if "independent_reference_support" in item:
                item["independent_reference_support_scope"] = "maximum_template_support_across_realizations"
            if isinstance(strategy.get("representative"), Mapping):
                item["representative"] = _brief_fields(strategy["representative"], (
                    "realization_id", "precursor_smiles", "forward_validation_status",
                    "precursor_compatibility_disposition", "reaction_compatibility_disposition",
                    "template_id", "operator_id", "independent_reference_support", "precedent_reaction_ids",
                    "bond_focus_check",
                    "strategic_class", "strategic_complexity_score", "strategic_candidate",
                ))
                complexity = strategy["representative"].get("strategic_complexity")
                geometry = strategy["representative"].get("migration_geometry")
                if workup := strategy["representative"].get("vinyl_ether_workup"):
                    item["representative"]["vinyl_ether_workup"] = _brief_fields(workup, (
                        "audit_id", "carbonyl_oxygen_basis", "summary",
                    ))
                if isinstance(geometry, Mapping):
                    item["representative"]["migration_geometry"] = _brief_fields(geometry, _MIGRATION_GEOMETRY)
                if isinstance(complexity, Mapping):
                    item["representative"]["strategic_complexity"] = _brief_fields(complexity, (
                        "definition_id", "evidence", "graph_complexity_reduction_fraction",
                        "extra_precursor_heavy_atom_count", "warnings",
                    ))
                warnings = strategy["representative"].get("selectivity_warnings", [])
                if warnings:
                    item["representative"]["selectivity_warnings"] = [
                        _brief_fields(warning, ("code", "message", "conditions_evaluated"))
                        for warning in warnings[:2] if isinstance(warning, Mapping)
                    ]
                    item["representative"]["selectivity_warning_count"] = len(warnings)
            overview["strategies"].append(item)
    elif operation == "assess_step_plausibility":
        from .step_dossier import step_plausibility_summary

        overview.update(step_plausibility_summary(source))
    elif operation == "assess_retro_validity":
        validity = source.get("validity", {})
        overview["validity"] = _brief_fields(validity, (
            "status", "structural_status", "precedent_grade", "evidence_rank", "suggested_action",
            "forward_status", "forward_execution_status", "cautions", "unresolved_checks", "warnings",
            "score_semantics", "ranking_influence",
        ))
        if geometry := validity_migration_geometry(validity):
            overview["validity"]["migration_geometry"] = _brief_fields(geometry, _MIGRATION_GEOMETRY)
        for name in ("operator_precedent_support", "corpus_precedent_support"):
            support = source.get("validity", {}).get(name)
            if isinstance(support, Mapping):
                overview["validity"][name] = _brief_fields(support, (
                    "status", "strongest_level", "level_counts", "distinct_reference_count",
                    "candidate_count", "qualified_count", "candidate_truncated", "matches_truncated", "scope",
                ))
        overview["artifact_warnings"] = source.get("artifact_warnings", [])
        overview["corpus_availability"] = source.get("corpus_availability", {})
    elif operation in {"assess_route_step", "inspect_route_step", "assess_route_proposal", "revise_route_branch"}:
        if isinstance(source.get("step_review"), Mapping):
            overview["step_review"] = _brief_step_review(source["step_review"])
        if "step_reviews" in source:
            reviews = source["step_reviews"]
            weakest = source.get("weakest_steps", {})
            priorities = set(weakest.get("step_ids", ())) | set(weakest.get("unassessed_precedent_step_ids", ()))
            priorities.update(weakest.get("compatibility_alert_step_ids", ()))
            ordered = sorted(reviews, key=lambda item: item.get("step_id") not in priorities)
            overview["step_reviews"] = [_brief_step_review(item) for item in ordered[:3]]
            overview["step_review_count"] = len(reviews)
            overview["weakest_steps"] = _brief_fields(weakest, (
                "basis", "step_ids", "ambiguous_step_ids", "unassessed_precedent_step_ids", "compatibility_alert_step_ids",
            ))
        if isinstance(source.get("construction_review"), Mapping):
            overview["construction_review"] = _brief_constructions(source["construction_review"])
        assessment = source.get("assessment")
        if isinstance(assessment, Mapping):
            overview["assessment"] = _brief_fields(assessment, (
                "status", "actionable", "admission_eligible", "strongest_evidence_tier",
                "warnings", "unresolved_step_ids", "disconnected_step_ids",
            ))
            gate_key = "topology_gates" if operation in {"assess_route_proposal", "revise_route_branch"} else "gates"
            gates = assessment.get(gate_key, [])
            non_pass_gates = [
                gate for gate in gates
                if isinstance(gate, Mapping) and gate.get("status") != "pass"
            ]
            non_pass_gates.sort(key=lambda gate: 0 if gate.get("status") in {
                "failed", "invalid", "conflicting", "unresolved", "unknown",
            } else 1)
            overview["assessment"]["non_pass_gates"] = [
                _brief_fields(gate, ("gate_id", "status", "summary", "warnings"))
                for gate in non_pass_gates[:4]
            ]
            overview["assessment"]["non_pass_gate_count"] = len(non_pass_gates)
            if "step_assessments" in assessment:
                steps = assessment["step_assessments"]
                overview["assessment"]["step_count"] = len(steps)
                if len(steps) > 10:
                    steps = sorted(steps, key=lambda step: (
                        (step.get("assessment") or {}).get("actionable") is not False
                        and not (step.get("assessment") or {}).get("warnings")
                    ))
                    overview["assessment"]["steps_preview_order"] = "non_actionable_or_warned_first"
                overview["assessment"]["steps"] = [
                    {"step_id": step.get("external_step_id"),
                     **(_brief_fields(step["assessment"], ("status", "actionable", "warnings"))
                        if isinstance(step.get("assessment"), Mapping) else {})}
                    for step in steps[:10] if isinstance(step, Mapping)
                ]
        if isinstance(source.get("material_constraints"), Mapping):
            overview["material_constraints"] = _brief_fields(source["material_constraints"], (
                "status", "stock_availability", "unavailable_starting_materials",
            ))
    elif operation == "generate_weak_label_screening_array":
        overview.update(_brief_fields(source, (
            "recommendation_mode", "reaction_type_id", "source_reaction_type_candidates",
            "recipe_count", "excluded_candidate_count",
        )))
        recommendations = source.get("recommendations", [])
        overview["recommendation_count"] = len(recommendations)
        overview["recommendations"] = []
        for item in recommendations[:3]:
            if not isinstance(item, Mapping):
                continue
            compact = _brief_fields(item, (
                "rank", "recipe_id", "support", "source_reaction_types", "source_row_numbers",
                "compatibility_score", "cautions",
            ))
            if isinstance(item.get("resolved_recipe"), Mapping):
                compact["recipe"] = _brief_recipe(item["resolved_recipe"])
            overview["recommendations"].append(compact)
    elif operation == "recommend_conditions":
        recommendations = source.get("recommendations", [])
        overview["recommendation_count"] = len(recommendations)
        overview["recommendations"] = []
        for item in recommendations[:3]:
            if not isinstance(item, Mapping):
                continue
            compact = _brief_fields(item, (
                "rank", "recipe_id", "match_label", "retrieval_level", "compatibility_status",
                "reference_support", "observation_support", "precedent_reaction_ids", "cautions",
            ))
            if isinstance(item.get("resolved_recipe"), Mapping):
                compact["recipe"] = _brief_recipe(item["resolved_recipe"])
            overview["recommendations"].append(compact)
    elif operation == "resolve_recipe":
        overview.update(_brief_fields(source, ("recipe_id",)))
        overview["recipe"] = _brief_recipe(source)
    elif operation in {"get_precedents", "get_procedures"}:
        overview.update(_brief_fields(source, (
            "total", "offset", "next_offset", "missing_reaction_ids", "record_scope", "index_scope",
        )))
        records = source.get("records", [])
        overview["saved_record_count"] = len(records)
        overview["records"] = []
        for index, item in enumerate(records[:3]):
            compact = _brief_fields(item, (
                "reaction_id", "observation_id", "reference_id", "source_url", "source_uri",
                "chemistry_status", "condition_status", "condition_uncertain", "warnings",
            ))
            compact["saved_index"] = index
            if operation == "get_procedures":
                text = item.get("procedure_text")
                compact["procedure_characters"] = len(text) if isinstance(text, str) else 0
                compact["procedure_text_present"] = isinstance(text, str) and bool(text.strip())
            else:
                compact.update(_brief_fields(item, ("reaction_smiles", "recipe_id", "yield_pct")))
            overview["records"].append(compact)
    elif operation == "assess_recipe":
        overview.update(_brief_fields(source, ("compatible", "hard_conflicts", "unresolved_requirements")))
        if isinstance(source.get("coverage"), Mapping):
            overview["coverage"] = _brief_fields(source["coverage"], (
                "schema_version", "assessment_status", "capability_status",
                "condition_identity_status", "unresolved_components", "limitations", "score_meaning",
            ))
    elif operation == "assess_route_step_forward":
        if isinstance(source.get("assessment"), Mapping):
            overview["assessment"] = _brief_fields(source["assessment"], (
                "targeted_replay_status", "intended_match", "disposition", "validity",
                "advisory_only", "warnings",
            ))
        if isinstance(source.get("execution"), Mapping):
            execution = source["execution"]
            overview["execution"] = _brief_fields(execution, ("timings",))
            stages = execution.get("stages", [])
            overview["execution"]["stages"] = [
                _brief_fields(item, ("stage", "status", "duration_seconds")) for item in stages[-2:]
            ]
            overview["execution"]["stage_count"] = len(stages)
    elif operation == "compare_route_proposals":
        alternatives = source.get("alternatives", [])
        overview["ranking"] = source.get("ranking", "not_performed")
        overview["alternative_count"] = len(alternatives)
        overview["alternatives"] = [
            {**_brief_fields(item, ("status", "source_ref", "route_id", "step_count",
                                 "unresolved_step_ids", "route_specific_step_ids", "uncomparable_step_ids",
                                 "weakest_steps")), **_brief_constructions(item), **_comparison_summary(item)}
            for item in alternatives[:5] if isinstance(item, Mapping)
        ]
        if "shared_exact_steps" in source:
            shared = source["shared_exact_steps"]
            overview["shared_exact_step_count"] = len(shared)
            overview["shared_exact_steps"] = [
                _brief_fields(step, ("precursor_smiles", "target_smiles", "occurrences")) for step in shared[:3]
            ]
        if "shared_constructions" in source:
            bonds = source["shared_constructions"]
            coverage = source.get("shared_construction_coverage") or shared_construction_coverage(alternatives, bonds)
            overview["shared_construction_coverage"] = coverage
            if coverage == "complete":
                overview["shared_construction_count"] = len(bonds)
            elif coverage == "partial":
                overview["shared_construction_lower_bound"] = len(bonds)
            overview["shared_constructions"] = [_brief_bond(bond) for bond in bonds[:3]]
    elif operation == "propose_condition_adaptation":
        overview.update(_brief_fields(source, ("transfer_status", "assumptions", "risks")))
        if isinstance(source.get("compatibility"), Mapping):
            overview["compatibility"] = _brief_fields(source["compatibility"], (
                "status", "compatible", "hard_conflicts", "unresolved_requirements",
            ))
        overview["changes"] = [
            _brief_fields(item, ("field", "basis", "reason"))
            for item in source.get("changes", [])[:3] if isinstance(item, Mapping)
        ]
    elif operation == "propose_fragment_queries":
        overview.update(_brief_fields(source, ("target_smiles", "definition_version", "parent_query",
                                               "aromatic_atom_ids", "output_truncated")))
        overview["variants"] = [_brief_fields(item, ("variant_id", "query", "query_format", "topology",
                                                    "relaxations", "reason", "alignment_ambiguous"))
                                for item in source.get("variants", [])]
        overview["eligible_aromatic_atom_ids"] = [item["query_atom_id"] for item in source.get("query_atoms", [])
                                                  if item.get("allows_carbon_nitrogen")]
    elif operation == "investigate_fragment_precedent":
        overview.update(_brief_fields(source, ("source_ref", "target_smiles", "limitations")))
        overview["source"] = _brief_fields(source.get("source", {}), (
            "observation_id", "reaction_id", "reference_id", "relationships", "procedure_availability"))
        overview["comparison"] = _brief_fields(source.get("comparison", {}), (
            "status", "core_atom_count", "alignment_ambiguous", "warnings"))
        transfer = source.get("transfer", {})
        overview["transfer"] = _brief_fields(transfer, ("status", "core_admission_policy", "source_admissions"))
        overview["transfer"]["proposals"] = [_brief_fields(candidate, (
            "precursor_smiles", "proposed_reaction_smiles", "forward_validation_status", "abstraction_level"))
            for arm in transfer.get("arms", []) for candidate in arm.get("candidates", [])][:3]
        overview["hint"] = "Inspect source, comparison and transfer paths for full procedures, differences and diagnostics."
    elif operation == "lookup_reported_experiments":
        overview.update(reported_experiments_preview(source, limit=4))
    elif operation == "trace_experimental_sequence":
        overview.update(experimental_sequence_preview(source, limit=2))
    elif operation == "get_routes":
        overview.update(_brief_fields(source, (
            "observation_id", "total", "offset", "next_offset", "missing_route_ids", "procedure_status",
        )))
        records = source.get("records", [])
        overview["records"] = []
        overview["saved_record_count"] = len(records)
        for item in records[:3]:
            record = _brief_fields(item, (
                "route_id", "status", "unresolved_reason", "connectivity_scope", "tree_available",
            ))
            if "tree" in item:
                record["tree"] = _brief_fields(item["tree"], (
                    "target_smiles", "reaction_count", "maximum_depth", "warnings",
                ))
            if "observation_context" in item:
                record["observation_context"] = _brief_fields(item["observation_context"], (
                    "status", "join_status", "reason", "position", "source_reaction_id",
                    "reaction_smiles", "upstream", "downstream",
                ))
            overview["records"].append(record)
    elif operation == "find_similar_routes":
        overview.update(_brief_fields(source, (
            "target_smiles", "scaffold_smiles", "ranking", "weak_similarity_below",
            "indexed_route_count", "excluded_exact_count", "candidate_count", "examined_count", "exclusions",
        )))
        overview["routes"] = source.get("routes", [])[:3]
    elif operation == "find_scaffold_constructions":
        overview.update(_brief_fields(source, ("core_smiles", "resolved_pattern_count")))
        overview["relationship_counts"] = source.get("relationship_counts", {})
        overview["constructions"] = source.get("constructions", [])[:3]
    elif operation == "find_alternative_branches":
        overview.update(alternative_branch_preview(source, limit=3))
    elif operation == "find_analogue_constructions":
        overview.update(analogue_construction_preview(source, limit=3))
    elif operation == "find_intermediate_alternatives":
        overview.update(intermediate_alternative_preview(source, limit=3))
    elif operation == "find_alternative_constructions":
        # A partial bond set could describe another construction altogether.
        # Keep each placement intact and page examples rather than slicing bonds.
        overview.update({key: source[key] for key in (
            "core_smiles", "target_smiles", "known_constructions", "sources", "excluded", "query_id",
            "known_route_joins",
        ) if key in source})
        cards = source.get("constructions", [])
        overview["constructions"] = cards[:3]
        overview["constructions_omitted"] = max(0, len(cards) - 3)
    elif operation in {"search_fragment_precedents", "find_synthesis_precedents"}:
        overview.update(_brief_fields(source, ("counts", "refinement_hints", "output_truncated", "target_smiles", "ranking_scope")))
        if "bond_focus" in source:
            focus = source["bond_focus"]
            overview["bond_focus"] = _brief_fields(focus, (
                "schema_version", "definition_version", "query_atoms", "target_site_ambiguous",
                "target_embeddings_truncated", "counts", "count_scope", "required_fate",
            ))
            # Keep each pair intact when displaying a subset of possible sites.
            if "target_bond_options" in focus:
                pairs = focus["target_bond_options"]
                overview["bond_focus"]["target_bond_options"] = pairs[:3]
                if len(pairs) > 3:
                    overview["bond_focus"]["target_bond_options_count"] = len(pairs)
        if "exact_target" in source:
            exact = source["exact_target"]
            overview["exact_target"] = _brief_fields(exact, (
                "status", "canonical_smiles", "match_scope", "source_scope", "source_coverage_complete",
                "has_more", "warnings",
            ))
            overview["exact_target"]["saved_precedent_count"] = len(exact["precedents"])
            overview["exact_target"]["precedents"] = [_brief_fields(item, (
                "observation_id", "reaction_id", "reference_id", "product_component_index",
            )) for item in exact["precedents"][:3]]
        if "route_connections" in source:
            connections = source["route_connections"]
            brief = _brief_fields(connections, (
                "status", "scope", "error_type", "observation_count", "route_limit_per_observation",
                "truncated_observation_ids",
            ))
            brief["saved_lead_count"] = len(connections["leads"])
            brief["leads"] = [_brief_fields(lead, (
                "observation_id", "match_basis", "route_id", "status", "join_status", "unresolved_reason",
                "connectivity_scope", "route_target_smiles", "reaction_count", "maximum_depth", "warnings",
                "get_routes_args",
            )) for lead in connections["leads"][:3]]
            overview["route_connections"] = brief
        if isinstance(source.get("target_validation"), Mapping):
            overview["target_validation"] = _brief_fields(source["target_validation"], (
                "matches_target", "target_smiles", "query_id", "schema_version",
                "definition_version", "compiler_version",
            ))
        if isinstance(source.get("query"), Mapping):
            overview["query"] = _brief_fields(source["query"], ("expression", "query_format", "topology", "query_id"))
        hits = source.get("hits", [])
        overview["saved_hit_count"] = len(hits)
        overview["hits"] = []
        for index, item in enumerate(hits[:3]):
            if not isinstance(item, Mapping):
                continue
            compact = _brief_fields(item, ("hit_id", "reaction_id", "observation_id", "reference_id",
                                          "bond_evidence", "focus_match_indices",
                                          "matched_side", "matched_sides", "match_extents", "matched_molecule_smiles",
                                          "product_smiles", "relationship_summary",
                                          "procedure_availability", "warnings", "discovery"))
            record = item.get("record", {})
            compact.update(_brief_fields(record, ("reaction_smiles", "yield_pct", "temperature_c", "time_h")))
            compact["publication"] = _publication(record)
            compact["record_path"] = ["result", "hits", index, "record"]
            overview["hits"].append(compact)
        overview["hit_page"] = {"shown": len(overview["hits"]), "total": len(hits),
                                "next_offset": 3 if len(hits) > 3 else None,
                                "path": ["result", "hits"], "count_scope": "saved_result"}
    elif operation == "prepare_literature_reaction":
        overview.update(_brief_fields(source, ("structure_origin", "participant_count", "source_provenance",
                                               "source_conflicts", "structure_checks", "limitations",
                                               "scheme_refs", "assignment_verification")))
        quantities = source.get("quantity_checks", [])
        overview["quantity_check_count"] = len(quantities)
        overview["quantity_conflict_count"] = sum(item.get("status") == "conflicting" for item in quantities)
        overview["quantity_check_scope"] = source.get("quantity_check_scope")
        # Put discrepancies first so a bounded preview cannot hide them behind
        # consistent reports; never reorder or alter the saved evidence.
        overview["quantity_checks"] = [_brief_fields(item, (
            "side", "component_index", "evidence_ref", "status", "source_text",
            "reported_mass", "mass_unit", "reported_amount", "amount_unit", "expected_mass_g", "reason",
        )) for item in sorted(quantities, key=lambda item: item.get("status") != "conflicting")[:3]]
        overview["quantity_checks_omitted"] = max(0, len(quantities) - 3)
        overview["hint"] = "Use w.attach_literature_reaction(draft, step_id, ref); do not print the full block."
    elif operation == "suggest_search_fragments":
        overview.update(_brief_fields(source, ("generation_truncated", "output_truncated")))
        overview["candidate_count"] = len(source.get("candidates", []))
        overview["candidates"] = [
            _brief_fields(item, ("candidate_id", "kind", "query", "reasons", "cautions"))
            for item in source.get("candidates", [])[:3] if isinstance(item, Mapping)
        ]
    elif operation == "inspect_condition_precedents":
        overview.update(_brief_fields(source, (
            "observation_count", "distinct_reference_count", "page", "missing_reference_observation_ids",
        )))
        if isinstance(source.get("procedure_catalog"), Mapping):
            overview["procedure_catalog"] = _brief_fields(source["procedure_catalog"], ("availability",))
        overview["precedents"] = []
        for item in source.get("precedents", [])[:2]:
            if not isinstance(item, Mapping):
                continue
            precedent = _brief_fields(item, ("missing_operating_fields", "procedure_link_scope"))
            for key, fields in (
                ("observation", ("observation_id", "reaction_id", "reference_id", "chemistry_status", "condition_status")),
                ("compatibility", ("status", "compatible", "hard_conflicts", "coverage")),
                ("transfer_review", ("structure_scope", "experimental_transfer", "warnings", "coverage")),
            ):
                if isinstance(item.get(key), Mapping):
                    precedent[key] = _brief_fields(item[key], fields)
            observation = item.get("observation", {})
            if isinstance(observation.get("resolved_recipe"), Mapping):
                precedent["recipe"] = _brief_recipe(observation["resolved_recipe"])
            overview["precedents"].append(precedent)
    else:
        overview.update(_brief_fields(source, (
            "compatible", "hard_conflicts", "unresolved_requirements", "total", "next_offset",
            "observation_count", "distinct_reference_count", "transfer_status", "question",
        )))
    result["result_summary"] = overview
    result["inspection"] = {
        "result_path": "$.result", "projection_only": True,
        "detail_available": True,
        "count_scope": "saved_result",
    }
    if not overview and source:
        result["inspection"]["result_fields"] = [str(key)[:80] for key in islice(source, 20)]
    return result


def _publication(record: Mapping[str, Any]) -> dict[str, Any]:
    """Project explicit source bibliography only; never infer it from reaction names."""
    identity = record.get("reference_identity", {})
    identity = identity if isinstance(identity, Mapping) else {}
    result = _brief_fields(identity, ("reference_id", "doi", "url", "title", "authors", "citation", "year"))
    raw = record
    for key in ("source", "raw_fields", "source_observation", "raw_fields"):
        raw = raw.get(key, {}) if isinstance(raw, Mapping) else {}
    if isinstance(raw, Mapping):
        for key in ("authors", "citation", "doi", "title", "url"):
            if key not in result and raw.get(key):
                result.update(_brief_fields(raw, (key,)))
    return result


def _construction_proposals(summary: dict[str, Any], payload: Mapping[str, Any]) -> None:
    """Bind the saved call reference only after the artifact has been stored."""
    source = payload.get("result") or {}
    diversity = (source.get("search_diagnostics") or {}).get("construction_diversity")
    reference = summary.get("event", {}).get("artifact_ref")
    if not diversity or not reference:
        return
    def reusable(strategy: dict[str, Any], row: dict[str, Any]) -> dict[str, Any]:
        candidate = strategy["representative"]
        item = {key: value for key, value in row.items() if key != "bond_ids"}
        item["strategic_class"] = candidate["strategic_class"]
        if candidate["realization_id"] and candidate["condition_query_reaction_smiles"]:
            item["proposal"] = {
                "target_smiles": candidate["target_smiles"],
                "precursor_smiles": candidate["precursor_smiles"],
                "saved_candidate": {
                    "source_ref": reference,
                    "strategy_id": strategy["strategy_id"],
                    "realization_id": candidate["realization_id"],
                },
            }
        return item

    proposals = [reusable(strategy, row) for row, strategy in zip(diversity["selections"][:5], source["strategies"])]
    summary["result_summary"]["construction_proposals"] = proposals
    summary["result_summary"]["construction_proposals_omitted"] = len(source["strategies"]) - len(proposals)
    if displaced := source.get("displaced_baseline"):
        summary["result_summary"]["displaced_baseline"] = [
            reusable(strategy, {"original_rank": strategy["strategy_rank"]}) for strategy in displaced[:5]
        ]
        summary["result_summary"]["displaced_baseline_omitted"] = max(0, len(displaced) - 5)


def bound_call_summary(summary: dict[str, Any], payload: Mapping[str, Any]) -> dict[str, Any]:
    """Cap console JSON at 16 KiB and explicitly require detail when a view is too large."""
    def size(value: dict[str, Any]) -> int:
        return len(json.dumps(value, ensure_ascii=False, separators=(",", ":")).encode("utf-8"))

    if payload.get("operation") == "disconnect_target" and isinstance(payload.get("result"), Mapping):
        _construction_proposals(summary, payload)
    if size(summary) <= 16000:
        return summary
    if payload.get("operation") in {
        "find_alternative_branches", "trace_experimental_sequence", "compare_route_constructions",
        "lookup_reported_experiments", "find_intermediate_alternatives", "find_analogue_constructions",
    } and isinstance(
        payload.get("result"), Mapping,
    ):
        attempts = ((1, False), (6, True), (1, True))
        if payload["operation"] == "lookup_reported_experiments":
            preview = reported_experiments_preview
            # Keep both a measured zero and a trace visible when URLs are large.
            attempts = ((3, False), (6, True), (2, True), (1, True))
            hint = "Inspect result.records at the saved indices for source URLs, assays, warnings and procedures."
        elif payload["operation"] == "compare_route_constructions":
            preview = route_distinction_preview
            hint = "Inspect result.routes[i].checks[j] for complete search arguments and submitted reviews."
        elif payload["operation"] == "trace_experimental_sequence":
            preview = experimental_sequence_preview
            hint = "Inspect result.paths for full steps and gaps. Verify each link against the original publication."
        elif payload["operation"] == "find_intermediate_alternatives":
            preview = intermediate_alternative_preview
            attempts = ((1, False), (6, True), (1, True), (0, True))
            hint = "Inspect result.cards for source steps, reviews, comparisons and complete proposed replacements."
        elif payload["operation"] == "find_analogue_constructions":
            preview = analogue_construction_preview
            attempts = ((3, False), (1, False), (6, True), (1, True))
            hint = "Inspect result.queries, result.leads and result.review_only for full alignments and source checks."
        else:
            preview = alternative_branch_preview
            hint = "Inspect result.alternatives and result.branches for steps. Document leads only locate sources."
        for limit, locators_only in attempts:
            compact = {**summary, "result_summary": preview(
                payload["result"], limit=limit, locators_only=locators_only,
            ), "inspection": {
                "projection_only": True, "detail_available": True, "summary_truncated": True,
                "locators_only": locators_only, "hint": hint,
            }}
            if size(compact) <= 16000:
                return compact
    if payload.get("operation") == "find_alternative_constructions":
        # Preserve evidence locators and both coverage reports when a large
        # route context or multiple placements exceed the console budget.
        overview = summarize_call_brief(payload)["result_summary"]
        overview["constructions"] = [_brief_fields(item, (
            "observation_id", "citation", "reference_id", "sources", "admission_tier", "warnings",
            "needs_comparison_review",
        )) for item in overview.get("constructions", [])]
        compact = {**summary, "result_summary": overview, "inspection": {
            "projection_only": True, "detail_available": True, "summary_truncated": True,
            "hint": "Inspect result.constructions for full bond sets, source structures and route context.",
        }}
        if size(compact) <= 16000:
            return compact
    if payload.get("operation") == "find_synthesis_precedents":
        # A long structure or procedure preview must not hide the source IDs.
        overview = summarize_call_brief(payload)["result_summary"]
        overview.pop("hits", None)
        overview.pop("hit_page", None)
        compact = {**summary, "result_summary": overview, "inspection": {
            "projection_only": True, "detail_available": True, "summary_truncated": True,
            "hint": "Inspect result.hits for core evidence and result.route_connections for all saved leads.",
        }}
        if size(compact) <= 16000:
            return compact
    if payload.get("operation") == "compare_route_proposals":
        alternatives = payload.get("result", {}).get("alternatives", [])
        compact = {**summary, "result_summary": {
            "ranking": "not_performed", "shared_construction_coverage": payload["result"].get("shared_construction_coverage"),
            "alternatives": [{**_brief_fields(item, ("source_ref", "status", "step_count")), **_comparison_summary(item)}
                             for item in alternatives],
        }, "inspection": {"detail_available": True, "projection_only": True, "summary_truncated": True,
                          "hint": "Inspect alternatives and shared_constructions in the saved comparison."}}
        if size(compact) <= 16000:
            return compact
    source = payload.get("result", {})
    source = source if isinstance(source, Mapping) else {}
    result = {key: value for key, value in summary.items() if key not in {"result_summary", "inspection"}}
    event = dict(result.get("event", {}))
    refs = event.get("evidence_refs", [])
    event["evidence_refs"] = refs[:5]
    event["evidence_ref_count"] = len(refs)
    event["evidence_refs_omitted"] = max(0, len(refs) - 5)
    result["event"] = event
    result["result_summary"] = _brief_fields(source, (
        "status", "valid", "error", "compatible", "hard_conflicts", "warnings", "limitations",
        "execution_status", "experimental_feasibility", "coverage",
    ))
    result["inspection"] = {
        "projection_only": True, "detail_available": True, "summary_omitted": True,
        "serialized_byte_limit": 16000, "reason": "console_summary_budget",
        "hint": "Large result omitted. Inspect decision-critical gates, warnings and saved structures before relying on it.",
    }
    if proposals := summary.get("result_summary", {}).get("construction_proposals"):
        overview = result["result_summary"]
        overview["search_diagnostics"] = {
            "construction_diversity": summary["result_summary"]["search_diagnostics"]["construction_diversity"]
        }
        overview["construction_proposals"] = proposals
        overview["construction_proposals_omitted"] = len(source["strategies"]) - len(proposals)
        if displaced := summary["result_summary"].get("displaced_baseline"):
            overview["displaced_baseline"] = displaced
            overview["displaced_baseline_omitted"] = len(source["displaced_baseline"]) - len(displaced)
            if size(result) > 16000:
                del overview["displaced_baseline"]
                overview["displaced_baseline_omitted"] = len(source["displaced_baseline"])
        if size(result) > 16000:
            del overview["construction_proposals"]
            overview["construction_proposals_omitted"] = len(source["strategies"])
    if size(result) > 16000:
        result["result_summary"] = {
            key: value for key in ("status", "valid", "compatible", "execution_status")
            if (value := source.get(key)) is None or isinstance(value, bool)
            or isinstance(value, str) and len(value) <= 80
        }
        result["result_summary"].update({
            f"{key}_count": len(source[key]) for key in ("warnings", "hard_conflicts", "limitations")
            if isinstance(source.get(key), (list, tuple))
        })
        if isinstance(payload.get("error"), Mapping):
            result["error"] = {key: str(payload["error"].get(key, ""))[:500] for key in ("type", "message")}
    return result

def _brief_fields(
    source: Mapping[str, Any], keys: tuple[str, ...], *, _depth: int = 0,
) -> dict[str, Any]:
    """Bound nested values, keeping counts from the saved source and literal IDs."""
    selected: dict[str, Any] = {}
    for key in keys:
        if key not in source:
            continue
        value = source[key]
        if key == "error" and value is None:
            continue
        if key in {"warnings", "cautions", "limitations"} and value in ([], (), None):
            continue
        if isinstance(value, str):
            # Structure strings and evidence locators must stay usable. If even
            # this larger bound is exceeded, explicitly label the partial text.
            literal = key.endswith(("smiles", "_id", "_ref", "_url", "_uri")) or key in {"expression", "query"}
            limit = 2000 if literal else 180
            selected[key] = value[:limit] + ("…" if len(value) > limit else "")
            if len(value) > limit:
                selected[f"{key}_truncated"] = True
        elif isinstance(value, (list, tuple)):
            if key.endswith(("smiles", "_ids", "_refs")):
                selected[key] = [item[:2000] + ("…" if len(item) > 2000 else "")
                                 if isinstance(item, str) else _brief_value(item, _depth + 1)
                                 for item in value[:3]]
                if any(isinstance(item, str) and len(item) > 2000 for item in value[:3]):
                    selected[f"{key}_truncated"] = True
            else:
                selected[key] = [_brief_value(item, _depth + 1) for item in value[:3]]
            if len(value) > 3:
                selected[f"{key}_count"] = len(value)
        elif isinstance(value, Mapping):
            selected[key] = _brief_value(value, _depth + 1)
            if len(value) > 5:
                selected[f"{key}_field_count"] = len(value)
        else:
            selected[key] = value
    return selected

def _comparison_summary(item: Mapping[str, Any]) -> dict[str, Any]:
    evidence = item.get("step_evidence", {})
    summary = evidence.get("summary", {})
    result = {"step_evidence": {"status": evidence.get("status", "not_recorded"),
                                **_brief_fields(summary, tuple(summary))}}
    if item.get("input_review"):
        result["input_review"] = item["input_review"]
    return result


def _brief_constructions(inventory: Mapping[str, Any]) -> dict[str, Any]:
    result = _brief_fields(inventory, ("construction_coverage", "leaf_smiles", "unresolved_construction_step_ids"))
    if "key_constructions" in inventory:
        bonds = inventory["key_constructions"]
        result["key_construction_count"] = len(bonds)
        result["key_constructions"] = [_brief_bond(bond) for bond in bonds[:3]]
    return result


def _brief_bond(bond: Mapping[str, Any]) -> dict[str, Any]:
    result = _brief_fields(bond, (
        "step_id", "bond_id", "elements", "bond_type", "target_atom_indices", "projection_basis",
        "locally_matched_step_ids", "occurrences",
    ))
    if "equivalent_target_atom_pairs" in bond:
        pairs = bond["equivalent_target_atom_pairs"]
        result["equivalent_target_atom_pairs"] = pairs[:3]
        result["equivalent_site_count"] = len(pairs)
    return result


def _brief_step_review(review: Mapping[str, Any]) -> dict[str, Any]:
    result = _brief_fields(review, ("step_id", "structural_status", "recipe_status", "recipe_conflicts"))
    if "cited_reconstruction" in review:
        result["cited_reconstruction"] = _brief_fields(review["cited_reconstruction"], ("status", "validation_warnings"))
    if "exact_experiments" in review:
        exact = review["exact_experiments"]
        result["exact_experiments"] = {
            **_brief_fields(exact, ("status", "lookup_complete", "truncated")),
            "displayed_count": len(exact["records"]),
        }
    if review.get("stages"):
        result["stages"] = [
            {**_brief_fields(stage, ("step_id", "structural_status", "operator_support", "basis")),
             "precedent": _brief_fields(stage["precedent"], ("status", "grade", "measured_evidence_status"))}
            for stage in review["stages"]
        ]
    compatibility = review.get("compatibility", {})
    result["compatibility"] = {
        "checks": {name: _brief_fields(check, ("status",) if check.get("status") == "pass" else ("status", "summary"))
                   for name, check in compatibility.get("checks", {}).items()},
        **_brief_fields(compatibility, ("alerts",)),
    }
    geometry = compatibility.get("checks", {}).get("migration_geometry")
    if isinstance(geometry, Mapping):
        result["compatibility"]["checks"]["migration_geometry"] = _brief_fields(geometry, _MIGRATION_GEOMETRY)
    precedent = review.get("precedent", {})
    summary = _brief_fields(precedent, (
        "status", "reason", "missing_indexes", "unverified_gates", "grade", "measured_evidence_status",
        "candidate_truncated", "evidence_rank",
    ))
    if isinstance(precedent.get("enhanced"), Mapping):
        enhanced = precedent["enhanced"]
        summary["enhanced"] = _brief_fields(enhanced, (
            "evidence_rank", "experimental_outcome", "transferability", "promotion", "reasons",
            "positive_source_group_count", "adverse_observation_count", "candidate_truncated",
        ))
        summary["enhanced"]["stereo"] = _brief_fields(enhanced["stereo"], ("status", "warnings"))
        for field in ("positive_match", "adverse_match"):
            if enhanced.get(field):
                summary["enhanced"][field] = _brief_fields(enhanced[field], (
                    "reference_id", "observation_id", "reaction_id", "outcome", "source_yield_pct",
                ))
    if isinstance(precedent.get("support_counts"), Mapping):
        summary["support_counts"] = _brief_fields(precedent["support_counts"], (
            "comparable_observation_count", "supporting_source_group_count", "zero_yield_count", "low_yield_count",
            "trace_count", "at_or_above_threshold_yield_count", "unknown_yield_count",
        ))
    for key in CLOSEST_MATCH_FIELDS:
        if key not in precedent:
            continue
        match = precedent[key]
        if not isinstance(match, Mapping):
            summary[key] = None
            continue
        closest = _brief_fields(match, (
            "reaction_id", "reference_id", "observation_id", "source_group_id", "level",
            "source_yield_pct", "outcome", "contributes_to_support", "yield_measurement_bases", "yield_attribution",
        ))
        # Keep the second copy of the same observation short in the console.
        if key != "closest_match" and match == precedent.get("closest_match"):
            summary[key] = closest
            continue
        closest.update(_brief_fields(match, ("reaction_smiles", "differences", "difference_count")))
        closest["context"] = _brief_fields(match.get("context", {}), (
            "status", "reverse_status", "minimum_partner_similarity", "missing", "unresolved", "source_only",
            "source_unresolved", "missing_count", "unresolved_count", "source_only_count", "source_unresolved_count",
        ))
        summary[key] = closest
    result["precedent"] = summary
    return result


def _brief_value(value: Any, depth: int) -> Any:
    """Bound arbitrary nested payloads inside explicitly selected brief fields."""
    if isinstance(value, str):
        return value[:180] + ("…" if len(value) > 180 else "")
    if isinstance(value, (Mapping, list, tuple)) and depth >= 3:
        return {"summary_omitted": True, "item_count": len(value)}
    if isinstance(value, Mapping):
        keys = tuple(key for key in islice(value, 5) if isinstance(key, str) and len(key) <= 80)
        result = _brief_fields(value, keys, _depth=depth)
        if len(value) > len(keys):
            result["omitted_field_count"] = len(value) - len(keys)
        return result
    if isinstance(value, (list, tuple)):
        return {"preview": [_brief_value(item, depth + 1) for item in value[:3]], "item_count": len(value)}
    return value

def _brief_recipe(recipe: Mapping[str, Any]) -> dict[str, Any]:
    """Show ingredients and reported operating fields, leaving provenance on disk."""
    groups = ("catalysts", "ligands", "bases", "acids", "oxidants", "reductants",
              "condensation_agents", "additives", "solvents", "other_components")
    components = [(group, index, item) for group in groups
                  for index, item in enumerate(recipe.get(group, [])) if isinstance(item, Mapping)]
    # An unresolved ingredient late in a long recipe must not disappear behind
    # six ordinary components. This orders the preview, not the recipe itself.
    components.sort(key=lambda entry: entry[2].get("identity_status") == "resolved" and not entry[2].get("warnings"))
    result = _brief_fields(recipe, (
        "temperature_c", "time_h", "concentration_m", "atmosphere", "declared_absences", "warnings",
    ))
    result = {key: value for key, value in result.items() if value is not None and value not in ([], ())}
    result["component_count"] = len(components)
    result["components"] = []
    for group, index, component in components[:6]:
        compact = _brief_fields(component, (
            "primary_role", "identity_status", "role_status", "warnings",
        ))
        compact.update(_brief_fields({"name": component.get("canonical_name") or component.get("raw_identifier")}, ("name",)))
        compact["saved_path"] = [group, index]
        if component.get("amount") is not None:
            compact.update(_brief_fields(component, ("amount", "amount_unit", "quantity_status")))
        result["components"].append(compact)
    if len(components) > 6:
        result["omitted_component_count"] = len(components) - 6
    if recipe.get("stages"):
        result["stage_count"] = len(recipe["stages"])
        result["stage_details_omitted"] = True
    return result
