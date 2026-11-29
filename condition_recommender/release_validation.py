"""Compose machine and human release gates for the generic recommender."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, Mapping, Optional

from .calibration import load_generic_calibration_rules
from .chemist_review_adjudication import review_packet_matches_summary, valid_completed_chemist_review
from .evaluation_identity import file_sha256, identity_digest, retrieval_settings
from .evaluation_panel import panel_protocol


def _settings(report: Mapping[str, Any]) -> dict[str, Any]:
    return {k: v for k, v in (report.get("evaluation_identity") or {}).items() if k != "index_identity"}


def _verified_manifest(report: Mapping[str, Any]) -> bool:
    frozen = report.get("frozen_panel") or {}
    mode = (report.get("split") or {}).get("split_mode")
    path = frozen.get("manifest_path")
    if not path or not Path(path).is_file():
        return False
    manifest = _read(path)
    queries = ((manifest.get("splits") or {}).get(mode) or {}).get("query_ids")
    panel = Path(path).parent / "frozen_panel.sqlite"
    return bool(
        manifest.get("status") == "frozen_before_retrieval_outcomes" and isinstance(queries, list)
        and file_sha256(Path(path)) == frozen.get("manifest_sha256")
        and panel.is_file() and file_sha256(panel) == manifest.get("panel_sha256")
        and all(manifest.get(key) == frozen.get(key)
                for key in ("panel_sha256", "partition", "source_identity", "protocol", "prior_exclusions"))
        and identity_digest(manifest.get("code_definition_sha256")) ==
            (report.get("evaluation_identity") or {}).get("code_definition_sha256")
        and identity_digest(queries) == frozen.get("query_ids_sha256")
        and len(queries) == (report.get("metrics") or {}).get("query_count")
    )


def _measured(metrics: Mapping[str, Any]) -> bool:
    total, covered, seen, recovered = (metrics.get(key) for key in (
        "query_count", "covered_query_count", "seen_recipe_query_count", "topk_recipe_match_count"))
    if not all(type(value) is int for value in (total, covered, seen, recovered)):
        return False
    return (0 < covered <= total and 0 < seen <= total and 0 <= recovered <= min(covered, seen)
            and metrics.get("coverage_rate") == round(covered / total, 6)
            and metrics.get("topk_recipe_recovery_rate") == round(recovered / total, 6))


def _quality_comparison(report: Mapping[str, Any], baseline: Mapping[str, Any]) -> bool:
    """Apply the versioned loss limits to identical, measured frozen queries."""
    frozen = report.get("frozen_panel") or {}
    actual = report.get("metrics") or {}
    prior = baseline.get("metrics") or {}
    protocol = panel_protocol()
    if (frozen.get("protocol") != protocol or frozen != baseline.get("frozen_panel")
            or not _verified_manifest(report)
            or report.get("split") != baseline.get("split")
            or (report.get("evaluation_identity") or {}).get("index_identity")
                != (baseline.get("evaluation_identity") or {}).get("index_identity")
            or _settings(report) != {**_settings(baseline), "engine": "shared_core"}
            or _settings(baseline).get("engine") != "baseline"
            or not all(_measured(value) for value in (actual, prior))
            or any(actual[key] != prior[key] for key in ("query_count", "seen_recipe_query_count"))
            or any((item.get("parameters") or {}).get("top_k") != protocol["top_k"]
                   for item in (report, baseline))):
        return False
    return all(actual[metric] + protocol[limit] + 1e-12 >= prior[metric]
               for metric, limit in (("coverage_rate", "maximum_coverage_loss"),
                                      ("topk_recipe_recovery_rate", "maximum_top5_recipe_recovery_loss")))


def _read(path: str | Path) -> Dict[str, Any]:
    value = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(value, dict):
        raise ValueError(f"Release artifact is not a JSON object: {path}")
    return value


def _promoted_calibration(calibration: Mapping[str, Any], settings: Mapping[str, Any]) -> bool:
    rules = load_generic_calibration_rules()
    development = calibration.get("development_identity") or {}
    validation = calibration.get("evaluation_identity") or {}
    metrics = calibration.get("validation_metrics") or {}
    selected = metrics.get("selected") or {}
    current = metrics.get("current") or {}
    return bool(
        calibration.get("promoted") is True and calibration.get("promotion_reasons") == []
        and calibration.get("calibration_definition_id") == rules["definition_id"]
        and development.get("index_identity") and development["index_identity"] != validation.get("index_identity")
        and {k: v for k, v in development.items() if k != "index_identity"} == settings
        and all(_measured(row) for row in (selected, current))
        and selected["seen_recipe_query_count"] >= rules["minimum_seen_recipe_queries"]
        and selected["query_count"] == current["query_count"]
        and selected["seen_recipe_query_count"] == current["seen_recipe_query_count"]
        and selected.get("hard_incompatible_recommendation_count") == 0
        and selected["coverage_rate"] + rules["maximum_coverage_drop"] >= current["coverage_rate"]
        and all(type(row.get("seen_recipe_top1_recovery_rate")) in (float, int)
                and 0 <= row["seen_recipe_top1_recovery_rate"] <= 1 for row in (selected, current))
        and selected["seen_recipe_top1_recovery_rate"] + rules["maximum_seen_top1_drop"]
            >= current["seen_recipe_top1_recovery_rate"]
    )


def build_release_readiness_report(
    conversion_report_path: str | Path,
    index_integrity_path: str | Path,
    grouped_evaluation_path: str | Path,
    scaffold_evaluation_path: str | Path,
    untouched_evaluation_path: str | Path,
    calibration_report_path: str | Path,
    output_path: str | Path,
    *,
    chemist_review_summary_path: Optional[str | Path] = None,
    baseline_evaluation_paths: Mapping[str, str | Path] | None = None,
) -> Dict[str, Any]:
    """Validate required artifacts without converting review into model evidence."""
    conversion = _read(conversion_report_path)
    index = _read(index_integrity_path)
    grouped = _read(grouped_evaluation_path)
    scaffold = _read(scaffold_evaluation_path)
    untouched = _read(untouched_evaluation_path)
    calibration = _read(calibration_report_path)
    review = (
        _read(chemist_review_summary_path)
        if chemist_review_summary_path is not None
        else None
    )
    reports = {"grouped": grouped, "scaffold": scaffold, "untouched": untouched}
    baselines = {name: _read(path) for name, path in (baseline_evaluation_paths or {}).items()}
    settings = _settings(untouched)
    panels = {name: value.get("frozen_panel") or {} for name, value in reports.items()}
    untouched_exclusions = {item.get("index_identity") for item in panels["untouched"].get("prior_exclusions", [])}
    previous_indexes = {(report.get("evaluation_identity") or {}).get("index_identity") for report in (grouped, scaffold)}
    previous_indexes.update((calibration.get(key) or {}).get("index_identity")
                            for key in ("evaluation_identity", "development_identity"))
    runtime = retrieval_settings()
    def zero(report: Mapping[str, Any], section: str, key: str) -> bool:
        value = (report.get(section) or {}).get(key)
        return type(value) is int and value == 0

    gates = {
        "conversion_complete": (
            int(conversion.get("failed_shard_count") or 0) == 0
            and int(conversion.get("input_row_count") or 0)
            == int(conversion.get("output_row_count") or -1)
            and bool((conversion.get("integrity") or {}).get("valid"))
        ),
        "index_integrity": bool(index.get("valid")),
        "current_shared_engine_and_definitions": bool(settings == runtime
            and all(_settings(report) == settings for report in (*reports.values(), calibration))),
        "frozen_source_matches_index": bool(index.get("index_id")
            and all(panel.get("source_identity") == index["index_id"] for panel in panels.values())),
        "partitions_verified": (
            panels["grouped"].get("partition") == panels["scaffold"].get("partition") == "development"
            and panels["untouched"].get("partition") == "untouched"
            and None not in previous_indexes and previous_indexes <= untouched_exclusions
            and (untouched.get("evaluation_identity") or {}).get("index_identity") not in previous_indexes
            and (grouped.get("split") or {}).get("split_mode") == "grouped_random"
            and (scaffold.get("split") or {}).get("split_mode") == "scaffold_disjoint"
        ),
        "frozen_quality_limits_met": all(_quality_comparison(report, baselines.get(name, {}))
                                         for name, report in reports.items()),
        "reference_reaction_leakage_zero": all(
            zero(report, "split", key) for report in reports.values() for key in (
                "leakage_group_count", "reference_overlap_count", "canonical_reaction_overlap_count",
                "mapping_equivalence_overlap_count")),
        "strict_scaffold_leakage_zero": zero(scaffold, "split", "scaffold_overlap_count"),
        "hard_incompatible_recommendations_zero": all(
            zero(report, "metrics", "hard_incompatible_recommendation_count") for report in reports.values()),
        "sample_calibration_promoted": _promoted_calibration(calibration, runtime),
        "untouched_test_executed": type((untouched.get("metrics") or {}).get("query_count")) is int
            and untouched["metrics"]["query_count"] > 0,
    }
    machine_ready = all(gates.values())
    reviewed_index = ((review or {}).get("evaluation_identity") or {}).get("index_identity")
    human_review_complete = bool(review and valid_completed_chemist_review(review) and review_packet_matches_summary(review)
        and _settings(review) == runtime
        and reviewed_index in untouched_exclusions and any(
            reviewed_index == (reports[name].get("evaluation_identity") or {}).get("index_identity")
            and review.get("index_sha256") == panels[name].get("panel_sha256") and _verified_manifest(reports[name])
            for name in ("grouped", "scaffold")))
    report: Dict[str, Any] = {
        "schema_version": "1.1",
        "artifact_type": "generic_recommender_release_readiness",
        "machine_release_ready": machine_ready,
        "production_release_ready": machine_ready and human_review_complete,
        "gates": gates,
        "human_review": {
            "summary_supplied": review is not None,
            "complete_without_systematic_defect": human_review_complete,
        },
        "supported_scope": {
            "indexed_transformation_class_counts": index.get(
                "transformation_class_counts", {}
            ),
            "indexed_named_family_counts": index.get(
                "named_family_counts", {}
            ),
            "indexed_reaction_scope_counts": index.get(
                "reaction_scope_counts", {}
            ),
        },
        "abstaining_scope": {
            "admission_reason_counts": conversion.get(
                "admission_reason_counts", {}
            ),
            "ineligible_record_count": (
                conversion.get("index_eligibility_counts", {}).get(
                    "ineligible", 0
                )
            ),
            "review_only_record_count": (
                conversion.get("index_eligibility_counts", {}).get(
                    "review_only", 0
                )
            ),
        },
        "untouched_test_metrics": untouched.get("metrics", {}),
        "definition_versions": untouched.get("definition_versions", {}),
        "artifact_paths": {
            "conversion_report": str(Path(conversion_report_path)),
            "index_integrity": str(Path(index_integrity_path)),
            "grouped_evaluation": str(Path(grouped_evaluation_path)),
            "scaffold_evaluation": str(Path(scaffold_evaluation_path)),
            "untouched_evaluation": str(Path(untouched_evaluation_path)),
            "baseline_evaluations": {name: str(path) for name, path in (baseline_evaluation_paths or {}).items()},
            "calibration_report": str(Path(calibration_report_path)),
            "chemist_review_summary": (
                str(Path(chemist_review_summary_path))
                if chemist_review_summary_path is not None
                else None
            ),
        },
    }
    destination = Path(output_path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    return report


__all__ = ["build_release_readiness_report"]
