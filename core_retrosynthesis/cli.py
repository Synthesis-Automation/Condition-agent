"""CLI for core-derived retrosynthesis and paired evaluation."""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from dataclasses import asdict
from itertools import islice
from pathlib import Path
from typing import Any, Dict, Iterable, Iterator, Optional, Sequence

from cas_tools import open_stock_lookup
from cas_tools.stock_check import StockChecker, StockSources
from .baselines.cx_rdchiral import load_library as load_baseline_library

from .comparison import run_comparison
from .condition_ranking import (
    rank_retrosynthesis_candidates_with_conditions,
    recommend_retrosynthesis_conditions,
)
from .coupled_route_strategy import (
    mine_coupled_route_strategy_poc,
    write_coupled_route_strategy_report,
)
from .coupled_route_strategy_review import (
    load_coupled_route_strategy_report,
    write_coupled_route_strategy_html,
)
from .coupled_strategy_search import (
    compare_coupled_strategy_policies,
    write_coupled_strategy_policy_comparison,
)
from .coupled_strategy_evaluation import (
    CoupledStrategyEvaluationConfig,
    build_frozen_v1_heldout_panel,
    build_v1_operator_pair_inventory,
    load_frozen_v1_heldout_panel,
    run_v1_coupled_strategy_evaluation,
    write_frozen_v1_heldout_panel,
    write_v1_coupled_strategy_evaluation,
)
from .composite_actions import (
    build_composite_strategy_catalog, load_composite_strategy_catalog,
    save_composite_strategy_catalog, search_composite_actions,
)
from .coupled_strategy_evaluation_review import (
    write_v1_coupled_strategy_evaluation_html,
)
from .diverse_benchmark import (
    load_diverse_rows,
    load_stress_rows,
    run_diverse_benchmark,
)
from .ensemble import disconnect_ensemble
from .coverage_audit import audit_operator_library_coverage
from .core_admission import CORE_ADMISSION_POLICY_NAMES
from .external_proposal_assessment import ExternalProposalAssessmentLimits
from .external_proposal_review import write_external_route_assessment_review
from .external_route_admission import (
    ExternalRouteProposal,
    assess_external_route_proposal,
)
from .full_scale import FullScaleBuildConfig, build_full_scale_operator_library
from .forward_assessment import build_forward_library_from_generic
from .generic_library import load_generic_library
from .generic_search import (
    disconnect_generic_target,
    disconnect_generic_target_detailed,
    disconnect_operator_ladder,
)
from .html_report import DEFAULT_METHODS, write_comparison_html
from .library import build_library, load_library, save_library
from .multistep import plan_multistep_routes
from .latent_route_portfolio import (
    build_dataset_latent_portfolio_review,
    plan_baseline_preserving_latent_portfolio,
    write_dataset_latent_portfolio_review,
    write_latent_route_portfolio,
)
from .multistep_dataset_evaluation import (
    MultistepDatasetEvaluationConfig,
    build_multistep_dataset_evaluation,
    write_multistep_dataset_evaluation,
)
from .partition_landscape import build_operator_partition_landscape
from .partition_assessment import assess_partition_realizations
from .partition_assessment_review import (
    write_partition_assessment_review,
    write_partition_blind_review_packet,
)
from .partition_dataset_review import (
    DEFAULT_PARTITION_DATASET_REVIEW_SEED,
    build_partition_dataset_review,
    write_partition_dataset_review,
)
from .partition_realization import (
    PartitionRealizationConfig,
    PartitionRealizationResult,
    realize_synthetic_partition,
)
from .partition_review import write_partition_landscape_review
from .synthetic_partition import SyntheticPartitionLandscape
from .operator_benchmark import (
    load_operator_rows,
    run_operator_coverage_benchmark,
)
from .operator_coverage_comparison import (
    build_root_operator_coverage_comparison,
    write_operator_coverage_comparison,
)
from .precedent_route_expansion import run_precedent_route_expansion_poc
from .precedent_route_expansion_review import (
    write_precedent_route_expansion_html,
)
from .route_curation import RouteSubsetPolicy, curate_route_subset
from .route_conversion import (
    DEFAULT_OBSERVED_ROUTE_DATASET_ID,
    DEFAULT_OBSERVED_ROUTE_SAMPLE_SEED,
    convert_observed_route_corpus,
)
from .route_state_learning import (
    LiteratureRouteActionSelector,
    LiteratureRouteOrderingGuidance,
    load_route_state_learning_catalog,
    mine_route_state_learning_catalog,
    save_route_state_learning_catalog,
    write_route_state_learning_html,
)
from .route_core_conversion import (
    DEFAULT_ROUTE_CORE_SAMPLE_SEED,
    convert_route_core_corpus,
)
from .route_step_observations import extract_route_step_observations
from .round_trip_audit import audit_generic_round_trips
from .route_action_conversion import (
    DEFAULT_ROUTE_ACTION_SAMPLE_SEED,
    convert_route_action_corpus,
    iter_route_action_evaluations,
    merge_route_action_shards,
)
from .route_action_evaluation import RouteActionEvaluationConfig
from .route_action_policy import (
    load_route_action_policy,
    train_route_action_policy_from_replay,
)
from .route_policy_calibration import (
    RoutePolicyCalibrationConfig,
    build_route_policy_calibration_targets,
    calibrate_route_action_policy,
    save_route_policy_calibration,
)
from .multistep_panel_review import load_multistep_panel_targets
from .route_review import DEFAULT_ROUTE_REVIEW_SEED, write_route_review_html
from .route_core_review import (
    DEFAULT_ROUTE_CORE_REVIEW_SEED,
    write_route_core_review_html,
)
from .route_action_review import (
    DEFAULT_ROUTE_ACTION_REVIEW_SEED,
    write_route_action_review_html,
)
from .search import disconnect_target
from .sources import LIBRARY_MODES, iter_library_rows, resolve_library_mode


def _format_elapsed(seconds: object) -> str:
    value = max(0, int(float(seconds or 0)))
    hours, remainder = divmod(value, 3600)
    minutes, remaining_seconds = divmod(remainder, 60)
    return f"{hours:02d}:{minutes:02d}:{remaining_seconds:02d}"


def _print_build_progress(event: Dict[str, Any]) -> None:
    """Write compact full-build progress without contaminating JSON stdout."""

    phase = str(event.get("phase") or "unknown")
    elapsed = _format_elapsed(event.get("elapsed_seconds"))
    completed = int(event.get("completed_shards") or 0)
    total = int(event.get("total_shards") or event.get("source_shards") or 0)
    percent = 100.0 * completed / total if total else 0.0
    rows = int(event.get("source_rows") or 0)
    if phase == "compile":
        accepted = int(event.get("accepted_observations") or 0)
        reused = int(event.get("reused_shards") or 0)
        active = int(event.get("active_shards") or 0)
        queued = int(event.get("queued_shards") or 0)
        newly_completed = int(event.get("newly_completed_shards") or 0)
        newly_reused = int(event.get("newly_reused_shards") or 0)
        prefix = (
            f"[compile] {completed}/{total} shards ({percent:.1f}%), "
            f"{rows:,} completed rows, {accepted:,} accepted, {reused} reused"
        )
        if newly_completed > newly_reused or completed == total:
            rate = rows / max(1.0, float(event.get("elapsed_seconds") or 0))
            message = (
                f"{prefix}, completed-output average {rate:.1f} rows/s, "
                f"{active} active, {queued} queued, elapsed {elapsed}"
            )
        else:
            message = (
                f"{prefix}, {active} active, {queued} queued, elapsed {elapsed}"
            )
    elif phase == "merge":
        templates = int(event.get("template_count") or 0)
        message = (
            f"[merge] {completed}/{total} shards ({percent:.1f}%), "
            f"{rows:,} rows, {templates:,} templates, elapsed {elapsed}"
        )
    elif phase == "finalize":
        templates = int(event.get("template_count") or 0)
        message = (
            f"[finalize] calculating support and index for "
            f"{templates:,} templates, elapsed {elapsed}"
        )
    else:
        accepted = int(event.get("accepted_observations") or 0)
        templates = int(event.get("template_count") or 0)
        message = (
            f"[complete] {rows:,} rows, {accepted:,} accepted, "
            f"{templates:,} templates, elapsed {elapsed}"
        )
    print(message, file=sys.stderr, flush=True)


def _add_library_mode_argument(command: argparse.ArgumentParser) -> None:
    command.add_argument(
        "--library-mode",
        choices=LIBRARY_MODES,
        default="full",
        help=(
            "recommendation-library mode when SOURCE contains full/ and "
            "compact/ directories (default: full)"
        ),
    )


def _source_reaction_pair(value: str) -> tuple[str, str]:
    first, separator, second = value.partition(",")
    if not separator or not first.strip() or not second.strip():
        raise argparse.ArgumentTypeError(
            "reaction pair must be FIRST_SOURCE_ID,SECOND_SOURCE_ID"
        )
    return first.strip(), second.strip()


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Chemistry-first, type-agnostic retrosynthesis"
    )
    commands = parser.add_subparsers(dest="command", required=True)

    build = commands.add_parser("build-library", help="compile a core library")
    build.add_argument("source")
    build.add_argument("output")
    build.add_argument("--include", action="append", default=[])
    build.add_argument("--level", action="append", choices=("L1", "L2"))
    build.add_argument("--max-rows", type=int)
    build.add_argument("--max-rows-per-include", type=int)
    build.add_argument("--max-precedents-per-template", type=int, default=8)
    _add_library_mode_argument(build)

    disconnect = commands.add_parser(
        "disconnect",
        help="generate core-derived precursors for one target",
    )
    disconnect.add_argument("library")
    disconnect.add_argument("target")
    disconnect.add_argument("--bond", action="append", choices=("C-N", "C-O", "C-S"))
    disconnect.add_argument("--level", action="append", choices=("L1", "L2"))
    disconnect.add_argument("--max-templates", type=int, default=250)
    disconnect.add_argument("--max-candidates-to-validate", type=int, default=50)
    disconnect.add_argument("--top-k", type=int, default=20)
    disconnect.add_argument("--concise", action="store_true")
    disconnect.add_argument("--no-context", action="store_true")
    disconnect.add_argument("--skip-forward-validation", action="store_true")

    ensemble = commands.add_parser(
        "disconnect-ensemble",
        help="use the RDChiral baseline with contextual L1 fallback",
    )
    ensemble.add_argument("baseline_library")
    ensemble.add_argument("core_library")
    ensemble.add_argument("target")
    ensemble.add_argument("--bond", action="append", choices=("C-N", "C-O", "C-S"))
    ensemble.add_argument("--top-k", type=int, default=20)
    ensemble.add_argument("--max-candidates-to-validate", type=int, default=50)
    ensemble.add_argument("--concise", action="store_true")
    ensemble.add_argument("--skip-forward-validation", action="store_true")

    compare = commands.add_parser(
        "compare",
        help="build both methods and evaluate a held-out reference split",
    )
    compare.add_argument("source")
    compare.add_argument("output_directory")
    compare.add_argument("--include", action="append", default=[])
    compare.add_argument("--max-rows", type=int)
    compare.add_argument("--max-rows-per-include", type=int)
    compare.add_argument("--test-fraction", type=float, default=0.2)
    compare.add_argument("--top-k", type=int, default=10)
    compare.add_argument("--max-test-targets", type=int)
    compare.add_argument("--max-candidates-to-validate", type=int, default=20)
    _add_library_mode_argument(compare)

    diverse = commands.add_parser(
        "compare-diverse",
        help="evaluate generic operators across diverse edit archetypes",
    )
    diverse.add_argument("source")
    diverse.add_argument("output_directory")
    diverse.add_argument("--max-rows-per-cohort", type=int, default=200)
    diverse.add_argument("--test-fraction", type=float, default=0.2)
    diverse.add_argument("--max-targets-per-transformation", type=int, default=10)
    diverse.add_argument("--top-k", type=int, default=10)
    diverse.add_argument("--max-candidates-to-validate", type=int, default=30)
    _add_library_mode_argument(diverse)

    stress = commands.add_parser(
        "compare-stress",
        help="stress-test C-C coupling and conjugate-addition site selection",
    )
    stress.add_argument("source")
    stress.add_argument("output_directory")
    stress.add_argument("--max-rows-per-cohort", type=int, default=1_000)
    stress.add_argument("--test-fraction", type=float, default=0.25)
    stress.add_argument("--max-targets-per-transformation", type=int, default=50)
    stress.add_argument("--top-k", type=int, default=10)
    stress.add_argument("--max-candidates-to-validate", type=int, default=75)
    _add_library_mode_argument(stress)

    operators = commands.add_parser(
        "compare-operators",
        help="mine unrestricted graph operators and benchmark coverage",
    )
    operators.add_argument("source")
    operators.add_argument("output_directory")
    operators.add_argument("--max-rows", type=int, default=1_000)
    operators.add_argument("--test-fraction", type=float, default=0.25)
    operators.add_argument("--max-targets", type=int, default=80)
    operators.add_argument("--max-targets-per-operator", type=int, default=3)
    operators.add_argument("--top-k", type=int, default=25)
    operators.add_argument("--max-templates", type=int, default=500)
    operators.add_argument("--max-candidates-to-validate", type=int, default=100)
    _add_library_mode_argument(operators)

    full_build = commands.add_parser(
        "build-operators-full",
        help="compile and merge a resumable data-derived operator library",
    )
    full_build.add_argument("source")
    full_build.add_argument("output_directory")
    full_build.add_argument("--max-shards", type=int)
    full_build.add_argument("--max-rows-per-shard", type=int)
    full_build.add_argument("--max-precedents-per-template", type=int, default=8)
    full_build.add_argument("--workers", type=int, default=1)
    full_build.add_argument("--progress-interval", type=float, default=30.0)
    full_build.add_argument("--quiet-progress", action="store_true")
    full_build.add_argument("--skip-l0", action="store_true")
    full_build.add_argument("--force", action="store_true")
    full_build.add_argument(
        "--core-admission-policy",
        choices=CORE_ADMISSION_POLICY_NAMES,
        default="pass_only",
        help="core-quality policy; validated_departures is experimental",
    )
    _add_library_mode_argument(full_build)

    round_trip_audit = commands.add_parser(
        "audit-operator-round-trips",
        help="compile selected observations and report per-level source recovery",
    )
    round_trip_audit.add_argument("source")
    round_trip_audit.add_argument("output_json")
    round_trip_audit.add_argument(
        "--reaction-id",
        action="append",
        required=True,
    )
    round_trip_audit.add_argument(
        "--core-admission-policy",
        choices=CORE_ADMISSION_POLICY_NAMES,
        default="pass_only",
    )

    coverage_audit = commands.add_parser(
        "audit-operator-coverage",
        help="attribute held-out coverage misses to exact pipeline stages",
    )
    coverage_audit.add_argument("library")
    coverage_audit.add_argument("source")
    coverage_audit.add_argument("output_directory")
    coverage_audit.add_argument("--max-rows", type=int, default=1_000)
    coverage_audit.add_argument("--top-k", type=int, default=25)
    coverage_audit.add_argument("--max-templates", type=int, default=500)
    coverage_audit.add_argument(
        "--max-candidates-to-validate",
        type=int,
        default=100,
    )
    _add_library_mode_argument(coverage_audit)

    generic = commands.add_parser(
        "disconnect-generic",
        help="apply a structurally diverse generic template library",
    )
    generic.add_argument("library")
    generic.add_argument("target")
    generic.add_argument("--transformation", action="append")
    generic.add_argument(
        "--level",
        action="append",
        choices=("RDCHIRAL", "L0", "L1", "L2"),
    )
    generic.add_argument("--top-k", type=int, default=20)
    generic.add_argument("--max-candidates-to-validate", type=int, default=50)
    generic.add_argument("--concise", action="store_true")
    generic.add_argument("--no-context", action="store_true")
    generic.add_argument("--diversify-sites", action="store_true")

    operator_search = commands.add_parser(
        "disconnect-operators",
        help="apply data-derived operators with L2-to-L1-to-L0 fallback",
    )
    operator_search.add_argument("library")
    operator_search.add_argument("target")
    operator_search.add_argument("--top-k", type=int, default=20)
    operator_search.add_argument("--max-templates", type=int, default=500)
    operator_search.add_argument(
        "--max-candidates-to-validate",
        type=int,
        default=100,
    )
    operator_search.add_argument("--concise", action="store_true")
    operator_search.add_argument("--no-context", action="store_true")
    operator_search.add_argument("--skip-l0", action="store_true")
    operator_search.add_argument(
        "--no-diversity",
        action="store_true",
        help=(
            "disable hierarchical SITE1/SYN1/REAL1 ranking and "
            "operator/site/synthon diversity for an ablation"
        ),
    )
    operator_search.add_argument(
        "--no-hierarchical-ranking",
        action="store_true",
        help="retain legacy diversity ranking without SITE1/SYN1/REAL1 evidence",
    )
    operator_search.add_argument(
        "--diagnostics",
        action="store_true",
        help="include retrieval and validation stage counters",
    )
    operator_search.add_argument(
        "--condition-index",
        help=(
            "generic condition index used to enrich and rerank verified "
            "retrosynthesis candidates"
        ),
    )
    operator_search.add_argument("--condition-top-k", type=int, default=3)
    operator_search.add_argument("--condition-minimum-pool-size", type=int)
    operator_search.add_argument(
        "--condition-unrestricted-fallback",
        action="store_true",
        help="allow review-core condition precedents when the index permits it",
    )
    operator_search.add_argument(
        "--condition-use-rxnmapper",
        action="store_true",
        help="use the configured external mapper for condition queries",
    )
    operator_search.add_argument(
        "--keep-retrosynthesis-order",
        action="store_true",
        help="attach condition evidence without condition-informed reranking",
    )

    partition_landscape = commands.add_parser(
        "partition-landscape",
        help="build a review-only role-neutral target partition landscape",
    )
    partition_landscape.add_argument("library")
    partition_landscape.add_argument("target")
    partition_landscape.add_argument("output_json")
    partition_landscape.add_argument("output_html")
    partition_landscape.add_argument("--minimum-k", type=int, default=1)
    partition_landscape.add_argument("--maximum-k", type=int, default=6)
    partition_landscape.add_argument("--top-k", type=int, default=24)
    partition_landscape.add_argument("--max-templates", type=int, default=500)
    partition_landscape.add_argument(
        "--max-candidates-to-validate",
        type=int,
        default=100,
    )
    partition_landscape.add_argument("--no-context", action="store_true")
    partition_landscape.add_argument("--skip-l0", action="store_true")
    partition_landscape.add_argument("--no-diversity", action="store_true")
    partition_landscape.add_argument(
        "--no-hierarchical-ranking",
        action="store_true",
    )

    partition_dataset_review = commands.add_parser(
        "render-partition-dataset-review",
        help="sample observed routes and render their K-way frontiers",
    )
    partition_dataset_review.add_argument("source_route_trees")
    partition_dataset_review.add_argument("output_json")
    partition_dataset_review.add_argument("output_html")
    partition_dataset_review.add_argument("--sample-size", type=int, default=10)
    partition_dataset_review.add_argument(
        "--seed",
        type=int,
        default=DEFAULT_PARTITION_DATASET_REVIEW_SEED,
    )
    partition_dataset_review.add_argument("--minimum-k", type=int, default=3)

    operator_coverage_comparison = commands.add_parser(
        "compare-root-operator-coverage",
        help="compare strict and guarded operator libraries on selected roots",
    )
    operator_coverage_comparison.add_argument("source_partition_review")
    operator_coverage_comparison.add_argument("strict_library")
    operator_coverage_comparison.add_argument("guarded_library")
    operator_coverage_comparison.add_argument("output_json")
    operator_coverage_comparison.add_argument("output_html")
    operator_coverage_comparison.add_argument("--top-k", type=int, default=25)
    operator_coverage_comparison.add_argument(
        "--max-templates-to-apply", type=int, default=500
    )
    operator_coverage_comparison.add_argument(
        "--max-candidates-to-validate", type=int, default=100
    )
    operator_coverage_comparison.add_argument(
        "--lazy-validation", action="store_true"
    )

    multistep_dataset_evaluation = commands.add_parser(
        "evaluate-partition-review-routes",
        help="run bounded multistep searches for every partition-review target",
    )
    multistep_dataset_evaluation.add_argument("source_partition_review")
    multistep_dataset_evaluation.add_argument("library")
    multistep_dataset_evaluation.add_argument("stock_index")
    multistep_dataset_evaluation.add_argument("output_json")
    multistep_dataset_evaluation.add_argument("output_html")
    multistep_dataset_evaluation.add_argument(
        "--max-depth", type=int, choices=tuple(range(1, 7)), default=3
    )
    multistep_dataset_evaluation.add_argument(
        "--molecular-weight-threshold", type=float, default=150.0
    )
    multistep_dataset_evaluation.add_argument("--top-k-routes", type=int, default=3)
    multistep_dataset_evaluation.add_argument(
        "--per-step-top-k", type=int, default=3
    )
    multistep_dataset_evaluation.add_argument("--beam-width", type=int, default=8)
    multistep_dataset_evaluation.add_argument(
        "--widening-factor", type=int, default=1,
        help="validated action pool multiplier; 1 disables deferred widening",
    )
    multistep_dataset_evaluation.add_argument(
        "--max-expansions", type=int, default=15
    )
    multistep_dataset_evaluation.add_argument(
        "--max-templates", type=int, default=100
    )
    multistep_dataset_evaluation.add_argument(
        "--max-candidates-to-validate", type=int, default=25
    )
    multistep_dataset_evaluation.add_argument("--no-context", action="store_true")
    multistep_dataset_evaluation.add_argument("--skip-l0", action="store_true")
    multistep_dataset_evaluation.add_argument("--no-diversity", action="store_true")
    multistep_dataset_evaluation.add_argument(
        "--no-hierarchical-ranking", action="store_true"
    )
    multistep_dataset_evaluation.add_argument(
        "--allow-untyped-literature-terminals",
        action="store_true",
        help="accept legacy literature matches without source-role provenance",
    )
    multistep_dataset_evaluation.add_argument(
        "--route-state-catalog",
        help=(
            "optional train-only route-state catalogue for an ablation against "
            "the ordinary planner"
        ),
    )
    multistep_dataset_evaluation.add_argument(
        "--route-state-ordering",
        action="store_true",
        help="include experimental learned state ordering in the ablation",
    )

    partition_realization = commands.add_parser(
        "realize-partition",
        help="search validated routes for one partition from a landscape",
    )
    partition_realization.add_argument("library")
    partition_realization.add_argument("stock_index")
    partition_realization.add_argument("landscape_json")
    partition_realization.add_argument("partition_id")
    partition_realization.add_argument("output_json")
    partition_realization.add_argument(
        "--max-depth",
        type=int,
        choices=tuple(range(1, 7)),
        default=3,
    )
    partition_realization.add_argument(
        "--molecular-weight-threshold",
        type=float,
        default=150.0,
    )
    partition_realization.add_argument("--maximum-realizations", type=int, default=5)
    partition_realization.add_argument("--route-candidate-limit", type=int, default=20)
    partition_realization.add_argument("--per-step-top-k", type=int, default=8)
    partition_realization.add_argument("--beam-width", type=int, default=40)
    partition_realization.add_argument("--max-expansions", type=int, default=200)
    partition_realization.add_argument("--max-templates", type=int, default=300)
    partition_realization.add_argument(
        "--max-candidates-to-validate",
        type=int,
        default=50,
    )
    partition_realization.add_argument("--no-context", action="store_true")
    partition_realization.add_argument("--skip-l0", action="store_true")
    partition_realization.add_argument("--no-diversity", action="store_true")
    partition_realization.add_argument(
        "--no-hierarchical-ranking",
        action="store_true",
    )
    partition_realization.add_argument(
        "--route-action-policy",
        help="optional learned policy over already validated route actions",
    )
    partition_realization.add_argument(
        "--latent-state-portfolio",
        action="store_true",
        help=(
            "retain and fairly continue review-only route diversity across "
            "convergent, single-carrier, unary, and ring action classes"
        ),
    )

    partition_assessment = commands.add_parser(
        "assess-partition",
        help="attach review-only precedent, condition, and feasibility evidence",
    )
    partition_assessment.add_argument("library")
    partition_assessment.add_argument("realization_json")
    partition_assessment.add_argument("output_json")
    partition_assessment.add_argument("output_html")
    partition_assessment.add_argument("--precedent-limit", type=int, default=5)
    partition_assessment.add_argument("--condition-index")
    partition_assessment.add_argument("--condition-top-k", type=int, default=3)
    partition_assessment.add_argument("--condition-minimum-pool-size", type=int)
    partition_assessment.add_argument(
        "--condition-unrestricted-fallback",
        action="store_true",
    )
    partition_assessment.add_argument("--blind-review-packet")
    partition_assessment.add_argument("--blind-answer-key")
    partition_assessment.add_argument("--review-seed", type=int, default=47)

    external_route = commands.add_parser(
        "assess-external-route",
        help="validate a structured external route as review-only evidence",
    )
    external_route.add_argument("library")
    external_route.add_argument("proposal_json")
    external_route.add_argument("output_json")
    external_route.add_argument("output_html")
    external_route.add_argument("--maximum-operator-matches", type=int, default=20)
    external_route.add_argument("--maximum-precedent-matches", type=int, default=10)
    external_route.add_argument("--maximum-route-steps", type=int, default=40)
    external_route.add_argument(
        "--forward-audit",
        action="store_true",
        help="build the admitted forward view and challenge every supported step",
    )
    external_route.add_argument("--maximum-forward-operators", type=int, default=300)
    external_route.add_argument("--maximum-forward-products", type=int, default=20)
    external_route.add_argument("--condition-index")
    external_route.add_argument("--condition-top-k", type=int, default=3)
    external_route.add_argument("--condition-minimum-pool-size", type=int)
    external_route.add_argument(
        "--condition-unrestricted-fallback",
        action="store_true",
    )

    route_search = commands.add_parser(
        "plan-routes",
        help="search deterministic bounded retrosynthesis routes",
    )
    route_search.add_argument("library")
    route_search.add_argument("stock_index", nargs="?", help="Override one configured stock source")
    route_search.add_argument("target")
    route_search.add_argument("--max-depth", type=int, choices=tuple(range(1, 7)), default=3)
    stock_mode = route_search.add_mutually_exclusive_group()
    stock_mode.add_argument("--allow-supplier-purchase", action="store_true")
    stock_mode.add_argument("--local-stock-only", dest="allow_common_commercial", action="store_false",
                           help="Require a local stocking-list match for every endpoint")
    route_search.add_argument("--top-k-routes", type=int, default=5)
    route_search.add_argument("--per-step-top-k", type=int, default=5)
    route_search.add_argument("--widening-factor", type=int, default=1)
    route_search.add_argument("--beam-width", type=int, default=20)
    route_search.add_argument("--max-expansions", type=int, default=100)
    route_search.add_argument("--max-templates", type=int, default=300)
    route_search.add_argument("--max-candidates-to-validate", type=int, default=50)
    route_search.add_argument("--no-context", action="store_true")
    route_search.add_argument("--skip-l0", action="store_true")
    route_search.add_argument("--no-diversity", action="store_true")
    route_search.add_argument("--no-hierarchical-ranking", action="store_true")
    route_search.add_argument(
        "--route-action-policy",
        help="optional learned policy over already validated one-step actions",
    )
    route_search.add_argument(
        "--route-state-catalog",
        help=(
            "optional train-only literature catalogue for validated latent-state "
            "reservation"
        ),
    )
    route_search.add_argument(
        "--route-state-ordering",
        action="store_true",
        help=(
            "experimentally order valid states by learned operator sequences; "
            "requires --route-state-catalog"
        ),
    )

    latent_portfolio = commands.add_parser(
        "plan-latent-portfolio",
        help=(
            "preserve ordinary top routes and add a separate supported "
            "latent-state lane"
        ),
    )
    latent_portfolio.add_argument("library")
    latent_portfolio.add_argument("stock_index")
    latent_portfolio.add_argument("route_state_catalog")
    latent_portfolio.add_argument("target")
    latent_portfolio.add_argument("output_json")
    latent_portfolio.add_argument("output_html")
    latent_portfolio.add_argument("--max-depth", type=int, choices=(2, 3), default=3)
    latent_portfolio.add_argument(
        "--molecular-weight-threshold", type=float, default=150.0
    )
    latent_portfolio.add_argument("--top-k-routes", type=int, default=5)
    latent_portfolio.add_argument("--per-step-top-k", type=int, default=5)
    latent_portfolio.add_argument("--beam-width", type=int, default=20)
    latent_portfolio.add_argument("--max-expansions", type=int, default=100)
    latent_portfolio.add_argument("--max-templates", type=int, default=300)
    latent_portfolio.add_argument(
        "--max-candidates-to-validate", type=int, default=50
    )
    latent_portfolio.add_argument("--no-context", action="store_true")
    latent_portfolio.add_argument("--skip-l0", action="store_true")
    latent_portfolio.add_argument("--no-diversity", action="store_true")
    latent_portfolio.add_argument(
        "--no-hierarchical-ranking", action="store_true"
    )
    latent_portfolio.add_argument(
        "--allow-untyped-literature-terminals", action="store_true"
    )
    latent_portfolio.add_argument(
        "--route-state-ordering",
        action="store_true",
        help="also enable experimental operator-sequence ordering",
    )

    latent_dataset_review = commands.add_parser(
        "build-latent-portfolio-review",
        help=(
            "combine ordinary and state-search evaluations while preserving "
            "all baseline routes"
        ),
    )
    latent_dataset_review.add_argument("baseline_evaluation")
    latent_dataset_review.add_argument("exploratory_evaluation")
    latent_dataset_review.add_argument("route_state_catalog")
    latent_dataset_review.add_argument("output_json")
    latent_dataset_review.add_argument("output_html")

    route_curation = commands.add_parser(
        "curate-route-corpus",
        help="validate and extract a patent-disjoint multistep route corpus",
    )
    route_curation.add_argument("source_routes")
    route_curation.add_argument("output_jsonl")
    route_curation.add_argument("--manifest")
    route_curation.add_argument("--testset")
    route_curation.add_argument("--minimum-steps", type=int, default=3)
    route_curation.add_argument("--maximum-steps", type=int, default=6)
    route_curation.add_argument("--maximum-routes", type=int, default=5_000)
    route_curation.add_argument(
        "--allow-no-abstraction-reduction",
        action="store_true",
    )
    route_curation.add_argument("--overwrite", action="store_true")

    route_review = commands.add_parser(
        "render-route-review",
        help="render a random curated-route sample as self-contained HTML",
    )
    route_review.add_argument("source_routes")
    route_review.add_argument("output_html")
    route_review.add_argument("--sample-size", type=int, default=50)
    route_review.add_argument("--seed", type=int, default=DEFAULT_ROUTE_REVIEW_SEED)
    route_review.add_argument("--title", default="Random route review")
    route_review.add_argument(
        "--sequence-only",
        action="store_true",
        help="omit detailed retrosynthetic step panels",
    )

    route_conversion = commands.add_parser(
        "convert-route-trees",
        help="convert curated observed routes to the canonical tree schema",
    )
    route_conversion.add_argument("source_routes")
    route_conversion.add_argument("output_jsonl")
    route_conversion.add_argument("--manifest")
    route_conversion.add_argument(
        "--source-dataset-id",
        default=DEFAULT_OBSERVED_ROUTE_DATASET_ID,
    )
    route_conversion.add_argument("--sample-size", type=int)
    route_conversion.add_argument(
        "--seed",
        type=int,
        default=DEFAULT_OBSERVED_ROUTE_SAMPLE_SEED,
    )
    route_conversion.add_argument("--allow-rejections", action="store_true")
    route_conversion.add_argument("--overwrite", action="store_true")

    route_core = commands.add_parser(
        "build-route-cores",
        help="build minimized chemistry projections from canonical route trees",
    )
    route_core.add_argument("source_trees")
    route_core.add_argument("output_jsonl")
    route_core.add_argument("--manifest")
    route_core.add_argument("--sample-size", type=int)
    route_core.add_argument(
        "--seed",
        type=int,
        default=DEFAULT_ROUTE_CORE_SAMPLE_SEED,
    )
    route_core.add_argument("--allow-rejections", action="store_true")
    route_core.add_argument("--overwrite", action="store_true")
    route_core.add_argument("--workers", type=int, default=1)

    route_core_review = commands.add_parser(
        "render-route-core-review",
        help="render minimized route-core projections as self-contained HTML",
    )
    route_core_review.add_argument("source_route_cores")
    route_core_review.add_argument("output_html")
    route_core_review.add_argument("--sample-size", type=int, default=50)
    route_core_review.add_argument(
        "--seed",
        type=int,
        default=DEFAULT_ROUTE_CORE_REVIEW_SEED,
    )
    route_core_review.add_argument(
        "--title",
        default="Minimized route-core review",
    )

    route_step_observations = commands.add_parser(
        "extract-route-step-observations",
        help="extract patent-split one-step observations from multistep routes",
    )
    route_step_observations.add_argument("source_route_trees")
    route_step_observations.add_argument("source_route_cores")
    route_step_observations.add_argument("output_directory")
    route_step_observations.add_argument(
        "--minimum-reaction-count", type=int, default=2
    )

    route_action = commands.add_parser(
        "evaluate-route-actions",
        help="replay observed route steps through validated single-step search",
    )
    route_action.add_argument("source_trees")
    route_action.add_argument("operator_library")
    route_action.add_argument("output_jsonl")
    route_action.add_argument("--manifest")
    route_action.add_argument("--sample-size", type=int)
    route_action.add_argument(
        "--seed",
        type=int,
        default=DEFAULT_ROUTE_ACTION_SAMPLE_SEED,
    )
    route_action.add_argument("--top-k", type=int, default=25)
    route_action.add_argument("--max-templates-to-apply", type=int, default=500)
    route_action.add_argument(
        "--max-candidates-to-validate", type=int, default=100
    )
    route_action.add_argument("--minimum-candidates-per-level", type=int, default=0)
    route_action.add_argument("--no-context", action="store_true")
    route_action.add_argument("--skip-l0", action="store_true")
    route_action.add_argument("--no-diversity", action="store_true")
    route_action.add_argument("--no-hierarchical-ranking", action="store_true")
    route_action.add_argument("--lazy-validation", action="store_true")
    route_action.add_argument(
        "--labels-only",
        action="store_true",
        help="extract supervision facets without running candidate search",
    )
    route_action.add_argument("--workers", type=int, default=1)
    route_action.add_argument("--shard-count", type=int, default=1)
    route_action.add_argument("--shard-index", type=int, default=0)
    route_action.add_argument(
        "--resume",
        action="store_true",
        help="reuse an existing shard only after validating its manifest",
    )
    route_action.add_argument("--allow-rejections", action="store_true")
    route_action.add_argument("--overwrite", action="store_true")

    route_action_merge = commands.add_parser(
        "merge-route-action-shards",
        help="validate and merge a complete deterministic route-action shard set",
    )
    route_action_merge.add_argument("output_jsonl")
    route_action_merge.add_argument("shard_outputs", nargs="+")
    route_action_merge.add_argument("--manifest")
    route_action_merge.add_argument("--overwrite", action="store_true")

    route_action_review = commands.add_parser(
        "render-route-action-review",
        help="render promoted observed-action labels for chemist review",
    )
    route_action_review.add_argument("source_evaluations")
    route_action_review.add_argument("output_html")
    route_action_review.add_argument("--sample-size", type=int, default=100)
    route_action_review.add_argument(
        "--seed", type=int, default=DEFAULT_ROUTE_ACTION_REVIEW_SEED
    )
    route_action_review.add_argument(
        "--title", default="Promoted route-action label review"
    )

    route_policy = commands.add_parser(
        "train-route-action-policy",
        help="train a listwise multistep action policy from replay choices",
    )
    route_policy.add_argument("source_replay")
    route_policy.add_argument("output_model")
    route_policy.add_argument("--report")
    route_policy.add_argument("--overwrite", action="store_true")

    route_policy_calibration = commands.add_parser(
        "calibrate-route-action-policy",
        help="freeze learned policy influence using whole-route validation",
    )
    route_policy_calibration.add_argument("source_replay")
    route_policy_calibration.add_argument("library")
    route_policy_calibration.add_argument("stock_index")
    route_policy_calibration.add_argument("input_model")
    route_policy_calibration.add_argument("validation_panel")
    route_policy_calibration.add_argument("output_model")
    route_policy_calibration.add_argument("--report")
    route_policy_calibration.add_argument("--max-depth", type=int, default=3)
    route_policy_calibration.add_argument(
        "--molecular-weight-threshold", type=float, default=80.0
    )
    route_policy_calibration.add_argument("--top-k-routes", type=int, default=3)
    route_policy_calibration.add_argument("--per-step-top-k", type=int, default=4)
    route_policy_calibration.add_argument("--beam-width", type=int, default=15)
    route_policy_calibration.add_argument("--max-expansions", type=int, default=15)
    route_policy_calibration.add_argument("--max-templates", type=int, default=100)
    route_policy_calibration.add_argument(
        "--max-candidates-to-validate", type=int, default=20
    )
    route_policy_calibration.add_argument(
        "--minimum-validation-targets", type=int, default=5
    )
    route_policy_calibration.add_argument("--overwrite", action="store_true")

    precedent_expansion = commands.add_parser(
        "expand-precedent-routes",
        help="enumerate nested chemical space from two-step precedent routes",
    )
    precedent_expansion.add_argument("definition")
    precedent_expansion.add_argument("output_json")
    precedent_expansion.add_argument("--stock-index")
    precedent_expansion.add_argument("--route-core-source")

    precedent_review = commands.add_parser(
        "render-precedent-route-expansion",
        help="render precedent-route products as a self-contained chemistry review",
    )
    precedent_review.add_argument("source_report")
    precedent_review.add_argument("output_html")
    precedent_review.add_argument(
        "--title", default="Two-step precedent-route product review"
    )

    coupled_strategy = commands.add_parser(
        "mine-coupled-route-strategies",
        help="mine lineage-coupled two-step strategies and render a review",
    )
    coupled_strategy.add_argument("source_route_cores")
    coupled_strategy.add_argument("output_json")
    coupled_strategy.add_argument("output_html")
    coupled_strategy.add_argument("--strict-sample-size", type=int, default=30)
    coupled_strategy.add_argument("--review-sample-size", type=int, default=20)
    coupled_strategy.add_argument("--rejected-sample-size", type=int, default=20)
    coupled_strategy.add_argument("--seed", type=int, default=20260818)
    coupled_strategy.add_argument("--include-route", action="append")
    coupled_strategy.add_argument(
        "--include-reaction-pair",
        action="append",
        type=_source_reaction_pair,
        help="required FIRST_ID,SECOND_ID positive-control pair",
    )
    coupled_strategy.add_argument("--max-routes", type=int)
    coupled_strategy.add_argument(
        "--title", default="Coupled two-step strategy review"
    )

    route_state = commands.add_parser(
        "mine-route-state-learning",
        help=(
            "mine train-only latent-state and ordering evidence and render "
            "held-out coverage"
        ),
    )
    route_state.add_argument("source_route_cores")
    route_state.add_argument("operator_library")
    route_state.add_argument("output_json")
    route_state.add_argument("output_html")
    route_state.add_argument("--max-routes", type=int)
    route_state.add_argument(
        "--title", default="Literature route-state learning review"
    )

    composite_build = commands.add_parser(
        "build-composite-catalog", help="catalogue every recurrent training pair covered by a library",
    )
    composite_build.add_argument("source_route_cores")
    composite_build.add_argument("library")
    composite_build.add_argument("output_json")
    composite_build.add_argument("--minimum-training-patents", type=int, default=2)

    composite_catalog = commands.add_parser(
        "export-composite-catalog", help="export reusable operator pairs without evaluation cases",
    )
    composite_catalog.add_argument("source_panel")
    composite_catalog.add_argument("output_json")

    composite_search = commands.add_parser(
        "disconnect-composite", help="expand validated two-step composite actions for a target",
    )
    composite_search.add_argument("library")
    composite_search.add_argument("catalog")
    composite_search.add_argument("target_smiles")
    composite_search.add_argument("--top-k", type=int, default=5)
    composite_search.add_argument("--max-templates", type=int, default=50)
    composite_search.add_argument("--max-candidates-to-validate", type=int, default=12)
    composite_search.add_argument("--no-context", action="store_true")
    composite_search.add_argument("--no-l0", action="store_true")
    composite_search.add_argument("--no-one-step-fallbacks", action="store_true")

    coupled_replay = commands.add_parser(
        "replay-coupled-route-strategies",
        help="compare v1/v2 exact two-step strategy replay for one target",
    )
    coupled_replay.add_argument("source_report")
    coupled_replay.add_argument("target_smiles")
    coupled_replay.add_argument("output_json")
    coupled_replay.add_argument("--top-k", type=int, default=10)

    coupled_evaluation = commands.add_parser(
        "evaluate-v1-coupled-strategies",
        help="evaluate promoted v1 operator pairs on patent-held-out routes",
    )
    coupled_evaluation.add_argument("source_route_cores")
    coupled_evaluation.add_argument("operator_library")
    coupled_evaluation.add_argument("output_json")
    coupled_evaluation.add_argument("output_html")
    coupled_evaluation.add_argument("--panel-size", type=int, default=12)
    coupled_evaluation.add_argument("--top-k", type=int, default=5)
    coupled_evaluation.add_argument("--max-templates", type=int, default=80)
    coupled_evaluation.add_argument(
        "--max-candidates-to-validate", type=int, default=20
    )
    coupled_evaluation.add_argument("--seed", type=int, default=20260818)
    coupled_evaluation.add_argument(
        "--title", default="V1 two-step strategy held-out evaluation"
    )
    coupled_evaluation.add_argument(
        "--frozen-panel",
        help="library-independent panel artifact; its stored budgets are used",
    )

    coupled_panel = commands.add_parser(
        "build-v1-coupled-panel",
        help="freeze a patent-held-out panel before consulting operator libraries",
    )
    coupled_panel.add_argument("source_route_cores")
    coupled_panel.add_argument("output_json")
    coupled_panel.add_argument("--panel-size", type=int, default=12)
    coupled_panel.add_argument("--top-k", type=int, default=3)
    coupled_panel.add_argument("--max-templates", type=int, default=50)
    coupled_panel.add_argument(
        "--max-candidates-to-validate", type=int, default=12
    )
    coupled_panel.add_argument("--seed", type=int, default=20260818)
    coupled_panel.add_argument(
        "--include-strategy-id",
        action="append",
        help="force one recurrent held-out strategy into the fixed panel",
    )

    report = commands.add_parser(
        "render-report",
        help="render comparison JSON as a self-contained chemistry HTML review",
    )
    report.add_argument("comparison_json")
    report.add_argument("output_html")
    report.add_argument("--method", action="append")
    report.add_argument("--top-k", type=int, default=5)
    report.add_argument("--max-targets", type=int)
    report.add_argument("--title", default="Retrosynthesis comparison review")
    return parser


def _selected_rows(
    source: str | Path,
    includes: Sequence[str],
    *,
    max_rows: int | None,
    max_rows_per_include: int | None,
) -> Iterable[Dict[str, Any]]:
    if max_rows_per_include is not None and max_rows_per_include < 1:
        raise ValueError("max rows per include must be positive")
    if max_rows_per_include is not None and includes:
        def balanced() -> Iterator[Dict[str, Any]]:
            for pattern in includes:
                yield from islice(
                    iter_library_rows(source, include=(pattern,)),
                    max_rows_per_include,
                )

        values: Iterable[Dict[str, Any]] = balanced()
    else:
        values = iter_library_rows(source, include=includes)
    return islice(values, max_rows) if max_rows is not None else values


def _sha256_file(path: Path) -> str:
    """Fingerprint a catalogue source without loading corpus bytes into memory."""
    checksum = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            checksum.update(chunk)
    return checksum.hexdigest()


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Run library construction, disconnection, or paired evaluation."""

    arguments = _parser().parse_args(argv)
    if arguments.command == "curate-route-corpus":
        report = curate_route_subset(
            arguments.source_routes,
            arguments.output_jsonl,
            manifest_path=arguments.manifest,
            testset_path=arguments.testset,
            policy=RouteSubsetPolicy(
                minimum_steps=arguments.minimum_steps,
                maximum_steps=arguments.maximum_steps,
                maximum_routes=arguments.maximum_routes,
                require_abstraction_reduction=(
                    not arguments.allow_no_abstraction_reduction
                ),
            ),
            overwrite=arguments.overwrite,
        )
        print(json.dumps(report, indent=2, sort_keys=True))
        return 0
    if arguments.command == "render-route-review":
        report = write_route_review_html(
            arguments.source_routes,
            arguments.output_html,
            sample_size=arguments.sample_size,
            seed=arguments.seed,
            title=arguments.title,
            include_step_details=not arguments.sequence_only,
        )
        print(json.dumps(report, indent=2, sort_keys=True))
        return 0
    if arguments.command == "convert-route-trees":
        report = convert_observed_route_corpus(
            arguments.source_routes,
            arguments.output_jsonl,
            manifest_path=arguments.manifest,
            source_dataset_id=arguments.source_dataset_id,
            sample_size=arguments.sample_size,
            seed=arguments.seed,
            overwrite=arguments.overwrite,
            strict=not arguments.allow_rejections,
        )
        print(json.dumps(report, indent=2, sort_keys=True))
        return 0
    if arguments.command == "build-route-cores":
        report = convert_route_core_corpus(
            arguments.source_trees,
            arguments.output_jsonl,
            manifest_path=arguments.manifest,
            sample_size=arguments.sample_size,
            seed=arguments.seed,
            overwrite=arguments.overwrite,
            strict=not arguments.allow_rejections,
            workers=arguments.workers,
        )
        print(json.dumps(report, indent=2, sort_keys=True))
        return 0
    if arguments.command == "render-route-core-review":
        report = write_route_core_review_html(
            arguments.source_route_cores,
            arguments.output_html,
            sample_size=arguments.sample_size,
            seed=arguments.seed,
            title=arguments.title,
        )
        print(json.dumps(report, indent=2, sort_keys=True))
        return 0
    if arguments.command == "extract-route-step-observations":
        report = extract_route_step_observations(
            arguments.source_route_trees,
            arguments.source_route_cores,
            arguments.output_directory,
            minimum_reaction_count=arguments.minimum_reaction_count,
        )
        print(json.dumps(report, indent=2, sort_keys=True))
        return 0
    if arguments.command == "evaluate-route-actions":
        report = convert_route_action_corpus(
            arguments.source_trees,
            arguments.operator_library,
            arguments.output_jsonl,
            manifest_path=arguments.manifest,
            config=RouteActionEvaluationConfig(
                top_k=arguments.top_k,
                max_templates_to_apply=arguments.max_templates_to_apply,
                max_candidates_to_validate=arguments.max_candidates_to_validate,
                use_context=not arguments.no_context,
                include_l0=not arguments.skip_l0,
                diversify=not arguments.no_diversity,
                use_hierarchical_ranking=(
                    not arguments.no_hierarchical_ranking
                ),
                minimum_candidates_per_level=(
                    arguments.minimum_candidates_per_level
                ),
                lazy_validation=arguments.lazy_validation,
                run_search=not arguments.labels_only,
            ),
            sample_size=arguments.sample_size,
            seed=arguments.seed,
            overwrite=arguments.overwrite,
            strict=not arguments.allow_rejections,
            workers=arguments.workers,
            shard_count=arguments.shard_count,
            shard_index=arguments.shard_index,
            resume=arguments.resume,
        )
        print(json.dumps(report, indent=2, sort_keys=True))
        return 0
    if arguments.command == "merge-route-action-shards":
        report = merge_route_action_shards(
            arguments.shard_outputs,
            arguments.output_jsonl,
            manifest_path=arguments.manifest,
            overwrite=arguments.overwrite,
        )
        print(json.dumps(report, indent=2, sort_keys=True))
        return 0
    if arguments.command == "render-route-action-review":
        report = write_route_action_review_html(
            arguments.source_evaluations,
            arguments.output_html,
            sample_size=arguments.sample_size,
            seed=arguments.seed,
            title=arguments.title,
        )
        print(json.dumps(report, indent=2, sort_keys=True))
        return 0
    if arguments.command == "train-route-action-policy":
        report = train_route_action_policy_from_replay(
            arguments.source_replay,
            arguments.output_model,
            report_path=arguments.report,
            overwrite=arguments.overwrite,
        )
        print(json.dumps(report, indent=2, sort_keys=True))
        return 0
    if arguments.command == "calibrate-route-action-policy":
        panel_targets = load_multistep_panel_targets(arguments.validation_panel)
        calibration_targets = build_route_policy_calibration_targets(
            iter_route_action_evaluations(arguments.source_replay),
            tuple(target.target_id for target in panel_targets),
        )
        panel_smiles = {target.target_id: target.smiles for target in panel_targets}
        for target in calibration_targets:
            if panel_smiles[target.route_id] != target.target_smiles:
                raise ValueError(
                    f"calibration panel target contradicts replay: {target.route_id}"
                )
        loaded_library = load_generic_library(arguments.library)
        input_model = load_route_action_policy(arguments.input_model)
        with open_stock_lookup(arguments.stock_index) as stock_index:
            calibrated_model, calibration_report = calibrate_route_action_policy(
                input_model,
                calibration_targets,
                loaded_library,
                stock_index,
                config=RoutePolicyCalibrationConfig(
                    max_depth=arguments.max_depth,
                    molecular_weight_threshold=(
                        arguments.molecular_weight_threshold
                    ),
                    top_k_routes=arguments.top_k_routes,
                    per_step_top_k=arguments.per_step_top_k,
                    beam_width=arguments.beam_width,
                    max_expansions=arguments.max_expansions,
                    max_templates_to_apply=arguments.max_templates,
                    max_candidates_to_validate=(
                        arguments.max_candidates_to_validate
                    ),
                    minimum_validation_targets=(
                        arguments.minimum_validation_targets
                    ),
                ),
                progress=lambda message: print(message, flush=True),
            )
        report_path = arguments.report or f"{arguments.output_model}.calibration.json"
        report = save_route_policy_calibration(
            calibrated_model,
            calibration_report,
            arguments.output_model,
            report_path,
            source_replay=arguments.source_replay,
            input_model=arguments.input_model,
            overwrite=arguments.overwrite,
        )
        print(json.dumps(report, indent=2, sort_keys=True))
        return 0
    if arguments.command == "expand-precedent-routes":
        report = run_precedent_route_expansion_poc(
            arguments.definition,
            output_path=arguments.output_json,
            stock_index_path=arguments.stock_index,
            route_core_source=arguments.route_core_source,
        )
        print(json.dumps(report, indent=2, sort_keys=True))
        return 0
    if arguments.command == "render-precedent-route-expansion":
        summary = write_precedent_route_expansion_html(
            arguments.source_report,
            arguments.output_html,
            title=arguments.title,
        )
        print(json.dumps(summary, indent=2, sort_keys=True))
        return 0
    if arguments.command == "mine-coupled-route-strategies":
        report = mine_coupled_route_strategy_poc(
            arguments.source_route_cores,
            strict_sample_size=arguments.strict_sample_size,
            review_sample_size=arguments.review_sample_size,
            rejected_sample_size=arguments.rejected_sample_size,
            seed=arguments.seed,
            required_route_ids=(
                tuple(arguments.include_route)
                if arguments.include_route
                else ()
            ),
            required_reaction_pairs=(
                tuple(arguments.include_reaction_pair)
                if arguments.include_reaction_pair
                else (("21308_0", "21309_0"),)
            ),
            max_routes=arguments.max_routes,
        )
        json_summary = write_coupled_route_strategy_report(
            report, arguments.output_json
        )
        html_summary = write_coupled_route_strategy_html(
            report, arguments.output_html, title=arguments.title
        )
        print(
            json.dumps(
                {**json_summary, **html_summary}, indent=2, sort_keys=True
            )
        )
        return 0
    if arguments.command == "mine-route-state-learning":
        catalog = mine_route_state_learning_catalog(
            arguments.source_route_cores,
            arguments.operator_library,
            max_routes=arguments.max_routes,
        )
        save_route_state_learning_catalog(catalog, arguments.output_json)
        write_route_state_learning_html(
            catalog, arguments.output_html, title=arguments.title
        )
        print(
            json.dumps(
                {
                    "route_counts": catalog.route_counts,
                    "train_state_operator_count": len(
                        catalog.supported_state_operator_ids
                    ),
                    "heldout_metrics": catalog.heldout_metrics,
                    "output_json": str(Path(arguments.output_json).resolve()),
                    "output_html": str(Path(arguments.output_html).resolve()),
                },
                indent=2,
                sort_keys=True,
            )
        )
        return 0
    if arguments.command == "build-composite-catalog":
        definitions, _, gaps = build_v1_operator_pair_inventory(
            arguments.source_route_cores, load_generic_library(arguments.library),
            minimum_training_patents=arguments.minimum_training_patents,
        )
        catalog = build_composite_strategy_catalog(definitions, provenance={
            "route_core_sha256": _sha256_file(Path(arguments.source_route_cores)),
        })
        save_composite_strategy_catalog(catalog, arguments.output_json)
        print(json.dumps({"catalog_id": catalog.catalog_id, "strategy_count": len(catalog.strategies),
                          "capability_gap_count": len(gaps), "output_json": str(Path(arguments.output_json).resolve())}, indent=2))
        return 0
    if arguments.command == "export-composite-catalog":
        panel = load_frozen_v1_heldout_panel(arguments.source_panel)
        catalog = build_composite_strategy_catalog(panel.strategies, provenance={
            "source_panel_id": panel.panel_id, "route_core_sha256": panel.route_core_sha256,
        })
        save_composite_strategy_catalog(catalog, arguments.output_json)
        print(json.dumps({"catalog_id": catalog.catalog_id, "strategy_count": len(catalog.strategies),
                          "output_json": str(Path(arguments.output_json).resolve())}, indent=2))
        return 0
    if arguments.command == "disconnect-composite":
        catalog = load_composite_strategy_catalog(arguments.catalog)
        result = search_composite_actions(
            arguments.target_smiles, load_generic_library(arguments.library), catalog.strategies,
            top_k=arguments.top_k, max_templates_to_apply=arguments.max_templates,
            max_candidates_to_validate=arguments.max_candidates_to_validate,
            include_l0=not arguments.no_l0, use_context=not arguments.no_context,
            include_one_step_fallbacks=not arguments.no_one_step_fallbacks,
        )
        print(json.dumps({**result.to_dict(), "catalog_id": catalog.catalog_id}, indent=2, sort_keys=True))
        return 0
    if arguments.command == "replay-coupled-route-strategies":
        report = load_coupled_route_strategy_report(arguments.source_report)
        comparison = compare_coupled_strategy_policies(
            arguments.target_smiles,
            report,
            top_k=arguments.top_k,
        )
        summary = write_coupled_strategy_policy_comparison(
            comparison, arguments.output_json
        )
        print(json.dumps(summary, indent=2, sort_keys=True))
        return 0
    if arguments.command == "build-v1-coupled-panel":
        panel = build_frozen_v1_heldout_panel(
            arguments.source_route_cores,
            config=CoupledStrategyEvaluationConfig(
                panel_size=arguments.panel_size,
                top_k=arguments.top_k,
                max_templates_to_apply=arguments.max_templates,
                max_candidates_to_validate=(
                    arguments.max_candidates_to_validate
                ),
                seed=arguments.seed,
            ),
            required_strategy_ids=tuple(arguments.include_strategy_id or ()),
        )
        summary = write_frozen_v1_heldout_panel(panel, arguments.output_json)
        print(json.dumps(summary, indent=2, sort_keys=True))
        return 0
    if arguments.command == "evaluate-v1-coupled-strategies":
        library = load_generic_library(arguments.operator_library)
        frozen_panel = (
            load_frozen_v1_heldout_panel(arguments.frozen_panel)
            if arguments.frozen_panel
            else None
        )
        report = run_v1_coupled_strategy_evaluation(
            arguments.source_route_cores,
            library,
            operator_library_source=arguments.operator_library,
            config=(
                None
                if frozen_panel is not None
                else CoupledStrategyEvaluationConfig(
                    panel_size=arguments.panel_size,
                    top_k=arguments.top_k,
                    max_templates_to_apply=arguments.max_templates,
                    max_candidates_to_validate=(
                        arguments.max_candidates_to_validate
                    ),
                    seed=arguments.seed,
                )
            ),
            frozen_panel=frozen_panel,
        )
        json_summary = write_v1_coupled_strategy_evaluation(
            report, arguments.output_json
        )
        html_summary = write_v1_coupled_strategy_evaluation_html(
            report,
            arguments.output_html,
            title=arguments.title,
        )
        print(
            json.dumps(
                {**json_summary, **html_summary}, indent=2, sort_keys=True
            )
        )
        return 0
    source = (
        resolve_library_mode(arguments.source, arguments.library_mode)
        if hasattr(arguments, "source") and hasattr(arguments, "library_mode")
        else None
    )
    if arguments.command == "build-library":
        rows = _selected_rows(
            source,
            arguments.include,
            max_rows=arguments.max_rows,
            max_rows_per_include=arguments.max_rows_per_include,
        )
        library, report = build_library(
            rows,
            levels=arguments.level or ("L1", "L2"),
            max_precedents_per_template=arguments.max_precedents_per_template,
        )
        save_library(library, arguments.output)
        print(json.dumps(asdict(report), indent=2, sort_keys=True))
        return 0
    if arguments.command == "compare":
        rows = _selected_rows(
            source,
            arguments.include,
            max_rows=arguments.max_rows,
            max_rows_per_include=arguments.max_rows_per_include,
        )
        report = run_comparison(
            rows,
            arguments.output_directory,
            test_fraction=arguments.test_fraction,
            top_k=arguments.top_k,
            max_test_targets=arguments.max_test_targets,
            max_candidates_to_validate=arguments.max_candidates_to_validate,
        )
        print(json.dumps(report, indent=2, sort_keys=True))
        return 0

    if arguments.command == "compare-diverse":
        rows = load_diverse_rows(
            source,
            max_rows_per_cohort=arguments.max_rows_per_cohort,
        )
        report = run_diverse_benchmark(
            rows,
            arguments.output_directory,
            test_fraction=arguments.test_fraction,
            max_targets_per_transformation=(
                arguments.max_targets_per_transformation
            ),
            top_k=arguments.top_k,
            max_candidates_to_validate=arguments.max_candidates_to_validate,
        )
        print(json.dumps(report, indent=2, sort_keys=True))
        return 0

    if arguments.command == "compare-stress":
        rows = load_stress_rows(
            source,
            max_rows_per_cohort=arguments.max_rows_per_cohort,
        )
        report = run_diverse_benchmark(
            rows,
            arguments.output_directory,
            test_fraction=arguments.test_fraction,
            max_targets_per_transformation=(
                arguments.max_targets_per_transformation
            ),
            top_k=arguments.top_k,
            max_candidates_to_validate=arguments.max_candidates_to_validate,
            include_level_ablations=False,
        )
        print(json.dumps(report, indent=2, sort_keys=True))
        return 0

    if arguments.command == "compare-operators":
        rows = load_operator_rows(
            source,
            max_rows=arguments.max_rows,
        )
        report = run_operator_coverage_benchmark(
            rows,
            arguments.output_directory,
            test_fraction=arguments.test_fraction,
            max_targets=arguments.max_targets,
            max_targets_per_operator=arguments.max_targets_per_operator,
            top_k=arguments.top_k,
            max_templates_to_apply=arguments.max_templates,
            max_candidates_to_validate=arguments.max_candidates_to_validate,
        )
        print(json.dumps(report, indent=2, sort_keys=True))
        return 0

    if arguments.command == "build-operators-full":
        levels = ("L1", "L2") if arguments.skip_l0 else ("L0", "L1", "L2")
        _, build_report = build_full_scale_operator_library(
            source,
            arguments.output_directory,
            config=FullScaleBuildConfig(
                levels=levels,
                core_admission_policy=arguments.core_admission_policy,
                max_precedents_per_template=(
                    arguments.max_precedents_per_template
                ),
                max_rows_per_shard=arguments.max_rows_per_shard,
            ),
            max_shards=arguments.max_shards,
            workers=arguments.workers,
            force=arguments.force,
            progress_callback=(
                None if arguments.quiet_progress else _print_build_progress
            ),
            progress_interval_seconds=arguments.progress_interval,
        )
        print(json.dumps(build_report, indent=2, sort_keys=True))
        return 0

    if arguments.command == "audit-operator-round-trips":
        audit_report = audit_generic_round_trips(
            arguments.source,
            arguments.output_json,
            reaction_ids=arguments.reaction_id,
            core_admission_policy=arguments.core_admission_policy,
        )
        print(json.dumps(audit_report, indent=2, sort_keys=True))
        return 0

    if arguments.command == "audit-operator-coverage":
        rows = islice(iter_library_rows(source), arguments.max_rows)
        audit_report = audit_operator_library_coverage(
            rows,
            load_generic_library(arguments.library),
            arguments.output_directory,
            top_k=arguments.top_k,
            max_templates_to_apply=arguments.max_templates,
            max_candidates_to_validate=(
                arguments.max_candidates_to_validate
            ),
        )
        print(json.dumps(audit_report, indent=2, sort_keys=True))
        return 0

    if arguments.command == "disconnect-generic":
        candidates = disconnect_generic_target(
            arguments.target,
            load_generic_library(arguments.library),
            transformations=arguments.transformation or (),
            levels=arguments.level or (),
            top_k=arguments.top_k,
            max_candidates_to_validate=arguments.max_candidates_to_validate,
            use_context=not arguments.no_context,
            diversify_sites=arguments.diversify_sites,
        )
        if arguments.concise:
            for candidate in candidates:
                print(candidate.proposed_reaction_smiles)
            return 0
        print(
            json.dumps(
                [candidate.to_dict() for candidate in candidates],
                indent=2,
                sort_keys=True,
            )
        )
        return 0

    if arguments.command == "disconnect-operators":
        loaded_library = load_generic_library(arguments.library)
        candidates = disconnect_operator_ladder(
            arguments.target,
            loaded_library,
            top_k=arguments.top_k,
            max_templates_to_apply=arguments.max_templates,
            max_candidates_to_validate=arguments.max_candidates_to_validate,
            use_context=not arguments.no_context,
            include_l0=not arguments.skip_l0,
            diversify=not arguments.no_diversity,
            use_hierarchical_ranking=not arguments.no_hierarchical_ranking,
        )
        condition_ranked = None
        if arguments.condition_index:
            from condition_recommender import GenericConditionRecommender
            from reactive_taxonomy import RxnMapperProvider

            if (
                arguments.condition_use_rxnmapper
                and not RxnMapperProvider.is_available()
            ):
                raise RuntimeError("RXNMAPPER_UNAVAILABLE")
            condition_recommender = GenericConditionRecommender.from_path(
                arguments.condition_index,
                mapping_provider=(
                    RxnMapperProvider()
                    if arguments.condition_use_rxnmapper
                    else None
                ),
                include_review=arguments.condition_unrestricted_fallback,
            )
            condition_ranked = rank_retrosynthesis_candidates_with_conditions(
                candidates,
                condition_recommender,
                condition_top_k=arguments.condition_top_k,
                minimum_pool_size=arguments.condition_minimum_pool_size,
                unrestricted_fallback=(
                    arguments.condition_unrestricted_fallback
                ),
                rerank=not arguments.keep_retrosynthesis_order,
            )
        if arguments.concise:
            for candidate in (
                (value.candidate for value in condition_ranked)
                if condition_ranked is not None
                else candidates
            ):
                print(candidate.proposed_reaction_smiles)
            return 0
        diagnostics = None
        if arguments.diagnostics:
            _, diagnostics = disconnect_generic_target_detailed(
                arguments.target,
                loaded_library,
                levels=("L1", "L2"),
                top_k=arguments.top_k,
                max_templates_to_apply=arguments.max_templates,
                max_candidates_to_validate=(
                    arguments.max_candidates_to_validate
                ),
                use_context=not arguments.no_context,
            )
        serialized_candidates = (
            [value.to_dict() for value in condition_ranked]
            if condition_ranked is not None
            else [candidate.to_dict() for candidate in candidates]
        )
        print(
            json.dumps(
                {
                    "candidates": serialized_candidates,
                    "diagnostics": (
                        diagnostics.to_dict() if diagnostics is not None else None
                    ),
                }
                if arguments.diagnostics
                else serialized_candidates,
                indent=2,
                sort_keys=True,
            )
        )
        return 0

    if arguments.command == "assess-external-route":
        proposal_value = json.loads(
            Path(arguments.proposal_json).read_text(encoding="utf-8")
        )
        proposal = ExternalRouteProposal.from_dict(proposal_value)
        loaded_library = load_generic_library(arguments.library)
        forward_library = (
            build_forward_library_from_generic(loaded_library)
            if arguments.forward_audit
            else None
        )
        condition_evaluator = None
        if arguments.condition_index:
            from condition_recommender import GenericConditionRecommender

            recommender = GenericConditionRecommender.from_path(
                arguments.condition_index,
                include_review=arguments.condition_unrestricted_fallback,
            )

            def condition_evaluator(reaction_smiles: str):
                return recommend_retrosynthesis_conditions(
                    reaction_smiles,
                    recommender,
                    condition_top_k=arguments.condition_top_k,
                    minimum_pool_size=arguments.condition_minimum_pool_size,
                    unrestricted_fallback=(
                        arguments.condition_unrestricted_fallback
                    ),
                )

        assessment = assess_external_route_proposal(
            proposal,
            loaded_library,
            forward_library=forward_library,
            condition_evaluator=condition_evaluator,
            limits=ExternalProposalAssessmentLimits(
                maximum_operator_matches=arguments.maximum_operator_matches,
                maximum_precedent_matches=arguments.maximum_precedent_matches,
                maximum_forward_operators=arguments.maximum_forward_operators,
                maximum_forward_products=arguments.maximum_forward_products,
                maximum_route_steps=arguments.maximum_route_steps,
            ),
        )
        summary = write_external_route_assessment_review(
            assessment,
            arguments.output_json,
            arguments.output_html,
        )
        print(json.dumps(summary, indent=2, sort_keys=True))
        return 0

    if arguments.command == "render-partition-dataset-review":
        review = build_partition_dataset_review(
            arguments.source_route_trees,
            sample_size=arguments.sample_size,
            seed=arguments.seed,
            minimum_k=arguments.minimum_k,
        )
        write_partition_dataset_review(
            review,
            arguments.output_json,
            arguments.output_html,
        )
        print(
            json.dumps(
                {
                    "source_route_count": review.source_route_count,
                    "eligible_route_count": review.eligible_route_count,
                    "sample_size": review.sample_size,
                    "output_json": str(Path(arguments.output_json).resolve()),
                    "output_html": str(Path(arguments.output_html).resolve()),
                },
                indent=2,
                sort_keys=True,
            )
        )
        return 0

    if arguments.command == "compare-root-operator-coverage":
        comparison = build_root_operator_coverage_comparison(
            arguments.source_partition_review,
            arguments.strict_library,
            arguments.guarded_library,
            config=RouteActionEvaluationConfig(
                top_k=arguments.top_k,
                max_templates_to_apply=arguments.max_templates_to_apply,
                max_candidates_to_validate=(
                    arguments.max_candidates_to_validate
                ),
                lazy_validation=arguments.lazy_validation,
            ),
        )
        write_operator_coverage_comparison(
            comparison,
            arguments.output_json,
            arguments.output_html,
        )
        print(
            json.dumps(
                {
                    "comparison_id": comparison.comparison_id,
                    "strict_summary": comparison.strict_summary.to_dict(),
                    "guarded_summary": comparison.guarded_summary.to_dict(),
                    "output_json": str(Path(arguments.output_json).resolve()),
                    "output_html": str(Path(arguments.output_html).resolve()),
                },
                indent=2,
                sort_keys=True,
            )
        )
        return 0

    if arguments.command == "evaluate-partition-review-routes":
        if arguments.route_state_ordering and not arguments.route_state_catalog:
            raise ValueError(
                "--route-state-ordering requires --route-state-catalog"
            )
        evaluation_route_state_catalog = (
            load_route_state_learning_catalog(arguments.route_state_catalog)
            if arguments.route_state_catalog
            else None
        )
        config = MultistepDatasetEvaluationConfig(
            max_depth=arguments.max_depth,
            molecular_weight_threshold=arguments.molecular_weight_threshold,
            top_k_routes=arguments.top_k_routes,
            per_step_top_k=arguments.per_step_top_k,
            beam_width=arguments.beam_width,
            max_expansions=arguments.max_expansions,
            max_templates_to_apply=arguments.max_templates,
            max_candidates_to_validate=arguments.max_candidates_to_validate,
            use_context=not arguments.no_context,
            include_l0=not arguments.skip_l0,
            diversify=not arguments.no_diversity,
            use_hierarchical_ranking=not arguments.no_hierarchical_ranking,
            allow_untyped_literature_terminals=(
                arguments.allow_untyped_literature_terminals
            ),
            route_state_definition_id=(
                evaluation_route_state_catalog.definition_id
                if evaluation_route_state_catalog is not None
                else ""
            ),
            route_state_catalog_sha256=(
                hashlib.sha256(
                    Path(arguments.route_state_catalog).read_bytes()
                ).hexdigest()
                if arguments.route_state_catalog
                else ""
            ),
            route_state_ordering_enabled=arguments.route_state_ordering,
            widening_factor=arguments.widening_factor,
        )

        def report_case(index: int, total: int, target: str) -> None:
            print(
                f"[multistep-evaluation] case {index}/{total}: {target}",
                file=sys.stderr,
                flush=True,
            )

        with open_stock_lookup(arguments.stock_index) as stock_index:
            evaluation = build_multistep_dataset_evaluation(
                arguments.source_partition_review,
                arguments.library,
                stock_index,
                stock_index_path=arguments.stock_index,
                config=config,
                progress=report_case,
                route_state_catalog_path=arguments.route_state_catalog,
                enable_route_state_ordering=arguments.route_state_ordering,
            )
        summary = write_multistep_dataset_evaluation(
            evaluation,
            arguments.output_json,
            arguments.output_html,
        )
        print(json.dumps(summary, indent=2, sort_keys=True))
        return 0

    if arguments.command == "partition-landscape":
        loaded_library = load_generic_library(arguments.library)
        candidates = disconnect_operator_ladder(
            arguments.target,
            loaded_library,
            top_k=arguments.top_k,
            max_templates_to_apply=arguments.max_templates,
            max_candidates_to_validate=arguments.max_candidates_to_validate,
            use_context=not arguments.no_context,
            include_l0=not arguments.skip_l0,
            diversify=not arguments.no_diversity,
            use_hierarchical_ranking=not arguments.no_hierarchical_ranking,
        )
        landscape = build_operator_partition_landscape(
            arguments.target,
            candidates,
            minimum_k=arguments.minimum_k,
            maximum_k=arguments.maximum_k,
        )
        write_partition_landscape_review(
            landscape,
            arguments.output_json,
            arguments.output_html,
        )
        print(
            json.dumps(
                {
                    "target_id": landscape.target_id,
                    "candidate_count": len(candidates),
                    "partition_count": len(landscape.partitions),
                    "abstained": landscape.abstained,
                    "output_json": str(Path(arguments.output_json).resolve()),
                    "output_html": str(Path(arguments.output_html).resolve()),
                },
                indent=2,
                sort_keys=True,
            )
        )
        return 0

    if arguments.command == "realize-partition":
        landscape_value = json.loads(
            Path(arguments.landscape_json).read_text(encoding="utf-8")
        )
        landscape = SyntheticPartitionLandscape.from_dict(landscape_value)
        selected = next(
            (
                partition
                for partition in landscape.partitions
                if partition.partition_id == arguments.partition_id
            ),
            None,
        )
        if selected is None:
            raise ValueError("partition ID is not present in the landscape")
        config = PartitionRealizationConfig(
            max_depth=arguments.max_depth,
            molecular_weight_threshold=arguments.molecular_weight_threshold,
            maximum_realizations=arguments.maximum_realizations,
            route_candidate_limit=arguments.route_candidate_limit,
            per_step_top_k=arguments.per_step_top_k,
            beam_width=arguments.beam_width,
            maximum_expansions=arguments.max_expansions,
            maximum_templates_to_apply=arguments.max_templates,
            maximum_candidates_to_validate=(
                arguments.max_candidates_to_validate
            ),
            use_context=not arguments.no_context,
            include_l0=not arguments.skip_l0,
            diversify=not arguments.no_diversity,
            use_hierarchical_ranking=not arguments.no_hierarchical_ranking,
            use_latent_state_portfolio=arguments.latent_state_portfolio,
        )
        loaded_library = load_generic_library(arguments.library)
        with open_stock_lookup(arguments.stock_index) as stock_index:
            result = realize_synthetic_partition(
                selected,
                loaded_library,
                stock_index,
                config=config,
                route_action_policy=(
                    load_route_action_policy(arguments.route_action_policy)
                    if arguments.route_action_policy
                    else None
                ),
            )
        output_path = Path(arguments.output_json)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(
            json.dumps(result.to_dict(), indent=2, sort_keys=True),
            encoding="utf-8",
        )
        print(
            json.dumps(
                {
                    "partition_id": selected.partition_id,
                    "status": result.status,
                    "realization_count": len(result.realizations),
                    "fully_realized_count": (
                        result.diagnostics.fully_realized_count
                    ),
                    "output_json": str(output_path.resolve()),
                },
                indent=2,
                sort_keys=True,
            )
        )
        return 0

    if arguments.command == "assess-partition":
        if bool(arguments.blind_review_packet) != bool(arguments.blind_answer_key):
            raise ValueError(
                "blind review packet and answer key paths must be provided together"
            )
        realization_value = json.loads(
            Path(arguments.realization_json).read_text(encoding="utf-8")
        )
        realization = PartitionRealizationResult.from_dict(realization_value)
        loaded_library = load_generic_library(arguments.library)
        condition_evaluator = None
        if arguments.condition_index:
            from condition_recommender import GenericConditionRecommender

            recommender = GenericConditionRecommender.from_path(
                arguments.condition_index,
                include_review=arguments.condition_unrestricted_fallback,
            )

            def condition_evaluator(reaction_smiles: str):
                return recommend_retrosynthesis_conditions(
                    reaction_smiles,
                    recommender,
                    condition_top_k=arguments.condition_top_k,
                    minimum_pool_size=arguments.condition_minimum_pool_size,
                    unrestricted_fallback=(
                        arguments.condition_unrestricted_fallback
                    ),
                )

        assessment = assess_partition_realizations(
            realization,
            loaded_library,
            condition_evaluator=condition_evaluator,
            precedent_limit=arguments.precedent_limit,
        )
        write_partition_assessment_review(
            assessment,
            arguments.output_json,
            arguments.output_html,
        )
        if arguments.blind_review_packet:
            write_partition_blind_review_packet(
                (assessment,),
                arguments.blind_review_packet,
                arguments.blind_answer_key,
                seed=arguments.review_seed,
            )
        print(
            json.dumps(
                {
                    "partition_id": realization.partition.partition_id,
                    "status": assessment.status,
                    "route_assessment_count": len(assessment.route_assessments),
                    "ranking_influence": assessment.ranking_influence,
                    "output_json": str(Path(arguments.output_json).resolve()),
                    "output_html": str(Path(arguments.output_html).resolve()),
                },
                indent=2,
                sort_keys=True,
            )
        )
        return 0

    if arguments.command == "build-latent-portfolio-review":
        route_state_catalog = load_route_state_learning_catalog(
            arguments.route_state_catalog
        )
        review = build_dataset_latent_portfolio_review(
            arguments.baseline_evaluation,
            arguments.exploratory_evaluation,
            route_state_catalog,
        )
        summary = write_dataset_latent_portfolio_review(
            review, arguments.output_json, arguments.output_html
        )
        print(json.dumps(summary, indent=2, sort_keys=True))
        return 0

    if arguments.command == "plan-latent-portfolio":
        loaded_library = load_generic_library(arguments.library)
        route_state_catalog = load_route_state_learning_catalog(
            arguments.route_state_catalog
        )
        with open_stock_lookup(arguments.stock_index) as stock_index:
            portfolio = plan_baseline_preserving_latent_portfolio(
                arguments.target,
                loaded_library,
                stock_index,
                route_state_catalog,
                enable_experimental_ordering=arguments.route_state_ordering,
                max_depth=arguments.max_depth,
                molecular_weight_threshold=(
                    arguments.molecular_weight_threshold
                ),
                top_k_routes=arguments.top_k_routes,
                per_step_top_k=arguments.per_step_top_k,
                beam_width=arguments.beam_width,
                max_expansions=arguments.max_expansions,
                max_templates_to_apply=arguments.max_templates,
                max_candidates_to_validate=(
                    arguments.max_candidates_to_validate
                ),
                use_context=not arguments.no_context,
                include_l0=not arguments.skip_l0,
                diversify=not arguments.no_diversity,
                use_hierarchical_ranking=(
                    not arguments.no_hierarchical_ranking
                ),
                allow_untyped_literature_terminals=(
                    arguments.allow_untyped_literature_terminals
                ),
            )
        summary = write_latent_route_portfolio(
            portfolio, arguments.output_json, arguments.output_html
        )
        print(json.dumps(summary, indent=2, sort_keys=True))
        return 0

    if arguments.command == "plan-routes":
        if arguments.route_state_ordering and not arguments.route_state_catalog:
            raise ValueError(
                "--route-state-ordering requires --route-state-catalog"
            )
        loaded_library = load_generic_library(arguments.library)
        route_state_catalog = (
            load_route_state_learning_catalog(arguments.route_state_catalog)
            if arguments.route_state_catalog
            else None
        )
        sources = StockSources.configured()
        if arguments.stock_index:
            sources = sources.with_index_override(arguments.stock_index)
        with StockChecker(sources) as stock_index:
            result = plan_multistep_routes(
                arguments.target,
                loaded_library,
                stock_index,
                max_depth=arguments.max_depth,
                allow_supplier_purchase=arguments.allow_supplier_purchase,
                allow_common_commercial=arguments.allow_common_commercial,
                top_k_routes=arguments.top_k_routes,
                per_step_top_k=arguments.per_step_top_k,
                beam_width=arguments.beam_width,
                max_expansions=arguments.max_expansions,
                max_templates_to_apply=arguments.max_templates,
                max_candidates_to_validate=(
                    arguments.max_candidates_to_validate
                ),
                use_context=not arguments.no_context,
                include_l0=not arguments.skip_l0,
                diversify=not arguments.no_diversity,
                use_hierarchical_ranking=not arguments.no_hierarchical_ranking,
                route_action_policy=(
                    load_route_action_policy(arguments.route_action_policy)
                    if arguments.route_action_policy
                    else None
                ),
                search_guidance=(
                    LiteratureRouteOrderingGuidance(route_state_catalog)
                    if (
                        route_state_catalog is not None
                        and arguments.route_state_ordering
                    )
                    else None
                ),
                route_action_selector=(
                    LiteratureRouteActionSelector(route_state_catalog)
                    if route_state_catalog is not None
                    else None
                ),
                widening_factor=arguments.widening_factor,
            )
        print(json.dumps(result.to_dict(), indent=2, sort_keys=True))
        return 0

    if arguments.command == "render-report":
        summary = write_comparison_html(
            arguments.comparison_json,
            arguments.output_html,
            methods=arguments.method or DEFAULT_METHODS,
            top_k=arguments.top_k,
            max_targets=arguments.max_targets,
            title=arguments.title,
        )
        print(json.dumps(summary, indent=2, sort_keys=True))
        return 0

    if arguments.command == "disconnect-ensemble":
        ensemble_candidates = disconnect_ensemble(
            arguments.target,
            load_baseline_library(arguments.baseline_library),
            load_library(arguments.core_library),
            allowed_bonds=arguments.bond or ("C-N", "C-O", "C-S"),
            top_k=arguments.top_k,
            max_candidates_to_validate=arguments.max_candidates_to_validate,
            validate_forward=not arguments.skip_forward_validation,
        )
        if arguments.concise:
            for candidate in ensemble_candidates:
                print(candidate.proposed_reaction_smiles)
            return 0
        print(
            json.dumps(
                [candidate.to_dict() for candidate in ensemble_candidates],
                indent=2,
                sort_keys=True,
            )
        )
        return 0

    library = load_library(arguments.library)
    candidates = disconnect_target(
        arguments.target,
        library,
        allowed_bonds=arguments.bond or ("C-N", "C-O", "C-S"),
        levels=arguments.level or ("L1", "L2"),
        max_templates_to_apply=arguments.max_templates,
        max_candidates_to_validate=arguments.max_candidates_to_validate,
        top_k=arguments.top_k,
        validate_forward=not arguments.skip_forward_validation,
        use_context=not arguments.no_context,
    )
    if arguments.concise:
        for candidate in candidates:
            print(candidate.proposed_reaction_smiles)
        return 0
    print(
        json.dumps(
            [candidate.to_dict() for candidate in candidates],
            indent=2,
            sort_keys=True,
        )
    )
    return 0


__all__ = ["main"]
