"""Process-local runtime that composes the standalone chemistry packages."""

from __future__ import annotations

from collections import ChainMap
import os
import sqlite3
import time
from pathlib import Path
from threading import Lock, RLock
from typing import Any, Dict, Protocol

from cas_tools import (
    CanonicalMoleculeIndex,
    MoleculeIdentity,
    PrecursorEvidence,
    StockPortfolio,
    assess_precursor_components,
    molecule_identity,
)
from condition_registry.loader import load_substances
from condition_recommender import (
    ChemistRankingPreferences,
    DEFAULT_WEAK_LABEL_RECORDS_PATH,
    GenericConditionRecommender,
    available_ranking_profiles,
    build_completion_selection,
    propose_reaction_completion,
    recommend_weak_label_conditions,
    resolve_ranking_preferences,
    weak_label_recipe_catalog_path,
)
from condition_recommender.reaction_completion import (
    build_completed_reaction_smiles,
    validate_completion_selections,
)
from condition_recommender.processed_release import resolve_processed_release
from condition_recommender.processed_catalog import ProcessedCatalog
from condition_recommender.sqlite_indexing import sqlite_generic_index_summary
from core_retrosynthesis import (
    CompositeStrategyCatalog,
    GenericTemplateLibrary,
    disconnect_strategies_detailed,
    load_composite_strategy_catalog,
    load_generic_library,
    plan_multistep_routes,
    recommend_retrosynthesis_conditions,
    search_composite_actions,
)
from forward_synthesis import (
    ForwardOperatorLibrary,
    assess_proposed_step,
    build_forward_library,
    condition_profile_catalog,
    load_forward_library,
    predict_products,
)
from reactive_taxonomy import (
    STRATEGIC_COMPLEXITY_DEFINITION_ID,
    RxnMapperProvider,
    complex_target_requires_strategic_candidate,
)
from visualization import (
    render_molecule_image_bytes,
    render_reaction_image_bytes,
)

from .contracts import (
    CoupledStrategyRetrosynthesisRequest,
    ExactExperimentsRequest,
    FeatureAnalysisRequest,
    FragmentSearchRequest,
    SynthesisPrecedentRequest,
    FragmentSuggestionRequest,
    FragmentTransferRequest,
    FragmentQueryAlternativesRequest,
    FragmentInvestigationRequest,
    FragmentGuidedRetrosynthesisRequest,
    ForwardSynthesisRequest,
    MultistepRetrosynthesisRequest,
    RecommendationRequest,
    ReactionContextRequest,
    StepEvidenceRequest,
    RetrosynthesisConditionsRequest,
    RetrosynthesisRequest,
)
from .condition_precedents import attach_condition_precedents
from .experimental_details import (
    EXPERIMENTAL_DETAIL_CATALOG_FILENAME,
    attach_recommendation_experimental_details,
    load_experimental_detail_catalog,
)
from .features import analyze_features, detect_input_kind
from .references import (
    REFERENCE_CATALOG_FILENAME,
    attach_recommendation_references,
    load_reference_catalog,
)


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_LIBRARY_ROOT = PROJECT_ROOT / "datasets" / "processed_datasets"
DEFAULT_INDEX_PATH = DEFAULT_LIBRARY_ROOT / "generic_index.sqlite"
DEFAULT_FRAGMENT_INDEX_PATH = DEFAULT_LIBRARY_ROOT / "indexes" / "fragment_index.sqlite"
DEFAULT_RETROSYNTHESIS_LIBRARY_ROOT = DEFAULT_LIBRARY_ROOT / "operators" / "retrosynthesis"
DEFAULT_COUPLED_STRATEGY_LIBRARY_PATH = DEFAULT_LIBRARY_ROOT / "operators" / "composite_library.json.gz"
DEFAULT_COMPOSITE_STRATEGY_CATALOG_PATH = DEFAULT_LIBRARY_ROOT / "operators" / "composite_catalog.json"
DEFAULT_LITERATURE_MOLECULE_INDEX = (
    PROJECT_ROOT / "results" / "literature_molecule_index.sqlite"
)
DEFAULT_STOCK_PORTFOLIO = PROJECT_ROOT / "cas_tools" / "data" / "stock_portfolio.sqlite"
WEB_RETROSYNTHESIS_BASE_TEMPLATE_BUDGET = 100
WEB_RETROSYNTHESIS_BASE_VALIDATION_BUDGET = 30
WEB_MULTISTEP_TEMPLATE_BUDGET = 40
WEB_MULTISTEP_VALIDATION_BUDGET = 10
WEB_COUPLED_STRATEGY_TEMPLATE_BUDGET = 50
WEB_COUPLED_STRATEGY_VALIDATION_BUDGET = 12
WEB_FORWARD_AUDIT_OPERATOR_BUDGET = 40
WEB_FORWARD_AUDIT_ASSIGNMENT_BUDGET = 32
WEB_FORWARD_AUDIT_OUTCOME_BUDGET = 64


def _web_forward_audit_limits() -> Dict[str, int]:
    """Return bounded enumeration limits for interactive forward audits."""

    return {
        "max_operators_to_apply": WEB_FORWARD_AUDIT_OPERATOR_BUDGET,
        "max_assignments_per_operator": WEB_FORWARD_AUDIT_ASSIGNMENT_BUDGET,
        "max_outcomes_per_operator": WEB_FORWARD_AUDIT_OUTCOME_BUDGET,
    }


def _unavailable_retrosynthesis_conditions(
    reaction_smiles: str,
    error: Exception | None = None,
) -> Dict[str, Any]:
    """Preserve a disconnection when condition evidence is unavailable."""

    return {
        "status": "insufficient_evidence",
        "query_reaction_smiles": reaction_smiles,
        "recommender_valid": False,
        "recommendation_mode": "unavailable",
        "retrieval_level": None,
        "uses_type_agnostic_fallback": False,
        "candidate_count": 0,
        "independent_candidate_count": 0,
        "compatible_candidate_count": 0,
        "independent_compatible_candidate_count": 0,
        "excluded_candidate_count": 0,
        "best_recipe_score": None,
        "best_recipe_compatibility_score": None,
        "best_recipe_reference_support": 0,
        "recommendations": [],
        "warnings": ["CONDITION_RECOMMENDATION_UNAVAILABLE"],
        "error": type(error).__name__ if error is not None else None,
    }


def _pending_retrosynthesis_conditions(
    reaction_smiles: str,
) -> Dict[str, Any]:
    """Represent condition evidence that the browser will fetch progressively."""

    value = _unavailable_retrosynthesis_conditions(reaction_smiles)
    value.update(
        {
            "status": "pending",
            "recommendation_mode": "pending",
            "warnings": [],
        }
    )
    return value


def _compact_forward_assessment(assessment: Any) -> Dict[str, Any]:
    """Project a full forward audit into a bounded retrosynthesis payload."""

    payload = assessment.to_dict()
    blind = payload.pop("blind_prediction")
    intended_rank = payload.get("intended_product_rank")
    candidates = list(blind.get("candidates") or ())
    payload.update(
        {
            "evaluated": True,
            "blind_prediction_summary": {
                "valid": bool(blind.get("valid")),
                "status": blind.get("status"),
                "conditions_supplied": bool(blind.get("conditions_supplied")),
                "condition_profile_supplied": bool(
                    blind.get("condition_profile_supplied")
                ),
                "candidate_count": len(candidates),
                "valid_pathway_count": int(
                    (blind.get("diagnostics") or {}).get("valid_pathway_count", 0)
                ),
                "top_products": [
                    {
                        "rank": candidate.get("rank"),
                        "product_smiles": candidate.get("product_smiles"),
                        "score": candidate.get("score"),
                        "is_intended": candidate.get("rank") == intended_rank,
                    }
                    for candidate in candidates[:5]
                ],
                "warnings": list(blind.get("warnings") or ()),
            },
        }
    )
    return payload


class WebRuntime(Protocol):
    """Narrow application runtime consumed by the HTTP routes."""

    def capabilities(self) -> Dict[str, Any]: ...

    def find_synthesis_precedents(self, request: SynthesisPrecedentRequest) -> Dict[str, Any]: ...

    def search_fragments(self, request: FragmentSearchRequest) -> Dict[str, Any]: ...

    def suggest_fragments(self, request: FragmentSuggestionRequest) -> Dict[str, Any]: ...

    def propose_fragment_queries(self, request: FragmentQueryAlternativesRequest) -> Dict[str, Any]: ...

    def investigate_fragment_precedent(self, request: FragmentInvestigationRequest) -> Dict[str, Any]: ...

    def fragment_guided_retrosynthesize(
        self, request: FragmentGuidedRetrosynthesisRequest,
    ) -> Dict[str, Any]: ...

    def transfer_fragment_precedents(self, request: FragmentTransferRequest) -> Dict[str, Any]: ...

    def ranking_profiles(self) -> tuple[Dict[str, Any], ...]: ...

    def prepare_reaction(self, reaction_smiles: str) -> Dict[str, Any]: ...

    def recommend(self, request: RecommendationRequest) -> Dict[str, Any]: ...

    def exact_experiments(self, request: ExactExperimentsRequest) -> Dict[str, Any]: ...

    def reaction_context(self, request: ReactionContextRequest) -> Dict[str, Any]: ...

    def step_evidence(self, request: StepEvidenceRequest) -> Dict[str, Any]: ...

    def analyze_features(self, request: FeatureAnalysisRequest) -> Dict[str, Any]: ...

    def forward_synthesize(
        self, request: ForwardSynthesisRequest
    ) -> Dict[str, Any]: ...

    def forward_condition_profiles(self) -> Dict[str, Any]: ...

    def retrosynthesize(self, request: RetrosynthesisRequest) -> Dict[str, Any]: ...

    def planning_stock(self, smiles: str) -> Dict[str, Any]: ...

    def multistep_retrosynthesize(
        self, request: MultistepRetrosynthesisRequest
    ) -> Dict[str, Any]: ...

    def coupled_strategy_retrosynthesize(
        self, request: CoupledStrategyRetrosynthesisRequest
    ) -> Dict[str, Any]: ...

    def retrosynthesis_conditions(
        self, request: RetrosynthesisConditionsRequest
    ) -> Dict[str, Any]: ...

    def render_reaction(
        self, reaction_smiles: str, *, width: int, height: int
    ) -> bytes: ...

    def render_molecule(
        self, molecule_smiles: str, *, width: int, height: int
    ) -> bytes: ...


class LocalRecommendationRuntime:
    """Load each immutable index/mapping configuration at most once."""

    def __init__(
        self,
        index_path: str | Path | None = None,
        *,
        library_root: str | Path | None = None,
        retrosynthesis_library_root: str | Path | None = None,
        literature_index_path: str | Path | None = None,
        stock_portfolio_path: str | Path | None = None,
        weak_label_records_path: str | Path | None = None,
        coupled_strategy_library_path: str | Path | None = None,
        coupled_strategy_catalog_path: str | Path | None = None,
        shared_core_enabled: bool | None = None,
        fragment_index_path: str | Path | None = None,
    ) -> None:
        self.fragment_index_path = Path(
            fragment_index_path or os.environ.get("FRAGMENT_PRECEDENT_INDEX")
            or DEFAULT_FRAGMENT_INDEX_PATH
        )
        self._fragment_search_lock = Lock()
        self.shared_core_enabled = (
            os.environ.get("CONDITION_SHARED_CORE_EXPERIMENTAL", "1") != "0"
            if shared_core_enabled is None else shared_core_enabled
        )
        configured = index_path or os.environ.get("CONDITION_RECOMMENDER_INDEX")
        self._configured_index_path = Path(configured) if configured else None
        configured_library = library_root or os.environ.get(
            "CONDITION_RECOMMENDER_LIBRARY"
        )
        if configured_library is not None:
            self.library_root = Path(configured_library)
        elif self._configured_index_path is not None:
            configured_parent = self._configured_index_path.parent
            self.library_root = (
                configured_parent.parent
                if configured_parent.name.casefold() == "full"
                else configured_parent
            )
        else:
            self.library_root = DEFAULT_LIBRARY_ROOT
        self._processed_release = None
        if (self.library_root / "manifest.json").is_file():
            self._processed_release = resolve_processed_release(self.library_root)
            if fragment_index_path is None and not os.environ.get("FRAGMENT_PRECEDENT_INDEX"):
                self.fragment_index_path = self._processed_release.artifact("fragment_index")
        self.index_path = self._index_path("full")
        self._experiment_release = self._processed_release
        if self._experiment_release is None and self.index_path.parent.name == "indexes":
            # A CLI may point directly at the condition index in a published release.
            # An arbitrary neighboring SQLite database is not evidence of common origin.
            manifest = self.index_path.parent.parent / "manifest.json"
            if manifest.is_file():
                try:
                    release = resolve_processed_release(manifest)
                    if release.artifact("condition_index") == self.index_path.resolve():
                        self._experiment_release = release
                except (OSError, ValueError, KeyError):
                    pass  # An unbound custom ranking index can still serve recommendations.
        configured_retrosynthesis = retrosynthesis_library_root or os.environ.get(
            "CORE_RETROSYNTHESIS_LIBRARY_ROOT"
        )
        self.retrosynthesis_library_root = Path(
            configured_retrosynthesis or DEFAULT_RETROSYNTHESIS_LIBRARY_ROOT
        )
        self._operator_release = self._processed_release
        if configured_retrosynthesis is not None:
            self._operator_release = None
            if (self.retrosynthesis_library_root / "manifest.json").is_file():
                self._operator_release = resolve_processed_release(self.retrosynthesis_library_root)
        configured_literature_index = literature_index_path or os.environ.get(
            "CORE_RETROSYNTHESIS_LITERATURE_INDEX"
        )
        self.literature_index_path = Path(
            configured_literature_index or DEFAULT_LITERATURE_MOLECULE_INDEX
        )
        configured_stock_portfolio = stock_portfolio_path or os.environ.get(
            "RETROSYNTHESIS_STOCK_PORTFOLIO"
        )
        self.stock_portfolio_path = Path(
            configured_stock_portfolio or DEFAULT_STOCK_PORTFOLIO
        )
        configured_weak_labels = weak_label_records_path or os.environ.get(
            "CONDITION_RECOMMENDER_WEAK_LABEL_RECORDS"
        )
        self.weak_label_records_path = Path(
            configured_weak_labels or DEFAULT_WEAK_LABEL_RECORDS_PATH
        )
        configured_coupled_library = coupled_strategy_library_path or os.environ.get(
            "CORE_RETROSYNTHESIS_COUPLED_LIBRARY"
        )
        self.coupled_strategy_library_path = Path(
            configured_coupled_library or DEFAULT_COUPLED_STRATEGY_LIBRARY_PATH
        )
        configured_coupled_catalog = coupled_strategy_catalog_path or os.environ.get(
            "CORE_RETROSYNTHESIS_COMPOSITE_CATALOG"
        )
        self.coupled_strategy_catalog_path = Path(
            configured_coupled_catalog or DEFAULT_COMPOSITE_STRATEGY_CATALOG_PATH
        )
        if self._processed_release is not None:
            declared = self._processed_release.manifest["artifacts"]
            if not configured_coupled_library and "composite_library" in declared:
                self.coupled_strategy_library_path = self._processed_release.artifact("composite_library")
            if not configured_coupled_catalog and "composite_catalog" in declared:
                self.coupled_strategy_catalog_path = self._processed_release.artifact("composite_catalog")
        # An explicitly supplied legacy index is an intentional test/runtime
        # override unless a stock portfolio was also explicitly configured.
        self._prefer_stock_portfolio = bool(configured_stock_portfolio) or (
            literature_index_path is None
        )
        self._recommenders: Dict[
            tuple[str, int, int, bool, bool], GenericConditionRecommender
        ] = {}
        self._lock = RLock()
        self._feature_mapping_provider: RxnMapperProvider | None = None
        self._reference_catalogs: Dict[
            tuple[str, int, int], Dict[str, Dict[str, Any]]
        ] = {}
        self._experimental_detail_catalogs: Dict[
            tuple[str, int, int], Dict[str, Dict[str, Any]]
        ] = {}
        self._retrosynthesis_libraries: Dict[
            tuple[str, int, int], GenericTemplateLibrary
        ] = {}
        self._forward_libraries: Dict[tuple[str, int, int], ForwardOperatorLibrary] = {}
        self._composite_strategy_catalogs: Dict[
            tuple[str, int, int], CompositeStrategyCatalog
        ] = {}
        self._compound_registry_identities: (
            tuple[frozenset[str], frozenset[str]] | None
        ) = None

    def propose_fragment_queries(self, request: FragmentQueryAlternativesRequest) -> Dict[str, Any]:
        """Preview query edits through the shared taxonomy implementation."""
        from reactive_taxonomy.fragment_broadening import propose_fragment_queries

        result = propose_fragment_queries(**request.model_dump())
        if request.query_format == "smiles":
            result["query_atom_indices_svg"] = render_molecule_image_bytes(
                request.query, size=(520, 300), image_format="svg",
                render_preset="current", show_atom_indices=True,
            ).decode("utf-8")
        for variant in result["variants"]:
            variant["target_highlight_svg"] = render_molecule_image_bytes(
                result["target_smiles"], size=(420, 220), image_format="svg",
                render_preset="web_consistent", highlight_atom_indices=tuple(variant["target_atom_ids"]),
            ).decode("utf-8")
        return result

    def investigate_fragment_precedent(self, request: FragmentInvestigationRequest) -> Dict[str, Any]:
        """Read current indexed evidence and test the selected source in memory."""
        from condition_recommender.fragment_search import search_fragment_precedents
        from core_retrosynthesis.fragment_investigation import investigate_fragment_precedent
        from core_retrosynthesis.fragment_guidance import restore_source_smiles

        if not self.fragment_index_path.is_file():
            raise FileNotFoundError("Fragment index unavailable; configure --fragment-index")
        if not self._fragment_search_lock.acquire(blocking=False):
            raise RuntimeError("A fragment search is already running. Try again shortly.")
        try:
            search = search_fragment_precedents(
                self.fragment_index_path, **request.model_dump(exclude={"observation_id"}),
            )
            result = investigate_fragment_precedent(search, request.observation_id, request.target_smiles)
            result["construction_previews"] = []
            seen: set[tuple[int, tuple[int, ...]]] = set()
            try:
                reaction = restore_source_smiles(result["source"]["record"].get("reaction_smiles"))
                products = reaction.split(">")[2].split(".")
                for match in result["source"]["matches"]:
                    if match.get("matched_side", "product") != "product":
                        continue
                    component = match["product_component_index"]
                    for witness in match["witnesses"]:
                        if witness["relationship"] != "constructed" or witness["kind"] != "formed":
                            continue
                        atoms = tuple(sorted(witness["product_atoms"]))
                        key = (component, atoms)
                        if key in seen or len(seen) >= 3:
                            continue
                        seen.add(key)
                        result["construction_previews"].append({
                            "component_index": component, "product_atom_ids": list(atoms),
                            "svg": render_molecule_image_bytes(
                                products[component], size=(420, 240), image_format="svg",
                                render_preset="web_consistent", highlight_atom_indices=atoms,
                            ).decode("utf-8"),
                        })
                for arm in result["transfer"].get("arms", []):
                    arm["target_highlight_svg"] = render_molecule_image_bytes(
                        result["target_smiles"], size=(420, 240), image_format="svg",
                        render_preset="web_consistent", highlight_atom_indices=tuple(arm["target_atom_ids"]),
                    ).decode("utf-8")
            except (ValueError, IndexError) as exc:
                result["preview_error"] = str(exc)
            return result
        finally:
            self._fragment_search_lock.release()

    def suggest_fragments(self, request: FragmentSuggestionRequest) -> Dict[str, Any]:
        """Generate optional target-derived search regions without loading an index."""
        from reactive_taxonomy.search_fragments import suggest_search_fragments

        result = suggest_search_fragments(**request.model_dump()).to_dict()
        for candidate in result["candidates"]:
            candidate["target_highlight_svg"] = render_molecule_image_bytes(
                result["target_smiles"], size=(420, 220), image_format="svg",
                render_preset="web_consistent",
                highlight_atom_indices=tuple(candidate["target_atom_ids"]),
            ).decode("utf-8")
        return result

    def find_synthesis_precedents(self, request: SynthesisPrecedentRequest) -> Dict[str, Any]:
        """Compose one bounded discovery request; no operator library required."""
        from condition_recommender.precedent_discovery import find_synthesis_precedents

        if not self._fragment_search_lock.acquire(blocking=False):
            raise RuntimeError("A fragment search is already running. Try again shortly.")
        try:
            return find_synthesis_precedents(self.fragment_index_path, **request.model_dump())
        finally:
            self._fragment_search_lock.release()

    def search_fragments(self, request: FragmentSearchRequest) -> Dict[str, Any]:
        """Use the standalone search with one active library load per runtime.

        The domain search checks a cooperative deadline between bounded batches.
        Reject concurrent calls instead of queueing multiple large index loads.
        """
        from condition_recommender.fragment_search import search_fragment_precedents

        if not self.fragment_index_path.is_file():
            raise FileNotFoundError(
                "Fragment index unavailable. Configure --fragment-index or "
                "FRAGMENT_PRECEDENT_INDEX with a prepared fragment index."
            )
        if not self._fragment_search_lock.acquire(blocking=False):
            raise RuntimeError("A fragment search is already running. Try again shortly.")
        try:
            return search_fragment_precedents(
                self.fragment_index_path, **request.model_dump(exclude_none=True)
            )
        finally:
            self._fragment_search_lock.release()

    def fragment_guided_retrosynthesize(
        self, request: FragmentGuidedRetrosynthesisRequest,
    ) -> Dict[str, Any]:
        """Compose bounded discovery and the canonical deterministic experiment."""
        from condition_recommender.fragment_search import search_fragment_precedents
        from core_retrosynthesis.fragment_guidance import (
            DEFAULT_POLICY, load_policy,
            project_construction_guidance,
        )

        if not self.fragment_index_path.is_file():
            raise FileNotFoundError(
                "Fragment index unavailable. Configure --fragment-index or "
                "FRAGMENT_PRECEDENT_INDEX with a prepared fragment index."
            )
        if not self._fragment_search_lock.acquire(blocking=False):
            raise RuntimeError("A fragment search is already running. Try again shortly.")
        started = time.monotonic()
        try:
            policy = load_policy(DEFAULT_POLICY)
            policy.update({key: getattr(request, key) for key in (
                "query_limit", "max_focus_bonds", "top_k",
            )})
            suggestions = self.suggest_fragments(FragmentSuggestionRequest(
                target_smiles=request.target_smiles, limit=request.query_limit,
            ))
            library = self._get_retrosynthesis_library(request.library_mode)
            searches = []
            for candidate in suggestions["candidates"]:
                result = search_fragment_precedents(
                    self.fragment_index_path, candidate["query"],
                    query_format=candidate["query_format"], topology=candidate["topology"],
                    limit=policy["hit_limit"], timeout_seconds=policy["search_timeout_seconds"],
                    target_smiles=suggestions["target_smiles"],
                )
                searches.append({
                    "candidate_id": candidate["candidate_id"],
                    "artifact_ref": f"query:{candidate['candidate_id']}",
                    "execution_status": "completed", "result": result,
                })
            guidance = project_construction_guidance(suggestions, searches, policy)
            return self._finish_fragment_transfer(
                suggestions, guidance, searches, policy, request.library_mode,
                started, library=library,
            )
        finally:
            self._fragment_search_lock.release()

    def transfer_fragment_precedents(self, request: FragmentTransferRequest) -> Dict[str, Any]:
        """Recheck the edited query and selected indexed sources before transfer."""
        from condition_recommender.fragment_search import search_fragment_precedents
        from core_retrosynthesis.fragment_guidance import (
            DEFAULT_POLICY, load_policy, project_selected_query_guidance,
        )
        from reactive_taxonomy.molecule_comparison import compare_molecules

        if not self.fragment_index_path.is_file():
            raise FileNotFoundError("Fragment index unavailable; configure --fragment-index")
        if not self._fragment_search_lock.acquire(blocking=False):
            raise RuntimeError("A fragment search is already running. Try again shortly.")
        started = time.monotonic()
        try:
            search = search_fragment_precedents(self.fragment_index_path, **{
                key: getattr(request, key) for key in (
                    "query", "query_format", "topology", "limit", "timeout_seconds", "target_smiles",
                )
            })
            policy = load_policy(DEFAULT_POLICY)
            policy.update(top_k=request.top_k, max_focus_bonds=request.max_focus_bonds)
            projected = project_selected_query_guidance(
                request.target_smiles, search, request.selected_observation_ids, policy,
            )
            result = self._finish_fragment_transfer(
                projected["suggestions"], projected["guidance"], [], policy,
                request.library_mode, started, include_baseline=request.include_baseline,
            )
            result["query_search"] = search
            comparisons = []
            for hit in search["hits"]:
                if hit["observation_id"] not in request.selected_observation_ids:
                    continue
                try:
                    comparison = compare_molecules(
                        hit["product_smiles"], result["target_smiles"],
                        core_smiles=(request.query if request.query_format == "smiles"
                                     and request.topology == "preserve_rings" else None),
                        timeout_seconds=2,
                    ).to_dict()
                except ValueError as exc:
                    comparison = {"status": "unavailable", "error": str(exc)}
                comparisons.append({
                    "observation_id": hit["observation_id"], "reaction_id": hit["reaction_id"],
                    "comparison": comparison,
                })
            result["source_comparisons"] = comparisons
            result["limitations"].extend([
                "Transfer rechecks the query and selected IDs against the current local index.",
                "All bounded target alignments are alternative hypotheses; truncated enumeration cannot seed guidance.",
                "An edited query is recorded as an edit; logical broadening is not inferred from text changes.",
                "Molecular differences are structural comparisons, not validated condition transfer or experimental feasibility.",
            ])
            result["execution"]["elapsed_seconds"] = time.monotonic() - started
            return result
        finally:
            self._fragment_search_lock.release()

    def _finish_fragment_transfer(
        self, suggestions: Dict[str, Any], guidance: Dict[str, Any],
        searches: list[Dict[str, Any]], policy: Dict[str, Any], library_mode: str,
        started: float, *, library: GenericTemplateLibrary | None = None,
        include_baseline: bool = True,
    ) -> Dict[str, Any]:
        """Render and serialize the shared single-step evaluation contract."""
        from core_retrosynthesis.fragment_guidance import evaluate_transfers

        library = library if library is not None else self._get_retrosynthesis_library(library_mode)
        for bond in guidance["focus_bonds"]:
            bond["target_highlight_svg"] = render_molecule_image_bytes(
                suggestions["target_smiles"], size=(420, 220), image_format="svg",
                render_preset="web_consistent",
                highlight_atom_indices=tuple(bond["target_atom_ids"]),
            ).decode("utf-8")
        transfers = evaluate_transfers(
            {"guidance": guidance, "policy": policy, "include_baseline": include_baseline}, library=library,
            repeat=False, source_library_path=None,
        )
        resources = {}
        for name, path in (
            ("fragment_index", self.fragment_index_path),
            ("operator_library", self._retrosynthesis_library_path(library_mode)),
        ):
            stat = path.stat()
            resources[name] = {
                "name": path.name, "size_bytes": stat.st_size,
                "mtime_ns": stat.st_mtime_ns,
            }
        return {
            "schema_version": "fragment_guided_retrosynthesis.v1",
            "target_smiles": suggestions["target_smiles"],
            "library_mode": library_mode, "policy": policy,
            "suggestions": suggestions, "searches": searches,
            "guidance": guidance, "transfers": transfers,
            "resources": resources, "library_definition": library.definition,
            "execution": {"elapsed_seconds": time.monotonic() - started},
            "limitations": [
                "Experimental single-step proposals; no complete route or stock assessment.",
                "Guidance uses returned hit samples; partial searches and unresolved embeddings are excluded.",
                "Guided arms receive more total search work than the baseline. Counts do not measure accuracy improvement.",
                "No admitted source operator or no proposal is a bounded coverage result, not evidence of impossible synthesis.",
                "Forward signature agreement does not establish experimental yield or feasibility.",
                "Interactive calls are not independently reviewed or untouched benchmark evaluations; JSON export retains evidence.",
            ],
        }

    def _registered_compound_identities(
        self,
    ) -> tuple[frozenset[str], frozenset[str]]:
        """Return exact canonical SMILES and full InChIKeys from the registry."""

        with self._lock:
            if self._compound_registry_identities is None:
                identities = tuple(
                    molecule_identity(substance.smiles)
                    for substance in load_substances()
                    if substance.smiles
                )
                self._compound_registry_identities = (
                    frozenset(
                        identity.canonical_smiles
                        for identity in identities
                        if identity is not None
                    ),
                    frozenset(
                        identity.inchi_key
                        for identity in identities
                        if identity is not None and identity.inchi_key is not None
                    ),
                )
            return self._compound_registry_identities

    @staticmethod
    def _is_terminal_stock_match(match: Any) -> bool:
        """Return whether a stock match has current terminal-grade evidence."""

        if match is None:
            return False
        return any(
            str(record.get("terminal_eligible") or "").casefold() == "true"
            for record in match.source_records
        )

    def planning_stock(self, smiles: str) -> Dict[str, Any]:
        """Look up exact local supplier evidence without deciding to stop a route."""
        from datetime import datetime, timezone

        identity = molecule_identity(smiles)
        if identity is None:
            raise ValueError("Invalid molecule for stock lookup")
        result = {
            "smiles": identity.canonical_smiles,
            "status": "unavailable",
            "checked_at": datetime.now(timezone.utc).isoformat(),
            "source_records": [],
        }
        if not (self._prefer_stock_portfolio and self.stock_portfolio_path.is_file()):
            return result
        portfolio = StockPortfolio(self.stock_portfolio_path)
        try:
            match = portfolio.lookup(identity)
            result.update(
                status="verified_stock_match" if self._is_terminal_stock_match(match) else "no_verified_match",
                source_records=list(match.source_records) if match else [],
                occurrence_count=match.occurrence_count if match else 0,
                portfolio_name=self.stock_portfolio_path.name,
            )
            return result
        finally:
            portfolio.close()

    def _precursor_realism_scorer(self):
        """Open configured evidence stores and return a scorer plus close hook."""

        stock = (
            StockPortfolio(self.stock_portfolio_path)
            if self._prefer_stock_portfolio and self.stock_portfolio_path.is_file()
            else None
        )
        literature = (
            CanonicalMoleculeIndex(self.literature_index_path)
            if self.literature_index_path.is_file()
            else None
        )
        registry_smiles, registry_inchi_keys = self._registered_compound_identities()

        def evidence(identity: MoleculeIdentity) -> PrecursorEvidence:
            stock_match = stock.lookup(identity) if stock is not None else None
            literature_match = (
                literature.lookup(identity) if literature is not None else None
            )
            return PrecursorEvidence(
                buyable=self._is_terminal_stock_match(stock_match),
                in_compound_registry=(
                    identity.canonical_smiles in registry_smiles
                    or (
                        identity.inchi_key is not None
                        and identity.inchi_key in registry_inchi_keys
                    )
                ),
                in_literature=(literature_match is not None),
            )

        def score(precursors: str):
            return assess_precursor_components(precursors, evidence)

        def close() -> None:
            if stock is not None:
                stock.close()
            if literature is not None:
                literature.close()

        return score, close

    def _index_path(self, library_mode: str) -> Path:
        """Resolve one isolated Full or Compact runtime index."""
        mode = library_mode.strip().casefold()
        if mode not in {"full", "compact"}:
            raise ValueError(f"unsupported library mode: {library_mode}")
        if self._processed_release is not None:
            return self._processed_release.artifact("condition_index") if mode == "full" else self.library_root / "compact_mode_removed.sqlite"
        if self._configured_index_path is not None and mode == "full":
            return self._configured_index_path
        candidate = self.library_root / mode / "generic_index.sqlite"
        if mode == "full" and not candidate.is_file():
            legacy = self.library_root / "generic_index.sqlite"
            if legacy.is_file() or self._configured_index_path is None:
                return legacy
        return candidate

    def _retrosynthesis_library_path(self, library_mode: str) -> Path:
        """Resolve the immutable operator library for one web mode."""

        mode = library_mode.strip().casefold()
        if mode not in {"full", "compact"}:
            raise ValueError(f"unsupported library mode: {library_mode}")
        if self._operator_release is not None:
            return self._operator_release.artifact("retro_library") if mode == "full" else self.retrosynthesis_library_root / "compact_mode_removed.json.gz"
        return self.retrosynthesis_library_root / mode / "operator_library_v3.json.gz"

    def _get_retrosynthesis_library(
        self,
        library_mode: str,
    ) -> GenericTemplateLibrary:
        """Load and cache one versioned executable operator library."""

        path = self._retrosynthesis_library_path(library_mode)
        if not path.is_file():
            raise FileNotFoundError(
                "retrosynthesis operator library is unavailable for "
                f"{library_mode} mode"
            )
        stat = path.stat()
        key = (str(path.resolve()), stat.st_size, stat.st_mtime_ns)
        with self._lock:
            cached = self._retrosynthesis_libraries.get(key)
            if cached is not None:
                return cached
            for old_key in tuple(self._retrosynthesis_libraries):
                if old_key[0] == key[0] and old_key[1:] != key[1:]:
                    self._retrosynthesis_libraries.pop(old_key, None)
            library = load_generic_library(path)
            self._retrosynthesis_libraries[key] = library
            return library

    def _get_coupled_strategy_library(self) -> GenericTemplateLibrary:
        """Load the isolated experimental route-step operator library."""

        path = self.coupled_strategy_library_path
        if not path.is_file():
            raise FileNotFoundError(
                "experimental coupled-strategy operator library is unavailable"
            )
        stat = path.stat()
        key = (str(path.resolve()), stat.st_size, stat.st_mtime_ns)
        with self._lock:
            cached = self._retrosynthesis_libraries.get(key)
            if cached is not None:
                return cached
            library = load_generic_library(path)
            self._retrosynthesis_libraries[key] = library
            return library

    def _get_composite_strategy_catalog(self) -> CompositeStrategyCatalog:
        """Load reusable operator pairs independently of evaluation cases."""

        path = self.coupled_strategy_catalog_path
        if not path.is_file():
            raise FileNotFoundError(
                "experimental composite-strategy catalogue is unavailable"
            )
        stat = path.stat()
        key = (str(path.resolve()), stat.st_size, stat.st_mtime_ns)
        with self._lock:
            cached = self._composite_strategy_catalogs.get(key)
            if cached is not None:
                return cached
            panel = load_composite_strategy_catalog(path)
            self._composite_strategy_catalogs[key] = panel
            return panel

    def _forward_library_path(self, library_mode: str) -> Path:
        """Resolve an optional prebuilt forward-operator artifact."""

        mode = library_mode.strip().casefold()
        if mode not in {"full", "compact"}:
            raise ValueError(f"unsupported library mode: {library_mode}")
        if self._operator_release is not None:
            return self._operator_release.artifact("forward_library") if mode == "full" else self.retrosynthesis_library_root / "compact_mode_removed.json.gz"
        return (
            self.retrosynthesis_library_root
            / mode
            / "forward_operator_library_v1.json.gz"
        )

    def _get_forward_library(self, library_mode: str) -> ForwardOperatorLibrary:
        """Load a prebuilt forward library or derive and cache it once."""

        prepared_path = self._forward_library_path(library_mode)
        prepared_current = self._prepared_forward_library_current(library_mode)
        source_path = (
            prepared_path
            if prepared_current
            else self._retrosynthesis_library_path(library_mode)
        )
        if not source_path.is_file():
            raise FileNotFoundError(
                "forward operator source library is unavailable for "
                f"{library_mode} mode"
            )
        stat = source_path.stat()
        key = (str(source_path.resolve()), stat.st_size, stat.st_mtime_ns)
        with self._lock:
            cached = self._forward_libraries.get(key)
            if cached is not None:
                return cached
            for old_key in tuple(self._forward_libraries):
                if old_key[0] == key[0] and old_key[1:] != key[1:]:
                    self._forward_libraries.pop(old_key, None)
            if prepared_current:
                library = load_forward_library(prepared_path)
            else:
                library = build_forward_library(
                    self._get_retrosynthesis_library(library_mode)
                )
            self._forward_libraries[key] = library
            return library

    def _prepared_forward_library_current(self, library_mode: str) -> bool:
        """Check freshness of the forward artifact paired with a retro build."""

        prepared = self._forward_library_path(library_mode)
        source = self._retrosynthesis_library_path(library_mode)
        return prepared.is_file() and (
            not source.is_file()
            or prepared.stat().st_mtime_ns >= source.stat().st_mtime_ns
        )

    def _get_reference_catalog(
        self, index_path: str | Path
    ) -> Dict[str, Dict[str, Any]]:
        """Load and cache the reference artifact paired with the active index."""

        normalized_index_path = Path(index_path)
        if (normalized_index_path.parent / "catalogs.sqlite").is_file():
            return load_reference_catalog(normalized_index_path)
        catalog_path = normalized_index_path.parent / REFERENCE_CATALOG_FILENAME
        if not catalog_path.is_file():
            return {}
        stat = catalog_path.stat()
        key = (str(catalog_path.resolve()), stat.st_size, stat.st_mtime_ns)
        with self._lock:
            if key not in self._reference_catalogs:
                self._reference_catalogs[key] = load_reference_catalog(
                    normalized_index_path
                )
            return self._reference_catalogs[key]

    def _get_experimental_detail_catalog(
        self, index_path: str | Path
    ) -> Dict[str, Dict[str, Any]]:
        """Load and cache observed procedures paired with the active index."""

        normalized_index_path = Path(index_path)
        if (normalized_index_path.parent / "catalogs.sqlite").is_file():
            return load_experimental_detail_catalog(normalized_index_path)
        catalog_path = (
            normalized_index_path.parent / EXPERIMENTAL_DETAIL_CATALOG_FILENAME
        )
        if not catalog_path.is_file():
            return {}
        stat = catalog_path.stat()
        key = (str(catalog_path.resolve()), stat.st_size, stat.st_mtime_ns)
        with self._lock:
            if key not in self._experimental_detail_catalogs:
                self._experimental_detail_catalogs[key] = (
                    load_experimental_detail_catalog(normalized_index_path)
                )
            return self._experimental_detail_catalogs[key]

    def _cache_key(
        self,
        index_path: Path,
        *,
        use_rxnmapper: bool,
        include_review: bool,
    ) -> tuple[str, int, int, bool, bool]:
        resolved = index_path.resolve()
        stat = resolved.stat()
        return (
            str(resolved),
            stat.st_size,
            stat.st_mtime_ns,
            use_rxnmapper,
            include_review,
        )

    def _get_recommender(
        self,
        *,
        library_mode: str,
        use_rxnmapper: bool,
        include_review: bool,
    ) -> GenericConditionRecommender:
        index_path = self._index_path(library_mode)
        if not index_path.is_file():
            raise FileNotFoundError(
                "recommendation index is unavailable for "
                f"{library_mode} mode: {index_path}"
            )
        if use_rxnmapper and not RxnMapperProvider.is_available():
            raise RuntimeError("RXNMAPPER_UNAVAILABLE")
        key = self._cache_key(
            index_path,
            use_rxnmapper=use_rxnmapper,
            include_review=include_review,
        )
        shared_core_path = None
        if self.shared_core_enabled:
            projection_source = index_path
            if include_review and index_path.name.casefold() == "generic_index.sqlite":
                review_source = index_path.with_name("generic_review_index.sqlite")
                if review_source.is_file():
                    projection_source = review_source
            shared_core_path = projection_source.with_suffix(".shared_core.sqlite")
            if not shared_core_path.is_file():
                raise FileNotFoundError(
                    "Shared-core artifact is unavailable for this library; "
                    "build it with python -m condition_recommender.shared_core_cli build"
                )
            projection_stat = shared_core_path.stat()
            key = (*key, projection_stat.st_size, projection_stat.st_mtime_ns)
        with self._lock:
            cached = self._recommenders.get(key)
            if cached is not None:
                return cached
            for old_key in tuple(self._recommenders):
                if old_key[0] == key[0] and old_key[1:3] != key[1:3]:
                    self._recommenders.pop(old_key, None)
            recommender = GenericConditionRecommender.from_path(
                index_path,
                mapping_provider=(RxnMapperProvider() if use_rxnmapper else None),
                include_review=include_review,
                shared_core_path=shared_core_path,
                use_shared_core=self.shared_core_enabled,
            )
            self._recommenders[key] = recommender
            return recommender

    def capabilities(self) -> Dict[str, Any]:
        """Report local feature availability without exposing absolute paths."""

        mode_paths = {mode: self._index_path(mode) for mode in ("full", "compact")}
        library_modes = {}
        for mode, path in mode_paths.items():
            custom = (
                mode == "full"
                and self._configured_index_path is not None
                and path.resolve()
                != (self.library_root / "full" / "generic_index.sqlite").resolve()
            )
            summary = {"row_count": None, "index_id": None}
            if path.suffix == ".sqlite" and path.is_file():
                try:
                    summary = sqlite_generic_index_summary(path)
                except (OSError, ValueError, sqlite3.DatabaseError):
                    pass
            library_modes[mode] = {
                "label": "Complete dataset" if self._processed_release is not None and mode == "full" else "Custom index" if custom else mode.title(),
                "index_name": path.name,
                "index_available": path.is_file(),
                "custom_index": custom,
                **summary,
            }
        retrosynthesis_paths = {
            mode: self._retrosynthesis_library_path(mode)
            for mode in ("full", "compact")
        }
        forward_paths = {
            mode: self._forward_library_path(mode) for mode in ("full", "compact")
        }
        default_retrosynthesis_mode = (
            "full" if self._operator_release is not None or retrosynthesis_paths["full"].is_file() else "compact"
        )
        coupled_strategy_available = (
            self.coupled_strategy_library_path.is_file()
            and self.coupled_strategy_catalog_path.is_file()
        )
        coupled_strategy_count = 0
        if coupled_strategy_available:
            try:
                coupled_strategy_count = len(
                    self._get_composite_strategy_catalog().strategies
                )
            except (OSError, ValueError):
                coupled_strategy_available = False
        return {
            "service": "reaction-condition-recommender",
            "fragment_search": self.fragment_index_path.is_file(),
            "synthesis_precedent_discovery": self.fragment_index_path.is_file(),
            "fragment_suggestions": True,
            "fragment_guided_retrosynthesis": (
                self.fragment_index_path.is_file()
                and any(path.is_file() for path in retrosynthesis_paths.values())
            ),
            "recommendation_engine": (
                "shared_reaction_core.v2" if self.shared_core_enabled else "baseline"
            ),
            "index_name": mode_paths["full"].name,
            "index_available": mode_paths["full"].is_file(),
            "exact_experiments": bool(
                self._experiment_release and "evidence_catalog" in self._experiment_release.manifest["artifacts"]
                and os.environ.get("CONDITION_RECOMMENDER_LIBRARY_MODE", "full") == "full"
            ),
            "default_library_mode": "full",
            "library_modes": library_modes,
            "loaded_runtime_variants": len(self._recommenders),
            "rxnmapper_available": RxnMapperProvider.is_available(),
            "recommendation": True,
            "weak_label_recommendation": (
                self.weak_label_records_path.is_file()
                and weak_label_recipe_catalog_path(
                    self.weak_label_records_path
                ).is_file()
            ),
            "weak_label_dataset_name": self.weak_label_records_path.name,
            "featurization": True,
            "reaction_rendering": True,
            "forward_synthesis": any(
                path.is_file() for path in retrosynthesis_paths.values()
            ),
            "retrosynthesis": any(
                path.is_file() for path in retrosynthesis_paths.values()
            ),
            "multistep_retrosynthesis": (
                (
                    (
                        self._prefer_stock_portfolio
                        and self.stock_portfolio_path.is_file()
                    )
                    or self.literature_index_path.is_file()
                )
                and any(path.is_file() for path in retrosynthesis_paths.values())
            ),
            "coupled_strategy_retrosynthesis": coupled_strategy_available,
            "coupled_strategy_catalog_size": coupled_strategy_count,
            "coupled_strategy_library_name": (self.coupled_strategy_library_path.name),
            "coupled_strategy_catalog_name": self.coupled_strategy_catalog_path.name,
            "literature_molecule_index_available": self.literature_index_path.is_file(),
            "literature_molecule_index_name": self.literature_index_path.name,
            "stock_portfolio_available": (
                self._prefer_stock_portfolio and self.stock_portfolio_path.is_file()
            ),
            "stock_portfolio_name": self.stock_portfolio_path.name,
            "default_retrosynthesis_library_mode": (default_retrosynthesis_mode),
            "retrosynthesis_library_modes": {
                mode: {
                    "label": mode.title(),
                    "library_name": path.name,
                    "library_available": path.is_file(),
                }
                for mode, path in retrosynthesis_paths.items()
            },
            "forward_library_modes": {
                mode: {
                    "label": mode.title(),
                    "library_name": (
                        forward_paths[mode].name
                        if self._prepared_forward_library_current(mode)
                        else path.name
                    ),
                    "library_available": path.is_file(),
                    "prepared": self._prepared_forward_library_current(mode),
                }
                for mode, path in retrosynthesis_paths.items()
            },
            "local_only": True,
        }

    def ranking_profiles(self) -> tuple[Dict[str, Any], ...]:
        """Expose declarative chemist ranking profiles."""

        profiles = []
        for value in available_ranking_profiles():
            payload = dict(value)
            resolved = resolve_ranking_preferences(
                ChemistRankingPreferences(profile_id=payload["profile_id"])
            )
            payload["weights"] = dict(resolved.weights)
            profiles.append(payload)
        return tuple(profiles)

    def prepare_reaction(self, reaction_smiles: str) -> Dict[str, Any]:
        """Validate a reaction and return any source-completion proposal."""

        proposal = propose_reaction_completion(reaction_smiles.strip())
        return {
            "valid": True,
            "input_reaction_smiles": proposal.query_reaction_smiles,
            "completion_proposal": proposal.to_dict(),
            "warnings": list(proposal.warnings),
        }

    @staticmethod
    def _completion_selections(
        reaction_smiles: str,
        choices: tuple[Any, ...],
    ) -> tuple[Any, ...]:
        proposal = propose_reaction_completion(reaction_smiles)
        if not proposal.requirements:
            if choices:
                raise ValueError("REACTION_COMPLETION_NOT_REQUIRED")
            return ()
        expected = {value.requirement_id for value in proposal.requirements}
        supplied = [value.requirement_id for value in choices]
        if set(supplied) != expected or len(supplied) != len(expected):
            raise ValueError("REACTION_COMPLETION_CHOICES_INCOMPLETE")
        selections = tuple(
            build_completion_selection(
                proposal,
                choice.requirement_id,
                option_id=choice.option_id,
                custom_identifier=choice.custom_identifier,
            )
            for choice in choices
        )
        validate_completion_selections(proposal, selections)
        return selections

    def recommend(self, request: RecommendationRequest) -> Dict[str, Any]:
        """Execute the selected generic or explicitly weak-label use case."""

        reaction_smiles = request.reaction_smiles.strip()
        if request.recommendation_mode != "generic":
            if request.completion_choices:
                raise ValueError("WEAK_LABEL_COMPLETION_UNSUPPORTED")
            result = recommend_weak_label_conditions(
                reaction_smiles,
                records_path=self.weak_label_records_path,
                top_k=request.top_k,
                mode=(
                    "screening"
                    if request.recommendation_mode == "weak_label_screening"
                    else "fallback"
                ),
            )
            return result.to_dict()
        selections = self._completion_selections(
            reaction_smiles,
            request.completion_choices,
        )
        ranking = request.ranking_preferences
        preferences = ChemistRankingPreferences(
            profile_id=ranking.profile_id,
            weights=dict(ranking.weights),
            customized=bool(ranking.weights),
        )
        recommender = self._get_recommender(
            library_mode=request.library_mode,
            use_rxnmapper=request.use_rxnmapper,
            include_review=request.unrestricted_fallback,
        )
        result = recommender.recommend(
            reaction_smiles,
            top_k=request.top_k,
            minimum_pool_size=request.minimum_pool_size,
            search_scope=request.search_scope,
            unrestricted_fallback=request.unrestricted_fallback,
            ranking_preferences=preferences,
            completion_selections=selections,
        )
        reference_catalog = self._get_reference_catalog(recommender.source_path)
        experimental_catalog = self._get_experimental_detail_catalog(
            recommender.source_path
        )
        payload = attach_recommendation_references(
            result.to_dict(),
            reference_catalog,
        )
        payload = attach_recommendation_experimental_details(
            payload,
            experimental_catalog,
        )
        return attach_condition_precedents(
            payload,
            reference_catalog,
            experimental_catalog,
        )

    def _source_experiment_catalog(self, library_mode: str) -> tuple[ProcessedCatalog | None, Path | None]:
        """Resolve only the source catalog and fragment index bound to the selected library."""
        release = self._experiment_release if library_mode == "full" else None
        if release is None or "evidence_catalog" not in release.manifest["artifacts"]:
            return None, None
        catalog = ProcessedCatalog(release.artifact("evidence_catalog"))
        expected_id = release.manifest.get("coverage", {}).get("evidence_catalog", {}).get("catalog_id")
        if expected_id and catalog.catalog_id != expected_id:
            raise ValueError("Evidence catalog identity differs from the selected release")
        fragment = release.artifact("fragment_index") if "fragment_index" in release.manifest["artifacts"] else None
        return catalog, fragment

    def exact_experiments(self, request: ExactExperimentsRequest) -> Dict[str, Any]:
        """Read observation-bound conditions without loading a ranker or mapping a query."""
        from condition_recommender.reported_experiments import (
            ReportedExperimentLookup, lookup_reported_experiments,
        )

        reaction = request.reaction_smiles.strip()
        release = self._experiment_release if request.library_mode == "full" else None
        metadata = {"library_mode": request.library_mode, "release_id": release.manifest["release_id"] if release else None}
        if request.completion_choices:
            selections = self._completion_selections(reaction, request.completion_choices)
            completed, warnings = build_completed_reaction_smiles(reaction, selections)
            if not completed or warnings or any(s.selection_kind != "registered_substance" for s in selections):
                return {
                    **ReportedExperimentLookup.unavailable(scope="completion_without_structure").to_dict(),
                    "query_reaction_smiles": None, **metadata,
                }
            reaction = completed

        try:
            catalog, fragment = self._source_experiment_catalog(request.library_mode)
            result = lookup_reported_experiments(reaction, catalog, fragment_index=fragment, limit=request.limit)
        except (OSError, ValueError, sqlite3.DatabaseError):
            result = ReportedExperimentLookup.unavailable()
        return {**result.to_dict(), "query_reaction_smiles": reaction, **metadata}

    def step_evidence(self, request: StepEvidenceRequest) -> Dict[str, Any]:
        """Return the same bounded step assessment used to inspect a proposed route."""
        from condition_recommender import assess_step_plausibility, assess_step_recipe_evidence

        engine = self._get_recommender(library_mode=request.library_mode, use_rxnmapper=False, include_review=False)
        if engine.shared_core_index is None:
            raise RuntimeError("Step evidence requires the shared-core index for this library.")
        reaction = request.reaction_smiles.strip()
        limits = {"candidate_limit": request.candidate_limit, "match_limit": request.match_limit}
        recipe_evidence = None
        if request.recipe is None:
            assessment = assess_step_plausibility(reaction, engine.index, engine.shared_core_index, **limits)
        else:
            catalog, fragment = self._source_experiment_catalog(request.library_mode)
            view = assess_step_recipe_evidence(
                reaction, request.recipe, engine.index, engine.shared_core_index,
                catalog=catalog, fragment_index=fragment, **limits,
            )
            assessment = view.step_assessment
            recipe_evidence = view.to_dict()
            del recipe_evidence["step_assessment"]
        catalog = self._get_reference_catalog(engine.source_path)
        procedures = self._get_experimental_detail_catalog(engine.source_path)
        displayed = (*assessment.matches, assessment.closest_match, assessment.closest_adverse_match)
        ids = dict.fromkeys(m.precedent.reference_id for m in displayed if m and m.precedent.reference_id)
        observations = {m.precedent.observation_id: m.precedent for m in displayed if m and m.precedent.observation_id}
        bound_procedures = {}
        for identity, row in observations.items():
            procedure = procedures.get(f"observation:{identity}") or {}
            if (procedure.get("observation_id") == identity and procedure.get("reaction_id") == row.reaction_id
                    and procedure.get("reference_id") == row.reference_id and procedure.get("procedure_text")):
                bound_procedures[identity] = procedure["procedure_text"]
        return {**assessment.to_dict(), "references": {key: catalog[key] for key in ids if key in catalog},
                "procedures_by_observation": bound_procedures, "recipe_evidence": recipe_evidence}

    def reaction_context(self, request: ReactionContextRequest) -> Dict[str, Any]:
        """Compose advisory planning without rebuilding libraries during requests."""
        from chem_coworker.reaction_context import explore_reaction_context

        def forward_library() -> ForwardOperatorLibrary:
            if not self._prepared_forward_library_current(request.library_mode):
                raise FileNotFoundError("PREBUILT_FORWARD_LIBRARY_UNAVAILABLE_OR_STALE")
            return self._get_forward_library(request.library_mode)

        def recommend(reaction: str, **kwargs: Any) -> Any:
            return self._get_recommender(
                library_mode=request.library_mode, use_rxnmapper=False,
                include_review=False,
            ).recommend(reaction, **kwargs)

        return {
            **explore_reaction_context(
                request.reaction_smiles.strip(), forward_library=forward_library,
                retro_library=lambda: self._get_retrosynthesis_library(request.library_mode),
                recommend=recommend,
            ),
            "library_mode": request.library_mode,
        }

    def analyze_features(
        self,
        request: FeatureAnalysisRequest,
    ) -> Dict[str, Any]:
        """Auto-detect and featurize one molecule or reaction."""

        value = request.input_smiles.strip()
        mapping_provider = None
        if detect_input_kind(value) == "reaction" and request.use_rxnmapper:
            if not RxnMapperProvider.is_available():
                raise RuntimeError("RXNMAPPER_UNAVAILABLE")
            with self._lock:
                if self._feature_mapping_provider is None:
                    self._feature_mapping_provider = RxnMapperProvider()
                mapping_provider = self._feature_mapping_provider
        return analyze_features(
            value,
            mapping_provider=mapping_provider,
            force_resolved_mapping=request.force_resolved_mapping,
        )

    def retrosynthesize(
        self,
        request: RetrosynthesisRequest,
    ) -> Dict[str, Any]:
        """Apply operators and return hits before slower condition lookup."""

        library = self._get_retrosynthesis_library(request.library_mode)
        template_budget = min(
            300,
            max(
                WEB_RETROSYNTHESIS_BASE_TEMPLATE_BUDGET,
                request.top_k * 10,
            ),
        )
        validation_budget = min(
            100,
            max(
                WEB_RETROSYNTHESIS_BASE_VALIDATION_BUDGET,
                request.top_k * 2,
            ),
        )
        realism_scorer = None

        def close_realism_sources() -> None:
            return None

        if request.use_precursor_realism:
            realism_scorer, close_realism_sources = self._precursor_realism_scorer()
        try:
            search_result = disconnect_strategies_detailed(
                request.target_smiles.strip(),
                library,
                top_k_strategies=request.top_k,
                use_context=request.use_context,
                include_l0=request.include_l0,
                diversify=request.diversify,
                max_templates_to_apply=template_budget,
                max_candidates_to_validate=validation_budget,
                precursor_realism_scorer=realism_scorer,
            )
        finally:
            close_realism_sources()
        candidates = tuple(
            candidate
            for strategy in search_result.strategies
            for candidate in strategy.realizations
        )
        index_path = self._index_path(request.library_mode)
        reference_catalog = self._get_reference_catalog(index_path)
        operator_source = self._retrosynthesis_library_path(request.library_mode)
        if (
            self._operator_release is not None
            and self._operator_release is not self._processed_release
            and "evidence_catalog" in self._operator_release.manifest["artifacts"]
        ):
            operator_source = self._operator_release.artifact("evidence_catalog")
        if operator_source.parent != index_path.parent:
            reference_catalog = ChainMap(
                self._get_reference_catalog(operator_source), reference_catalog,
            )
        templates = {template.template_id: template for template in library.templates}
        forward_library = None
        forward_setup_warning = None
        if request.use_forward_validation:
            try:
                forward_library = self._get_forward_library(request.library_mode)
            except (FileNotFoundError, RuntimeError, ValueError):
                forward_setup_warning = "FORWARD_VALIDATION_UNAVAILABLE"
        forward_validity_counts: Dict[str, int] = {}
        forward_partial_failure = False
        forward_levels = ("L4", "L3", "L2", "L1", "RDCHIRAL")
        if request.include_l0:
            forward_levels += ("L0",)
        serialized = []
        for rank, candidate in enumerate(candidates, start=1):
            value = {
                "rank": rank,
                **candidate.to_dict(),
            }
            condition_query = (
                getattr(
                    candidate,
                    "condition_query_reaction_smiles",
                    "",
                )
                or candidate.proposed_reaction_smiles
            )
            value["condition_evidence"] = _pending_retrosynthesis_conditions(
                condition_query
            )
            if forward_library is not None:
                try:
                    forward_assessment = assess_proposed_step(
                        value["precursor_smiles"],
                        value["target_smiles"],
                        forward_library,
                        operator_hint=value.get("operator_id") or None,
                        levels=forward_levels,
                        top_k=max(10, min(20, request.top_k)),
                        **_web_forward_audit_limits(),
                    )
                except (RuntimeError, ValueError):
                    value["forward_assessment"] = None
                    forward_partial_failure = True
                else:
                    value["forward_assessment"] = _compact_forward_assessment(
                        forward_assessment
                    )
                    validity = forward_assessment.validity
                    forward_validity_counts[validity] = (
                        forward_validity_counts.get(validity, 0) + 1
                    )
            else:
                value["forward_assessment"] = None
            value["condition_precedent_reaction_ids"] = list(
                value.pop("precedent_reaction_ids", ()) or ()
            )
            template = templates.get(candidate.template_id)
            supporting_precedents = []
            seen_support = set()
            for precedent in template.precedents if template is not None else ():
                reaction_smiles = (
                    f"{precedent.precursor_smiles}>>{precedent.product_smiles}"
                )
                support_key = (reaction_smiles, precedent.reference_id)
                if support_key in seen_support:
                    continue
                seen_support.add(support_key)
                reference = reference_catalog.get(precedent.reference_id)
                supporting_precedents.append(
                    {
                        "reaction_id": precedent.reaction_id,
                        "reaction_smiles": reaction_smiles,
                        "reference_record": (
                            dict(reference) if reference is not None else None
                        ),
                    }
                )
            value["supporting_precedents"] = supporting_precedents
            serialized.append(value)
        warnings = [
            "Single-step proposals are generated from source-round-tripped "
            "graph operators and still require chemist review.",
            "Interactive search uses a bounded operator-validation budget; "
            "condition evidence loads progressively for each hit.",
        ]
        if forward_setup_warning is not None:
            warnings.append(forward_setup_warning)
        if forward_partial_failure:
            warnings.append("FORWARD_VALIDATION_PARTIALLY_UNAVAILABLE")
        if request.use_precursor_realism:
            warnings.append(
                "Precursor realism is an experimental heuristic that uses "
                "versioned evidence bonuses and penalty bands; it is not a "
                "probability."
            )
            if not (
                self._prefer_stock_portfolio and self.stock_portfolio_path.is_file()
            ):
                warnings.append(
                    "No supplier stock portfolio was available; buyable "
                    "evidence was treated as absent."
                )
            if not self.literature_index_path.is_file():
                warnings.append(
                    "No literature molecule index was available; literature "
                    "evidence was treated as absent."
                )
        strategic_assessments = tuple(
            getattr(candidate, "strategic_complexity", None)
            for candidate in candidates
            if getattr(candidate, "strategic_complexity", None) is not None
        )
        if (
            strategic_assessments
            and complex_target_requires_strategic_candidate(strategic_assessments[0])
            and not any(assessment.is_strategic for assessment in strategic_assessments)
        ):
            warnings.append("NO_SCAFFOLD_SIMPLIFYING_CANDIDATE_GENERATED")
        grouped = search_result.to_dict()
        enriched = {
            (item["template_id"], item["precursor_smiles"]): item
            for item in serialized
        }
        for strategy in grouped["strategies"]:
            for field in ("representative", "alternate_realizations"):
                items = (
                    [strategy[field]] if field == "representative"
                    else strategy[field]
                )
                items = [
                    enriched[(item["template_id"], item["precursor_smiles"])]
                    for item in items
                ]
                strategy[field] = items[0] if field == "representative" else items
        if grouped["search_diagnostics"]["budget_limited"]:
            warnings.append(
                "SEARCH_BUDGET_LIMITED: some applicable templates or "
                "proposals were not examined."
            )
        if not grouped["search_diagnostics"]["strategy_target_met"]:
            warnings.append(
                "STRATEGY_TARGET_NOT_MET: fewer distinct validated strategies "
                "were found within the attempted tiers and budgets."
            )
        return {
            **grouped,
            "target_smiles": (
                candidates[0].target_smiles
                if candidates
                else request.target_smiles.strip()
            ),
            "library_mode": request.library_mode,
            "valid": bool(candidates),
            "error": None if candidates else "NO_RETROSYNTHESIS_CANDIDATES",
            "schema_version": "2.0",
            "forward_validation_enabled": request.use_forward_validation,
            "forward_validity_counts": dict(sorted(forward_validity_counts.items())),
            "precursor_realism_enabled": request.use_precursor_realism,
            "strategic_complexity_definition_id": (STRATEGIC_COMPLEXITY_DEFINITION_ID),
            "strategic_candidate_count": sum(
                bool(getattr(candidate, "strategic_candidate", False))
                for candidate in candidates
            ),
            "precursor_realism_sources": {
                "buyable": bool(
                    self._prefer_stock_portfolio and self.stock_portfolio_path.is_file()
                ),
                "compound_registry": True,
                "literature": self.literature_index_path.is_file(),
            },
            "library_operator_count": len(library.operators),
            "library_template_count": len(library.templates),
            "warnings": warnings,
        }

    def forward_synthesize(
        self,
        request: ForwardSynthesisRequest,
    ) -> Dict[str, Any]:
        """Predict products and optionally audit a proposed route product."""

        library = self._get_forward_library(request.library_mode)
        levels = ("L4", "L3", "L2", "L1", "RDCHIRAL")
        if request.include_l0:
            levels += ("L0",)
        starting_materials = request.starting_materials.strip()
        condition_profile = (
            request.condition_profile.model_dump()
            if request.condition_profile is not None
            else None
        )
        if request.intended_product and request.intended_product.strip():
            assessment = assess_proposed_step(
                starting_materials,
                request.intended_product.strip(),
                library,
                recipe=request.recipe,
                operator_hint=(
                    request.operator_hint.strip()
                    if request.operator_hint and request.operator_hint.strip()
                    else None
                ),
                levels=levels,
                include_self_reactions=request.include_self_reactions,
                condition_profile=condition_profile,
                top_k=request.top_k,
            )
            assessment_payload = assessment.to_dict()
            prediction = assessment_payload.pop("blind_prediction")
            return {
                "analysis_mode": "step_assessment",
                "library_mode": request.library_mode,
                "valid": bool(prediction["valid"]),
                "schema_version": assessment.schema_version,
                "forward_library_operator_count": len(library.operators),
                "prediction": prediction,
                "assessment": assessment_payload,
            }
        prediction_result = predict_products(
            starting_materials,
            library,
            recipe=request.recipe,
            levels=levels,
            include_self_reactions=request.include_self_reactions,
            condition_profile=condition_profile,
            top_k=request.top_k,
        )
        return {
            "analysis_mode": "blind_prediction",
            "library_mode": request.library_mode,
            "valid": prediction_result.valid,
            "schema_version": prediction_result.schema_version,
            "forward_library_operator_count": len(library.operators),
            "prediction": prediction_result.to_dict(),
            "assessment": None,
        }

    def forward_condition_profiles(self) -> Dict[str, Any]:
        """Expose the versioned chemist-facing condition profile catalog."""

        return condition_profile_catalog()

    def retrosynthesis_conditions(
        self,
        request: RetrosynthesisConditionsRequest,
    ) -> Dict[str, Any]:
        """Load condition evidence independently of disconnection generation."""

        recommender = self._get_recommender(
            library_mode=request.library_mode,
            use_rxnmapper=False,
            include_review=False,
        )
        evidence = recommend_retrosynthesis_conditions(
            request.reaction_smiles.strip(),
            recommender,
            condition_top_k=request.top_k,
            preferred_reaction_ids=tuple(request.preferred_reaction_ids),
        ).to_dict()
        reference_catalog = self._get_reference_catalog(recommender.source_path)
        experimental_catalog = self._get_experimental_detail_catalog(
            recommender.source_path
        )
        recommendation_payload = {
            "recommendations": list(evidence.get("recommendations") or ())
        }
        attach_recommendation_references(
            recommendation_payload,
            reference_catalog,
        )
        attach_recommendation_experimental_details(
            recommendation_payload,
            experimental_catalog,
        )
        attach_condition_precedents(
            recommendation_payload,
            reference_catalog,
            experimental_catalog,
        )
        evidence["recommendations"] = recommendation_payload["recommendations"]
        evidence["forward_assessment"] = None
        if request.use_forward_validation and evidence["recommendations"]:
            recipe = evidence["recommendations"][0].get("resolved_recipe")
            try:
                forward_library = self._get_forward_library(request.library_mode)
                levels = ("L4", "L3", "L2", "L1", "RDCHIRAL")
                if request.include_l0:
                    levels += ("L0",)
                assessment = assess_proposed_step(
                    request.starting_materials or "",
                    request.intended_product or "",
                    forward_library,
                    operator_hint=request.operator_hint or None,
                    recipe=recipe,
                    levels=levels,
                    top_k=10,
                    **_web_forward_audit_limits(),
                )
            except (FileNotFoundError, RuntimeError, ValueError):
                evidence["warnings"].append(
                    "CONDITIONED_FORWARD_VALIDATION_UNAVAILABLE"
                )
            else:
                evidence["forward_assessment"] = _compact_forward_assessment(assessment)
        return evidence

    def multistep_retrosynthesize(
        self,
        request: MultistepRetrosynthesisRequest,
    ) -> Dict[str, Any]:
        """Search short routes using explicit stock and MW terminal rules."""

        library = self._get_retrosynthesis_library(request.library_mode)
        started_at = time.perf_counter()
        stock_path = (
            self.stock_portfolio_path
            if (self._prefer_stock_portfolio and self.stock_portfolio_path.is_file())
            else self.literature_index_path
        )
        stock_type = (
            "supplier_stock_portfolio"
            if (self._prefer_stock_portfolio and self.stock_portfolio_path.is_file())
            else "literature_molecule_index"
        )
        stock_context = (
            StockPortfolio(stock_path)
            if stock_type == "supplier_stock_portfolio"
            else CanonicalMoleculeIndex(stock_path)
        )
        realism_scorer = None

        def close_realism_sources() -> None:
            return None

        if request.use_precursor_realism:
            realism_scorer, close_realism_sources = self._precursor_realism_scorer()
        condition_recommender = None
        condition_setup_warning = None
        if request.use_condition_availability:
            try:
                condition_recommender = self._get_recommender(
                    library_mode=request.library_mode,
                    use_rxnmapper=False,
                    include_review=False,
                )
            except FileNotFoundError:
                condition_setup_warning = "CONDITION_INDEX_UNAVAILABLE"

        def condition_evidence(reaction_smiles: str):
            if condition_recommender is None:
                raise RuntimeError("condition recommender is unavailable")
            return recommend_retrosynthesis_conditions(
                reaction_smiles,
                condition_recommender,
                condition_top_k=3,
            )

        try:
            with stock_context as stock_index:
                result = plan_multistep_routes(
                    request.target_smiles.strip(),
                    library,
                    stock_index,
                    max_depth=request.max_depth,
                    molecular_weight_threshold=(request.molecular_weight_threshold),
                    top_k_routes=request.top_k_routes,
                    per_step_top_k=5,
                    beam_width=max(12, request.top_k_routes * 3),
                    max_expansions=max(4, request.top_k_routes),
                    max_templates_to_apply=WEB_MULTISTEP_TEMPLATE_BUDGET,
                    max_candidates_to_validate=(WEB_MULTISTEP_VALIDATION_BUDGET),
                    use_context=request.use_context,
                    include_l0=request.include_l0,
                    diversify=request.diversify,
                    precursor_realism_scorer=realism_scorer,
                    condition_evidence_evaluator=(
                        condition_evidence
                        if condition_recommender is not None
                        else None
                    ),
                )
        finally:
            close_realism_sources()
        payload = result.to_dict()
        forward_setup_warning = None
        forward_partial_failure = False
        forward_validity_counts: Dict[str, int] = {}
        if request.use_forward_validation:
            try:
                forward_library = self._get_forward_library(request.library_mode)
            except (FileNotFoundError, RuntimeError, ValueError):
                forward_library = None
                forward_setup_warning = "FORWARD_VALIDATION_UNAVAILABLE"
            if forward_library is not None:
                audit_cache: Dict[tuple[str, str, str, str], Dict[str, Any]] = {}
                forward_levels = ("L4", "L3", "L2", "L1", "RDCHIRAL")
                if request.include_l0:
                    forward_levels += ("L0",)
                for route in (*payload["routes"], *payload["partial_routes"]):
                    route_counts: Dict[str, int] = {}
                    for step in route["steps"]:
                        candidate = step["candidate"]
                        recommendations = list(
                            (step.get("condition_evidence") or {}).get(
                                "recommendations"
                            )
                            or ()
                        )
                        recipe = (
                            recommendations[0].get("resolved_recipe")
                            if recommendations
                            else None
                        )
                        recipe_key = (
                            str(recommendations[0].get("recipe_id") or recipe)
                            if recommendations
                            else ""
                        )
                        cache_key = (
                            str(candidate["precursor_smiles"]),
                            str(step["product_smiles"]),
                            str(candidate.get("operator_id") or ""),
                            recipe_key,
                        )
                        audit = audit_cache.get(cache_key)
                        if audit is None:
                            try:
                                assessment = assess_proposed_step(
                                    cache_key[0],
                                    cache_key[1],
                                    forward_library,
                                    operator_hint=cache_key[2] or None,
                                    recipe=recipe,
                                    levels=forward_levels,
                                    top_k=10,
                                    **_web_forward_audit_limits(),
                                )
                            except (RuntimeError, ValueError):
                                step["forward_assessment"] = None
                                forward_partial_failure = True
                                continue
                            audit = _compact_forward_assessment(assessment)
                            audit_cache[cache_key] = audit
                        step["forward_assessment"] = audit
                        validity = str(audit["validity"])
                        route_counts[validity] = route_counts.get(validity, 0) + 1
                        forward_validity_counts[validity] = (
                            forward_validity_counts.get(validity, 0) + 1
                        )
                    route["forward_validity_counts"] = dict(
                        sorted(route_counts.items())
                    )
            else:
                for route in (*payload["routes"], *payload["partial_routes"]):
                    for step in route["steps"]:
                        step["forward_assessment"] = None
        if condition_recommender is not None:
            reference_catalog = self._get_reference_catalog(
                condition_recommender.source_path
            )
            experimental_catalog = self._get_experimental_detail_catalog(
                condition_recommender.source_path
            )
            for route in (*payload["routes"], *payload["partial_routes"]):
                for step in route["steps"]:
                    evidence = step.get("condition_evidence")
                    if not evidence:
                        continue
                    recommendation_payload = {
                        "recommendations": list(evidence.get("recommendations") or ())
                    }
                    attach_recommendation_references(
                        recommendation_payload,
                        reference_catalog,
                    )
                    attach_recommendation_experimental_details(
                        recommendation_payload,
                        experimental_catalog,
                    )
                    attach_condition_precedents(
                        recommendation_payload,
                        reference_catalog,
                        experimental_catalog,
                    )
                    evidence["recommendations"] = recommendation_payload[
                        "recommendations"
                    ]
        elapsed_seconds = round(time.perf_counter() - started_at, 3)
        payload.update(
            {
                "library_mode": request.library_mode,
                "valid": bool(result.routes),
                "error": (None if result.routes else "NO_MULTISTEP_ROUTES"),
                "route_count": len(result.routes),
                "partial_route_count": len(result.partial_routes),
                "library_operator_count": len(library.operators),
                "library_template_count": len(library.templates),
                "search_elapsed_seconds": elapsed_seconds,
                "precursor_realism_requested": request.use_precursor_realism,
                "condition_availability_requested": (
                    request.use_condition_availability
                ),
                "forward_validation_requested": request.use_forward_validation,
                "forward_validity_counts": dict(
                    sorted(forward_validity_counts.items())
                ),
                "strategic_complexity_definition_id": (
                    STRATEGIC_COMPLEXITY_DEFINITION_ID
                ),
                "precursor_realism_sources": {
                    "buyable": bool(
                        self._prefer_stock_portfolio
                        and self.stock_portfolio_path.is_file()
                    ),
                    "compound_registry": True,
                    "literature": self.literature_index_path.is_file(),
                },
                "terminal_stock_source": {
                    "type": stock_type,
                    "name": stock_path.name,
                },
                "search_budget": {
                    "per_step_top_k": 5,
                    "beam_width": max(12, request.top_k_routes * 3),
                    "max_expansions": max(4, request.top_k_routes),
                    "max_templates_to_apply": WEB_MULTISTEP_TEMPLATE_BUDGET,
                    "max_candidates_to_validate": (WEB_MULTISTEP_VALIDATION_BUDGET),
                },
            }
        )
        if condition_setup_warning is not None:
            payload["warnings"].append(condition_setup_warning)
        if forward_setup_warning is not None:
            payload["warnings"].append(forward_setup_warning)
        if forward_partial_failure:
            payload["warnings"].append("FORWARD_VALIDATION_PARTIALLY_UNAVAILABLE")
        return payload

    def coupled_strategy_retrosynthesize(
        self,
        request: CoupledStrategyRetrosynthesisRequest,
    ) -> Dict[str, Any]:
        """Search reusable v1 two-step operator pairs for one target."""

        library = self._get_coupled_strategy_library()
        panel = self._get_composite_strategy_catalog()
        started_at = time.perf_counter()
        result = search_composite_actions(
            request.target_smiles.strip(),
            library,
            panel.strategies,
            top_k=request.top_k,
            max_templates_to_apply=(WEB_COUPLED_STRATEGY_TEMPLATE_BUDGET),
            max_candidates_to_validate=(WEB_COUPLED_STRATEGY_VALIDATION_BUDGET),
            include_l0=request.include_l0,
            use_context=request.use_context,
            include_one_step_fallbacks=(request.include_one_step_fallbacks),
        )
        payload = result.to_dict()
        payload.update(
            {
                "experimental": True,
                "catalog_id": panel.catalog_id,
                "strategy_catalog_size": len(panel.strategies),
                "library_operator_count": len(library.operators),
                "library_template_count": len(library.templates),
                "library_name": self.coupled_strategy_library_path.name,
                "search_elapsed_seconds": round(
                    time.perf_counter() - started_at,
                    3,
                ),
                "search_budget": {
                    "top_k": request.top_k,
                    "max_templates_to_apply": (WEB_COUPLED_STRATEGY_TEMPLATE_BUDGET),
                    "max_candidates_to_validate": (
                        WEB_COUPLED_STRATEGY_VALIDATION_BUDGET
                    ),
                },
            }
        )
        return payload

    def render_reaction(
        self,
        reaction_smiles: str,
        *,
        width: int,
        height: int,
    ) -> bytes:
        """Render trusted RDKit SVG without making it chemistry evidence."""

        return render_reaction_image_bytes(
            reaction_smiles.strip(),
            size=(width, height),
            image_format="svg",
            render_preset="web_consistent",
        )

    def render_molecule(
        self,
        molecule_smiles: str,
        *,
        width: int,
        height: int,
    ) -> bytes:
        """Render a molecule with the same web drawing preset."""

        return render_molecule_image_bytes(
            molecule_smiles.strip(),
            size=(width, height),
            image_format="svg",
            render_preset="web_consistent",
            expand_canvas=True,
        )


def error_payload(exc: Exception) -> Dict[str, str]:
    """Return a stable error shape while retaining deterministic error codes."""

    message = str(exc).strip() or type(exc).__name__
    code = (
        message
        if message.isupper() and " " not in message
        else type(exc).__name__.upper()
    )
    return {"code": code, "message": message}


__all__ = [
    "DEFAULT_INDEX_PATH",
    "DEFAULT_STOCK_PORTFOLIO",
    "LocalRecommendationRuntime",
    "WebRuntime",
    "error_payload",
]
