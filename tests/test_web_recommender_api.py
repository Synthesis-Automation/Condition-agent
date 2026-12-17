"""Contract tests for the local web application boundary."""

from __future__ import annotations

import gzip
import csv
import json
from pathlib import Path
from types import SimpleNamespace
from typing import Any, Dict

from fastapi.testclient import TestClient
from cas_tools import (
    StockSourceDefinition,
    build_canonical_molecule_index,
    build_stock_portfolio,
)

from app.web_api.main import create_app
from app.web_api.contracts import (
    ExactExperimentsRequest,
    ForwardSynthesisRequest,
    MultistepRetrosynthesisRequest,
    RecommendationRequest,
    RetrosynthesisConditionsRequest,
    RetrosynthesisRequest,
)
import app.web_api.runtime as runtime_module
from app.web_api.runtime import LocalRecommendationRuntime


def test_condition_search_and_route_step_use_same_exact_experiments_without_ranker(tmp_path):
    from condition_recommender.experiment_catalog import build_experiment_catalog
    from condition_recommender.generic_indexing import build_generic_index_from_rows
    from condition_recommender.sqlite_indexing import save_sqlite_generic_index

    inputs = Path(__file__).resolve().parents[1] / "examples/common/liu_thioether_controls.jsonl"
    query = json.loads(inputs.read_text(encoding="utf8").splitlines()[0])["reaction"]["reaction_smiles"]
    indexes = tmp_path / "indexes"
    indexes.mkdir()
    condition_index = indexes / "generic_index.sqlite"
    save_sqlite_generic_index(build_generic_index_from_rows(()), condition_index)
    catalog = indexes / "catalogs.sqlite"
    build_experiment_catalog(inputs, catalog)
    manifest = {
        "schema_version": "processed_reaction_release.v1", "release_id": "test", "build_complete": True,
        "artifacts": {key: {"relative_path": f"indexes/{path.name}", "size_bytes": path.stat().st_size}
                      for key, path in (("evidence_catalog", catalog), ("condition_index", condition_index))},
    }
    (tmp_path / "manifest.json").write_text(json.dumps(manifest))
    runtime = LocalRecommendationRuntime(index_path=condition_index, weak_label_records_path=tmp_path / "missing.csv")
    web = TestClient(create_app(runtime=runtime, recommendation_only=True))
    request = {"reaction_smiles": query}
    initial = web.post("/api/v1/conditions/recommend", json=request).json()["data"]
    step = web.post("/api/v1/steps/exact-experiments", json=request).json()["data"]
    assert not initial["recommendations"]
    assert step == initial["exact_experiments"]
    assert step["status"] == "found" and step["lookup_complete"] and step["release_id"] == "test"
    assert len(step["records"]) == 6
    assert {record["yield_pct"] for record in step["records"]} >= {None, 0, 97}
    assert not runtime._recommenders
    partial = web.post("/api/v1/steps/exact-experiments", json={**request, "limit": 1}).json()["data"]
    assert len(partial["records"]) == 1 and partial["truncated"] and not partial["lookup_complete"]
    wrong = web.post("/api/v1/steps/exact-experiments", json={
        "reaction_smiles": "CO>>" + query.split(">>")[1],
    }).json()["data"]
    assert wrong["status"] == "not_found" and wrong["lookup_complete"]
    compact = web.post("/api/v1/steps/exact-experiments", json={**request, "library_mode": "compact"}).json()["data"]
    assert compact["status"] == "unavailable" and not compact["lookup_complete"]

    # A custom index next to a released one must not silently borrow its observations.
    custom = LocalRecommendationRuntime(index_path=indexes / "other.sqlite")
    assert custom.exact_experiments(ExactExperimentsRequest(**request))["status"] == "unavailable"
    manifest["coverage"] = {"evidence_catalog": {"catalog_id": "different-catalog"}}
    (tmp_path / "manifest.json").write_text(json.dumps(manifest))
    stale = LocalRecommendationRuntime(index_path=condition_index)
    assert stale.exact_experiments(ExactExperimentsRequest(**request))["status"] == "unavailable"


def test_exact_lookup_uses_only_concrete_confirmed_completion(tmp_path, monkeypatch):
    from condition_recommender import propose_reaction_completion
    from condition_recommender import reported_experiments

    query = ("C=Cn1cc[n+](Cc2c(F)c(F)c(F)c(F)c2F)c1.[Br-]>>"
             "C=Cn1cc[n+](Cc2c(F)c(F)c(N=[N+]=[N-])c(F)c2F)c1.[Br-]")
    runtime = LocalRecommendationRuntime(library_root=tmp_path)
    calls = []

    def record_query(reaction, catalog, **kwargs):
        calls.append(reaction)
        return reported_experiments.ReportedExperimentLookup.unavailable()

    monkeypatch.setattr(reported_experiments, "lookup_reported_experiments", record_query)
    requirement, = propose_reaction_completion(query).requirements
    choices = {"reaction_smiles": query, "completion_choices": [
        {"requirement_id": requirement.requirement_id, "custom_identifier": "26628-22-8"},
    ]}
    web = TestClient(create_app(runtime=runtime, frontend_dist="missing"))
    response = web.post("/api/v1/steps/exact-experiments", json=choices)
    assert response.status_code == 200
    assert calls == [response.json()["data"]["query_reaction_smiles"]]
    assert "[Na+]" in calls[0] and calls[0] != query
    choices["completion_choices"][0]["custom_identifier"] = "unknown source"
    unresolved = web.post("/api/v1/steps/exact-experiments", json=choices).json()["data"]
    assert unresolved["scope"] == "completion_without_structure" and unresolved["query_reaction_smiles"] is None
    assert len(calls) == 1


def _grouped_search_result(candidate):
    return SimpleNamespace(
        strategies=(SimpleNamespace(realizations=(candidate,)),),
        to_dict=lambda: {
            "strategy_count": 1,
            "returned_realization_count": 1,
            "strategies": [{
                "strategy_id": "STRAT1:test",
                "representative": candidate.to_dict(),
                "alternate_realizations": [],
            }],
            "search_diagnostics": {"budget_limited": False, "strategy_target_met": True},
        },
    )


class FakeRuntime:
    def capabilities(self) -> Dict[str, Any]:
        return {
            "index_available": True,
            "rxnmapper_available": False,
            "featurization": True,
            "local_only": True,
        }

    def ranking_profiles(self) -> tuple[Dict[str, Any], ...]:
        return (
            {
                "profile_id": "default",
                "label": "Balanced",
                "description": "Balanced evidence",
                "weights": {"similarity": 1.0},
            },
        )

    def forward_condition_profiles(self) -> Dict[str, Any]:
        return {
            "definition_id": "forward_condition_profiles.v1",
            "schema_version": "1.0",
            "strategies": [{"id": "unspecified", "label": "Not specified"}],
            "redox_modes": [{"id": "neutral", "label": "Redox-neutral"}],
            "media": [{"id": "neutral", "label": "Neutral"}],
            "catalyst_families": [
                {"id": "unspecified", "label": "Metal not specified"}
            ],
        }

    def prepare_reaction(self, reaction_smiles: str) -> Dict[str, Any]:
        if reaction_smiles == "invalid":
            raise ValueError("INVALID_REACTION")
        return {
            "valid": True,
            "input_reaction_smiles": reaction_smiles,
            "completion_proposal": {
                "status": "not_required",
                "requirements": [],
            },
            "warnings": [],
        }

    def recommend(self, request: Any) -> Dict[str, Any]:
        return {
            "query_reaction_smiles": request.reaction_smiles,
            "recommendation_mode": request.recommendation_mode,
            "library_mode": request.library_mode,
            "search_scope": request.search_scope,
            "valid": True,
            "recommendations": [
                {
                    "rank": 1,
                    "recipe_id": "recipe:1",
                    "score": 0.9,
                    "synthesis_protocol": {
                        "protocol_id": "CP1:test",
                        "materials": [
                            {
                                "category": "condition",
                                "canonical_name": "Potassium carbonate",
                                "cas": "584-08-7",
                            }
                        ],
                        "execution_readiness": "review_required",
                    },
                }
            ],
            "schema_version": "test",
        }

    def analyze_features(self, request: Any) -> Dict[str, Any]:
        input_kind = "reaction" if ">" in request.input_smiles else "molecule"
        return {
            "input_kind": input_kind,
            "input_smiles": request.input_smiles,
            "valid": True,
            "overview": {"atom_count": 6},
            "motifs": [],
            "reactive_sites": [],
            "reaction_core": None,
            "partners": [],
            "mapping": None,
            "core_graphic_svg": None,
            "core_projection": None,
            "warnings": [],
            "error": None,
            "analysis": {"schema_version": "test"},
        }

    def retrosynthesize(self, request: Any) -> Dict[str, Any]:
        return {
            "target_smiles": request.target_smiles,
            "library_mode": request.library_mode,
            "valid": True,
            "error": None,
            "schema_version": "2.0",
            "precursor_realism_enabled": request.use_precursor_realism,
            "forward_validation_enabled": request.use_forward_validation,
            "forward_validity_counts": {},
            "strategy_count": 1,
            "library_operator_count": 12,
            "library_template_count": 34,
            "warnings": [],
            "strategies": [
                {"strategy_id": "STRAT1:test", "alternate_realizations": [], "representative": {
                    "rank": 1,
                    "precursor_smiles": "CCBr.N",
                    "proposed_reaction_smiles": "CCBr.N>>CCN",
                    "score": 0.91,
                    "abstraction_level": "L2",
                    "forward_validation_status": "verified_signature",
                    "forward_assessment": None,
                }}
            ],
        }

    def forward_synthesize(self, request: Any) -> Dict[str, Any]:
        assessment = None
        mode = "blind_prediction"
        if request.intended_product:
            mode = "step_assessment"
            assessment = {
                "starting_materials": request.starting_materials,
                "intended_product": request.intended_product,
                "intended_match": "exact",
                "targeted_replay_status": "structurally_reproduced",
                "intended_product_rank": 1,
                "best_competitor_product": "CCO",
                "score_margin": 0.2,
                "disposition": "clear",
                "operator_hint": request.operator_hint,
                "warnings": [],
                "schema_version": "1.0",
            }
        return {
            "analysis_mode": mode,
            "library_mode": request.library_mode,
            "valid": True,
            "schema_version": "1.0",
            "forward_library_operator_count": 12,
            "prediction": {
                "query_starting_materials": request.starting_materials,
                "valid": True,
                "status": "predicted",
                "candidates": [{"rank": 1, "product_smiles": "CCN"}],
                "competition_groups": [],
                "diagnostics": {"valid_pathway_count": 2},
                "warnings": [],
            },
            "assessment": assessment,
        }

    def retrosynthesis_conditions(self, request: Any) -> Dict[str, Any]:
        return {
            "status": "recommended_direct",
            "query_reaction_smiles": request.reaction_smiles,
            "recommender_valid": True,
            "recommendation_mode": "verified_signature",
            "retrieval_level": "L2",
            "uses_type_agnostic_fallback": False,
            "candidate_count": 1,
            "independent_candidate_count": 1,
            "compatible_candidate_count": 1,
            "independent_compatible_candidate_count": 1,
            "excluded_candidate_count": 0,
            "best_recipe_score": 0.9,
            "best_recipe_compatibility_score": 1.0,
            "best_recipe_reference_support": 1,
            "recommendations": [],
            "warnings": [],
            "error": None,
        }

    def multistep_retrosynthesize(self, request: Any) -> Dict[str, Any]:
        return {
            "target_smiles": request.target_smiles,
            "library_mode": request.library_mode,
            "valid": True,
            "error": None,
            "schema_version": "1.0",
            "max_depth": request.max_depth,
            "molecular_weight_threshold": (request.molecular_weight_threshold),
            "forward_validation_requested": request.use_forward_validation,
            "forward_validity_counts": {},
            "route_count": 1,
            "partial_route_count": 0,
            "routes": [
                {
                    "route_id": "ROUTE1:test",
                    "solved": True,
                    "route_cost": 1.2,
                    "reaction_count": 1,
                    "maximum_depth": 1,
                    "steps": [],
                    "leaves": [],
                    "warnings": [],
                }
            ],
            "partial_routes": [],
            "diagnostics": {"expanded_states": 1},
            "warnings": [],
        }

    def coupled_strategy_retrosynthesize(self, request: Any) -> Dict[str, Any]:
        return {
            "artifact_type": "v1_coupled_strategy_target_query",
            "target_smiles": request.target_smiles,
            "valid": True,
            "error": None,
            "experimental": True,
            "catalog_id": "COMPOSITECATALOG1:test",
            "strategy_catalog_size": 1,
            "library_operator_count": 2,
            "library_template_count": 2,
            "library_name": "operator_library_v3.json.gz",
            "search_elapsed_seconds": 0.1,
            "actions": [],
            "one_step_fallbacks": [],
            "diagnostics": {
                "strategy_count": 1,
                "capable_strategy_count": 1,
                "capability_gap_count": 0,
                "second_step_validation_attempt_count": 1,
                "first_step_validation_attempt_count": 1,
                "fallback_validation_attempt_count": 1,
                "generated_action_count": 1,
                "returned_action_count": 1,
                "returned_fallback_count": 1,
            },
            "warnings": ["EXPERIMENTAL_PROMOTED_V1_OPERATOR_PAIRS"],
            "schema_version": "1.0",
            "algorithm_version": "test",
            "request_options": {
                "top_k": request.top_k,
                "include_l0": request.include_l0,
                "use_context": request.use_context,
                "include_one_step_fallbacks": (request.include_one_step_fallbacks),
            },
        }

    def render_reaction(
        self, reaction_smiles: str, *, width: int, height: int
    ) -> bytes:
        assert reaction_smiles
        assert width == 760
        assert height == 220
        return b"<svg xmlns='http://www.w3.org/2000/svg'></svg>"

    def render_molecule(
        self, molecule_smiles: str, *, width: int, height: int
    ) -> bytes:
        assert molecule_smiles
        assert width == 760
        assert height == 220
        return b"<svg xmlns='http://www.w3.org/2000/svg'></svg>"


def client() -> TestClient:
    return TestClient(create_app(runtime=FakeRuntime(), frontend_dist="missing", recommendation_only=False))


def test_condition_search_scope_is_validated_and_forwarded() -> None:
    api = client()
    for scope in ("same_handle", "automatic", "broad"):
        response = api.post("/api/v1/recommendations", json={
            "reaction_smiles": "Ic1ccccc1.CN>>CNc1ccccc1", "search_scope": scope,
        })
        assert response.status_code == 200
        assert response.json()["data"]["search_scope"] == scope
    assert api.post("/api/v1/recommendations", json={
        "reaction_smiles": "C.N>>CN", "search_scope": "ignore_chemistry",
    }).status_code == 422


def test_local_runtime_reports_isolated_full_and_compact_indexes(tmp_path) -> None:
    for mode in ("full", "compact"):
        mode_dir = tmp_path / mode
        mode_dir.mkdir()
        (mode_dir / "generic_index.sqlite").touch()

    capabilities = LocalRecommendationRuntime(library_root=tmp_path).capabilities()

    assert capabilities["default_library_mode"] == "full"
    assert capabilities["library_modes"]["full"]["index_available"] is True
    assert capabilities["library_modes"]["compact"]["index_available"] is True


def test_local_runtime_reports_custom_index_size(tmp_path) -> None:
    from condition_recommender.generic_indexing import build_generic_index_from_rows
    from condition_recommender.sqlite_indexing import save_sqlite_generic_index

    index_path = tmp_path / "sample.sqlite"
    save_sqlite_generic_index(build_generic_index_from_rows(()), index_path)
    entry = LocalRecommendationRuntime(index_path=index_path).capabilities()[
        "library_modes"
    ]["full"]
    assert entry["label"] == "Custom index"
    assert entry["custom_index"] is True
    assert entry["row_count"] == 0
    assert entry["index_id"].startswith("GRIS1:")
    assert str(tmp_path) not in str(entry)


def test_local_runtime_reports_weak_label_dataset_availability(tmp_path) -> None:
    records = tmp_path / "weak_labels.csv"
    records.touch()
    (tmp_path / "weak_labels.condition_recipes.jsonl.gz").touch()

    capabilities = LocalRecommendationRuntime(
        weak_label_records_path=records
    ).capabilities()

    assert capabilities["weak_label_recommendation"] is True
    assert capabilities["weak_label_dataset_name"] == "weak_labels.csv"


def test_local_runtime_routes_weak_label_screening_without_generic_index(
    tmp_path,
    monkeypatch,
) -> None:
    calls = {}

    def fake_recommend(reaction_smiles, **options):
        calls.update({"reaction_smiles": reaction_smiles, **options})
        return SimpleNamespace(
            to_dict=lambda: {
                "query_reaction_smiles": reaction_smiles,
                "valid": True,
                "recommendation_mode": "weak_label_screening",
                "recommendations": [],
            }
        )

    monkeypatch.setattr(
        runtime_module,
        "recommend_weak_label_conditions",
        fake_recommend,
    )
    records = tmp_path / "weak_labels.csv"
    runtime = LocalRecommendationRuntime(weak_label_records_path=records)

    result = runtime.recommend(
        RecommendationRequest(
            reaction_smiles="Brc1ccccc1.CN>>CNc1ccccc1",
            recommendation_mode="weak_label_screening",
            top_k=12,
        )
    )

    assert result["recommendation_mode"] == "weak_label_screening"
    assert calls == {
        "reaction_smiles": "Brc1ccccc1.CN>>CNc1ccccc1",
        "records_path": records,
        "top_k": 12,
        "mode": "screening",
    }


def test_local_runtime_reports_retrosynthesis_library_modes(tmp_path) -> None:
    compact = tmp_path / "compact"
    compact.mkdir()
    (compact / "operator_library_v3.json.gz").touch()

    capabilities = LocalRecommendationRuntime(
        retrosynthesis_library_root=tmp_path
    ).capabilities()

    assert capabilities["retrosynthesis"] is True
    assert capabilities["default_retrosynthesis_library_mode"] == "compact"
    assert (
        capabilities["retrosynthesis_library_modes"]["compact"]["library_available"]
        is True
    )
    assert (
        capabilities["retrosynthesis_library_modes"]["full"]["library_available"]
        is False
    )
    assert capabilities["forward_synthesis"] is True
    assert capabilities["forward_library_modes"]["compact"]["library_available"] is True
    assert capabilities["forward_library_modes"]["compact"]["prepared"] is False


def test_local_runtime_forward_synthesis_forwards_audit_options(
    monkeypatch, tmp_path
) -> None:
    library = SimpleNamespace(operators=("operator",))
    runtime = LocalRecommendationRuntime(retrosynthesis_library_root=tmp_path)
    monkeypatch.setattr(runtime, "_get_forward_library", lambda mode: library)
    captured = {}

    def fake_assessment(starting_materials, intended_product, selected, **options):
        captured.update(
            {
                "starting_materials": starting_materials,
                "intended_product": intended_product,
                "library": selected,
                **options,
            }
        )
        return SimpleNamespace(
            schema_version="1.0",
            to_dict=lambda: {
                "starting_materials": starting_materials,
                "intended_product": intended_product,
                "disposition": "competitive",
                "blind_prediction": {
                    "valid": True,
                    "candidates": [{"product_smiles": intended_product}],
                },
            },
        )

    monkeypatch.setattr(runtime_module, "assess_proposed_step", fake_assessment)
    payload = runtime.forward_synthesize(
        ForwardSynthesisRequest(
            starting_materials=" CCBr.N ",
            intended_product=" CCN ",
            operator_hint=" OP1:test ",
            recipe={"temperature_c": 80},
            condition_profile={
                "strategy": "transition_metal_catalysis",
                "catalyst_family": "palladium",
            },
            library_mode="compact",
            include_l0=False,
            top_k=7,
        )
    )

    assert captured["starting_materials"] == "CCBr.N"
    assert captured["intended_product"] == "CCN"
    assert captured["library"] is library
    assert captured["operator_hint"] == "OP1:test"
    assert captured["recipe"] == {"temperature_c": 80}
    assert captured["include_self_reactions"] is True
    assert captured["condition_profile"]["strategy"] == ("transition_metal_catalysis")
    assert captured["condition_profile"]["catalyst_family"] == "palladium"
    assert "L0" not in captured["levels"]
    assert captured["top_k"] == 7
    assert payload["analysis_mode"] == "step_assessment"
    assert payload["assessment"]["disposition"] == "competitive"
    assert "blind_prediction" not in payload["assessment"]
    assert payload["prediction"]["valid"] is True


def test_local_runtime_reports_multistep_index_availability(tmp_path) -> None:
    compact = tmp_path / "operators" / "compact"
    compact.mkdir(parents=True)
    (compact / "operator_library_v3.json.gz").touch()
    literature_index = tmp_path / "literature.sqlite"
    literature_index.touch()

    capabilities = LocalRecommendationRuntime(
        retrosynthesis_library_root=tmp_path / "operators",
        literature_index_path=literature_index,
    ).capabilities()

    assert capabilities["multistep_retrosynthesis"] is True
    assert capabilities["literature_molecule_index_available"] is True
    assert capabilities["literature_molecule_index_name"] == "literature.sqlite"


def test_local_multistep_retrosynthesis_audits_each_route_step_forward(
    monkeypatch, tmp_path
) -> None:
    literature_index = tmp_path / "literature.sqlite"
    literature_index.touch()
    retrosynthesis_library = SimpleNamespace(
        operators=(object(),),
        templates=(object(),),
    )
    forward_library = SimpleNamespace(operators=(object(),))
    runtime = LocalRecommendationRuntime(
        retrosynthesis_library_root=tmp_path,
        literature_index_path=literature_index,
    )
    monkeypatch.setattr(
        runtime,
        "_get_retrosynthesis_library",
        lambda mode: retrosynthesis_library,
    )
    monkeypatch.setattr(runtime, "_get_forward_library", lambda mode: forward_library)

    class FakeMoleculeIndex:
        def __init__(self, path) -> None:
            self.path = path

        def __enter__(self):
            return self

        def __exit__(self, exc_type, exc, traceback) -> None:
            return None

    result = SimpleNamespace(
        routes=("route",),
        partial_routes=(),
        to_dict=lambda: {
            "target_smiles": "CCN",
            "routes": [
                {
                    "route_id": "route:1",
                    "steps": [
                        {
                            "step_id": "step:1",
                            "product_smiles": "CCN",
                            "candidate": {
                                "precursor_smiles": "CCBr.N",
                                "operator_id": "OP1:test",
                            },
                            "condition_evidence": {
                                "recommendations": [
                                    {"resolved_recipe": {"temperature_c": 80.0}}
                                ]
                            },
                        }
                    ],
                    "warnings": [],
                }
            ],
            "partial_routes": [],
            "warnings": [],
        },
    )
    monkeypatch.setattr(runtime_module, "CanonicalMoleculeIndex", FakeMoleculeIndex)
    monkeypatch.setattr(
        runtime_module,
        "plan_multistep_routes",
        lambda *args, **kwargs: result,
    )
    captured_assessment_options = {}

    def fake_assessment(*args, **kwargs):
        captured_assessment_options.update(kwargs)
        return SimpleNamespace(
            validity="structurally_supported",
            to_dict=lambda: {
                "starting_materials": "CCBr.N",
                "intended_product": "CCN",
                "intended_match": "exact",
                "targeted_replay_status": "structurally_reproduced",
                "intended_product_rank": 1,
                "best_competitor_product": None,
                "score_margin": None,
                "disposition": "clear",
                "validity": "structurally_supported",
                "checks": [],
                "operator_hint": "OP1:test",
                "advisory_only": True,
                "warnings": [],
                "schema_version": "1.3",
                "blind_prediction": {
                    "valid": True,
                    "status": "predicted",
                    "conditions_supplied": True,
                    "condition_profile_supplied": False,
                    "candidates": [{"rank": 1, "product_smiles": "CCN", "score": 0.9}],
                    "diagnostics": {"valid_pathway_count": 2},
                    "warnings": [],
                },
            },
        )

    monkeypatch.setattr(runtime_module, "assess_proposed_step", fake_assessment)

    payload = runtime.multistep_retrosynthesize(
        MultistepRetrosynthesisRequest(
            target_smiles="CCN",
            library_mode="compact",
            max_depth=2,
            use_condition_availability=False,
        )
    )

    route = payload["routes"][0]
    assert route["steps"][0]["forward_assessment"]["validity"] == (
        "structurally_supported"
    )
    assert route["forward_validity_counts"] == {"structurally_supported": 1}
    assert payload["forward_validity_counts"] == {"structurally_supported": 1}
    assert captured_assessment_options["recipe"] == {"temperature_c": 80.0}


def test_local_runtime_prefers_explicit_supplier_stock_portfolio(tmp_path) -> None:
    compact = tmp_path / "operators" / "compact"
    compact.mkdir(parents=True)
    (compact / "operator_library_v3.json.gz").touch()
    stock_portfolio = tmp_path / "stock.sqlite"
    stock_portfolio.touch()

    capabilities = LocalRecommendationRuntime(
        retrosynthesis_library_root=tmp_path / "operators",
        literature_index_path=tmp_path / "missing-literature.sqlite",
        stock_portfolio_path=stock_portfolio,
    ).capabilities()

    assert capabilities["multistep_retrosynthesis"] is True
    assert capabilities["stock_portfolio_available"] is True
    assert capabilities["stock_portfolio_name"] == "stock.sqlite"


def test_runtime_precursor_realism_combines_three_exact_evidence_sources(
    monkeypatch, tmp_path
) -> None:
    stock_source = tmp_path / "stock.smi"
    stock_source.write_text("CCO\tstock-1\n", encoding="utf-8")
    stock_path = tmp_path / "stock.sqlite"
    build_stock_portfolio(
        (
            StockSourceDefinition(
                path=str(stock_source),
                supplier="Test supplier",
                collection="In stock",
                snapshot_date="2026-08-12",
                availability_status="in_stock",
                evidence_level="supplier_in_stock",
                terminal_eligible=True,
                source_url="https://example.test/source",
                terms_url="https://example.test/terms",
            ),
        ),
        stock_path,
    )
    literature_csv = tmp_path / "literature.csv"
    with literature_csv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=("compound_smiles",))
        writer.writeheader()
        writer.writerows(({"compound_smiles": "CO"}, {"compound_smiles": "CCBr"}))
    literature_path = tmp_path / "literature.sqlite"
    build_canonical_molecule_index(literature_csv, literature_path)
    runtime = LocalRecommendationRuntime(
        library_root=tmp_path,
        retrosynthesis_library_root=tmp_path,
        stock_portfolio_path=stock_path,
        literature_index_path=literature_path,
    )
    monkeypatch.setattr(
        runtime,
        "_registered_compound_identities",
        lambda: (frozenset(("CCO", "CCBr")), frozenset()),
    )

    scorer, close = runtime._precursor_realism_scorer()
    try:
        assessments = scorer("CCO.CO.CCBr.CCN")
    finally:
        close()

    by_smiles = {item.canonical_smiles: item for item in assessments}
    assert by_smiles["CCO"].evidence_tier == "buyable_corroborated"
    assert by_smiles["CO"].evidence_tier == "literature_only"
    assert by_smiles["CCBr"].evidence_tier == "registry_literature"
    assert by_smiles["CCN"].evidence_tier == "unsupported"


def test_runtime_registry_matches_equivalent_salt_by_full_inchi_key(
    tmp_path,
) -> None:
    runtime = LocalRecommendationRuntime(
        library_root=tmp_path,
        retrosynthesis_library_root=tmp_path,
        stock_portfolio_path=tmp_path / "missing-stock.sqlite",
        literature_index_path=tmp_path / "missing-literature.sqlite",
    )

    scorer, close = runtime._precursor_realism_scorer()
    try:
        assessment = scorer("[F][Ag]")[0]
    finally:
        close()

    assert assessment.canonical_smiles == "[F][Ag]"
    assert assessment.inchi_key == "REYHXKZHIMGNSE-UHFFFAOYSA-M"
    assert assessment.evidence.in_compound_registry is True
    assert assessment.evidence_tier == "registry_only"
    assert assessment.score == 0.501244


def test_local_runtime_runs_multistep_planner_with_web_limits(
    monkeypatch,
    tmp_path,
) -> None:
    literature_index = tmp_path / "literature.sqlite"
    literature_index.touch()
    library = SimpleNamespace(operators=("operator",), templates=("template",))
    runtime = LocalRecommendationRuntime(
        literature_index_path=literature_index,
    )
    monkeypatch.setattr(
        runtime,
        "_get_retrosynthesis_library",
        lambda mode: library,
    )

    captured = {}

    def fake_plan(target_smiles, selected_library, stock_index, **options):
        captured.update(
            {
                "target_smiles": target_smiles,
                "library": selected_library,
                "stock_index": stock_index,
                "stock_check": stock_index.check(target_smiles),
                **options,
            }
        )
        return SimpleNamespace(
            routes=("route",),
            partial_routes=(),
            to_dict=lambda: {
                "target_smiles": target_smiles,
                "routes": [],
                "partial_routes": [],
                "diagnostics": {},
                "warnings": [],
            },
        )

    monkeypatch.setattr(runtime_module, "plan_multistep_routes", fake_plan)

    payload = runtime.multistep_retrosynthesize(
        MultistepRetrosynthesisRequest(
            target_smiles=" Cc1ccccc1 ",
            library_mode="compact",
            top_k_routes=3,
            max_depth=2,
            molecular_weight_threshold=140.0,
            allow_supplier_purchase=True,
            include_l0=False,
            use_context=True,
            diversify=False,
        )
    )

    assert captured["stock_check"].sources[2].index_name == literature_index.name
    assert captured["stock_check"].sources[2].status == "error"
    assert captured["allow_supplier_purchase"] is True
    assert captured["target_smiles"] == "Cc1ccccc1"
    assert captured["library"] is library
    assert captured["max_depth"] == 2
    assert captured["molecular_weight_threshold"] == 140.0
    assert captured["top_k_routes"] == 3
    assert captured["per_step_top_k"] == 5
    assert captured["beam_width"] == 12
    assert captured["max_expansions"] == 4
    assert captured["max_templates_to_apply"] == 40
    assert captured["max_candidates_to_validate"] == 10
    assert captured["include_l0"] is False
    assert captured["diversify"] is False
    assert captured["precursor_realism_scorer"] is None
    assert captured["condition_evidence_evaluator"] is None
    assert payload["valid"] is True
    assert payload["route_count"] == 1


def test_local_runtime_loads_paired_catalogs_from_string_index_path(
    tmp_path,
) -> None:
    index_path = tmp_path / "generic_index.sqlite"
    index_path.touch()
    reference = {"reference_id": "REF1:paper", "raw_reference": "Example"}
    detail = {
        "observation_id": "observation:1",
        "reaction_id": "reaction:1",
        "procedure_text": "Stir for 1 h.",
    }
    with gzip.open(
        tmp_path / "reference_catalog.jsonl.gz", "wt", encoding="utf-8"
    ) as handle:
        handle.write(json.dumps(reference) + "\n")
    with gzip.open(
        tmp_path / "experimental_detail_catalog.jsonl.gz",
        "wt",
        encoding="utf-8",
    ) as handle:
        handle.write(json.dumps(detail) + "\n")

    runtime = LocalRecommendationRuntime(index_path=index_path)

    assert runtime._get_reference_catalog(str(index_path)) == {"REF1:paper": reference}
    assert runtime._get_experimental_detail_catalog(str(index_path)) == {
        "observation:observation:1": detail,
        "reaction:reaction:1": detail,
    }


def test_local_retrosynthesis_returns_hits_before_condition_lookup(
    monkeypatch, tmp_path
) -> None:
    candidate = SimpleNamespace(
        target_smiles="CCN",
        template_id="template:1",
        proposed_reaction_smiles="CCBr.N>>CCN",
        to_dict=lambda: {
            "target_smiles": "CCN",
            "template_id": "template:1",
            "precursor_smiles": "CCBr.N",
            "proposed_reaction_smiles": "CCBr.N>>CCN",
            "precedent_reaction_ids": ["internal-row-id"],
            "selectivity_warnings": [
                {
                    "code": "POSSIBLE_FUNCTIONAL_GROUP_COMPETITION",
                    "message": "Review a competing endpoint.",
                    "ranking_impact": "none",
                    "competing_outcomes": [],
                }
            ],
        },
    )
    precedent = SimpleNamespace(
        reaction_id="internal-row-id",
        precursor_smiles="CCBr.N",
        product_smiles="CCN",
        reference_id="REF1:paper",
    )
    library = SimpleNamespace(
        operators=(object(),),
        templates=(
            SimpleNamespace(
                template_id="template:1",
                precedents=(precedent,),
            ),
        ),
    )
    reference = {
        "reference_id": "REF1:paper",
        "raw_reference": (
            "Example synthesis | A. Chemist | Journal of Examples (2025), 1, 1"
        ),
    }
    runtime = LocalRecommendationRuntime(
        library_root=tmp_path,
        retrosynthesis_library_root=tmp_path / "operators",
    )
    operator_mode = tmp_path / "operators" / "compact"
    operator_mode.mkdir(parents=True)
    with gzip.open(operator_mode / "reference_catalog.jsonl.gz", "wt", encoding="utf-8") as handle:
        handle.write(json.dumps(reference) + "\n")
    monkeypatch.setattr(runtime, "_get_retrosynthesis_library", lambda mode: library)
    monkeypatch.setattr(
        runtime,
        "_get_recommender",
        lambda **options: (_ for _ in ()).throw(
            AssertionError("condition lookup must not block retrosynthesis")
        ),
    )
    search_options = {}

    def fake_disconnect(*args, **kwargs):
        search_options.update(kwargs)
        return _grouped_search_result(candidate)

    monkeypatch.setattr(
        runtime_module,
        "disconnect_strategies_detailed",
        fake_disconnect,
    )

    payload = runtime.retrosynthesize(
        RetrosynthesisRequest(
            target_smiles="CCN",
            library_mode="compact",
            use_forward_validation=False,
        )
    )

    result = payload["strategies"][0]["representative"]
    assert payload["schema_version"] == "2.0"
    assert payload["precursor_realism_enabled"] is False
    assert payload["forward_validation_enabled"] is False
    assert result["forward_assessment"] is None
    assert search_options["precursor_realism_scorer"] is None
    assert search_options["max_templates_to_apply"] == 100
    assert search_options["max_candidates_to_validate"] == 30
    assert "precedent_reaction_ids" not in result
    assert result["condition_precedent_reaction_ids"] == ["internal-row-id"]
    assert result["supporting_precedents"] == [
        {
            "reaction_id": "internal-row-id",
            "reaction_smiles": "CCBr.N>>CCN",
            "reference_record": reference,
        }
    ]
    assert result["condition_evidence"]["status"] == "pending"
    assert result["condition_evidence"]["recommendations"] == []
    assert result["selectivity_warnings"][0]["ranking_impact"] == "none"


def test_local_retrosynthesis_attaches_compact_forward_validity_audit(
    monkeypatch, tmp_path
) -> None:
    candidate = SimpleNamespace(
        target_smiles="CCN",
        template_id="template:1",
        proposed_reaction_smiles="CCBr.N>>CCN",
        to_dict=lambda: {
            "target_smiles": "CCN",
            "template_id": "template:1",
            "precursor_smiles": "CCBr.N",
            "proposed_reaction_smiles": "CCBr.N>>CCN",
            "operator_id": "OP1:test",
            "precedent_reaction_ids": [],
        },
    )
    retrosynthesis_library = SimpleNamespace(
        operators=(object(),),
        templates=(SimpleNamespace(template_id="template:1", precedents=()),),
    )
    forward_library = SimpleNamespace(operators=(object(),))
    runtime = LocalRecommendationRuntime(
        library_root=tmp_path,
        retrosynthesis_library_root=tmp_path,
    )
    monkeypatch.setattr(
        runtime,
        "_get_retrosynthesis_library",
        lambda mode: retrosynthesis_library,
    )
    monkeypatch.setattr(runtime, "_get_forward_library", lambda mode: forward_library)
    monkeypatch.setattr(runtime, "_get_reference_catalog", lambda path: {})
    monkeypatch.setattr(
        runtime_module,
        "disconnect_strategies_detailed",
        lambda *args, **kwargs: _grouped_search_result(candidate),
    )
    captured = {}

    def fake_assessment(starting_materials, intended_product, selected, **options):
        captured.update(
            {
                "starting_materials": starting_materials,
                "intended_product": intended_product,
                "library": selected,
                **options,
            }
        )
        return SimpleNamespace(
            validity="structurally_supported",
            to_dict=lambda: {
                "starting_materials": starting_materials,
                "intended_product": intended_product,
                "intended_match": "exact",
                "targeted_replay_status": "structurally_reproduced",
                "intended_product_rank": 1,
                "best_competitor_product": None,
                "score_margin": None,
                "disposition": "clear",
                "validity": "structurally_supported",
                "checks": [
                    {
                        "check_id": "targeted_operator_replay",
                        "status": "pass",
                        "detail": "reproduced",
                    }
                ],
                "operator_hint": options.get("operator_hint"),
                "advisory_only": True,
                "warnings": [],
                "schema_version": "1.3",
                "blind_prediction": {
                    "valid": True,
                    "status": "predicted",
                    "candidates": [{"rank": 1, "product_smiles": "CCN", "score": 0.9}],
                    "diagnostics": {"valid_pathway_count": 2},
                    "warnings": [],
                },
            },
        )

    monkeypatch.setattr(runtime_module, "assess_proposed_step", fake_assessment)

    payload = runtime.retrosynthesize(
        RetrosynthesisRequest(target_smiles="CCN", library_mode="compact")
    )

    audit = payload["strategies"][0]["representative"]["forward_assessment"]
    assert captured["starting_materials"] == "CCBr.N"
    assert captured["intended_product"] == "CCN"
    assert captured["library"] is forward_library
    assert captured["operator_hint"] == "OP1:test"
    assert captured["max_operators_to_apply"] == 40
    assert captured["max_assignments_per_operator"] == 32
    assert captured["max_outcomes_per_operator"] == 64
    assert audit["validity"] == "structurally_supported"
    assert audit["blind_prediction_summary"]["valid_pathway_count"] == 2
    assert audit["blind_prediction_summary"]["top_products"][0]["is_intended"] is True
    assert "blind_prediction" not in audit
    assert payload["forward_validity_counts"] == {"structurally_supported": 1}


def test_local_retrosynthesis_condition_lookup_attaches_publication_records(
    monkeypatch, tmp_path
) -> None:
    recommendation = {
        "rank": 1,
        "recipe_id": "recipe:1",
        "score": 0.9,
        "resolved_recipe": {"bases": []},
        "precedent_reaction_ids": ["reaction:1"],
        "precedent_reaction_smiles": ["CCBr.N>>CCN"],
        "precedent_reaction_contexts": [
            {
                "reaction_id": "reaction:1",
                "observation_id": "observation:1",
                "reaction_smiles": "CCBr.N>>CCN",
                "reference_id": "REF1:paper",
            }
        ],
        "precedent_reference_ids": ["REF1:paper"],
    }
    evidence = SimpleNamespace(
        to_dict=lambda: {
            "status": "recommended_direct",
            "recommendations": [recommendation],
            "warnings": [],
        }
    )
    reference = {"reference_id": "REF1:paper", "raw_reference": "Example"}
    experimental = {
        "observation_id": "observation:1",
        "reaction_id": "reaction:1",
        "procedure_text": "Stir for one hour.",
    }
    recommender = SimpleNamespace(source_path=str(tmp_path / "generic_index.sqlite"))
    runtime = LocalRecommendationRuntime(library_root=tmp_path)
    monkeypatch.setattr(runtime, "_get_recommender", lambda **options: recommender)
    condition_options = {}

    def fake_condition_recommendation(*args, **kwargs):
        condition_options.update(kwargs)
        return evidence

    monkeypatch.setattr(
        runtime_module,
        "recommend_retrosynthesis_conditions",
        fake_condition_recommendation,
    )
    monkeypatch.setattr(
        runtime,
        "_get_reference_catalog",
        lambda path: {"REF1:paper": reference},
    )
    monkeypatch.setattr(
        runtime,
        "_get_experimental_detail_catalog",
        lambda path: {"reaction:reaction:1": experimental},
    )
    forward_library = SimpleNamespace(operators=(object(),))
    monkeypatch.setattr(runtime, "_get_forward_library", lambda mode: forward_library)
    captured = {}

    def fake_assessment(starting_materials, intended_product, selected, **options):
        captured.update(
            {
                "starting_materials": starting_materials,
                "intended_product": intended_product,
                "library": selected,
                **options,
            }
        )
        return SimpleNamespace(
            to_dict=lambda: {
                "starting_materials": starting_materials,
                "intended_product": intended_product,
                "intended_match": "exact",
                "targeted_replay_status": "structurally_reproduced",
                "intended_product_rank": 1,
                "best_competitor_product": None,
                "score_margin": None,
                "disposition": "clear",
                "validity": "structurally_supported",
                "checks": [],
                "operator_hint": options.get("operator_hint"),
                "advisory_only": True,
                "warnings": [],
                "schema_version": "1.3",
                "blind_prediction": {
                    "valid": True,
                    "status": "predicted",
                    "conditions_supplied": True,
                    "condition_profile_supplied": False,
                    "candidates": [{"rank": 1, "product_smiles": "CCN", "score": 0.9}],
                    "diagnostics": {"valid_pathway_count": 1},
                    "warnings": [],
                },
            }
        )

    monkeypatch.setattr(runtime_module, "assess_proposed_step", fake_assessment)

    payload = runtime.retrosynthesis_conditions(
        RetrosynthesisConditionsRequest(
            reaction_smiles="CCBr.N>>CCN",
            library_mode="compact",
            preferred_reaction_ids=["reaction:1"],
            starting_materials="CCBr.N",
            intended_product="CCN",
            operator_hint="OP1:test",
            use_forward_validation=True,
        )
    )

    condition = payload["recommendations"][0]
    assert condition["precedent_references"] == [reference]
    assert condition["precedent_experimental_details"] == [experimental]
    assert condition["condition_precedents"] == [
        {
            "reaction_id": "reaction:1",
            "observation_id": "observation:1",
            "reaction_smiles": "CCBr.N>>CCN",
            "reference_id": "REF1:paper",
            "reference_record": reference,
            "experimental_detail": experimental,
        }
    ]
    assert condition_options["preferred_reaction_ids"] == ("reaction:1",)
    assert captured["library"] is forward_library
    assert captured["recipe"] == {"bases": []}
    assert payload["forward_assessment"]["validity"] == ("structurally_supported")
    assert (
        payload["forward_assessment"]["blind_prediction_summary"]["conditions_supplied"]
        is True
    )


def test_health_and_capabilities_are_versioned() -> None:
    web = client()
    health = web.get("/api/v1/health")
    capabilities = web.get("/api/v1/capabilities")

    assert health.status_code == 200
    assert health.json()["api_schema_version"] == "1.0"
    assert capabilities.json()["data"]["index_available"] is True


def test_forward_condition_profile_catalog_is_versioned() -> None:
    response = client().get("/api/v1/forward-synthesis/condition-profiles")

    assert response.status_code == 200
    assert response.json()["data"]["definition_id"] == ("forward_condition_profiles.v1")


def test_multistep_retrosynthesis_contract_forwards_bounded_options() -> None:
    response = client().post(
        "/api/v1/retrosynthesis/routes",
        json={
            "target_smiles": "Cc1ccccc1",
            "library_mode": "compact",
            "top_k_routes": 3,
            "max_depth": 2,
            "molecular_weight_threshold": 140.0,
            "include_l0": False,
            "use_context": True,
            "diversify": True,
        },
    )

    assert response.status_code == 200
    result = response.json()["data"]
    assert result["route_count"] == 1
    assert result["max_depth"] == 2
    assert result["molecular_weight_threshold"] == 140.0


def test_multistep_retrosynthesis_rejects_depth_above_three() -> None:
    response = client().post(
        "/api/v1/retrosynthesis/routes",
        json={
            "target_smiles": "Cc1ccccc1",
            "max_depth": 4,
        },
    )

    assert response.status_code == 422


def test_coupled_strategy_contract_forwards_experimental_options() -> None:
    response = client().post(
        "/api/v1/retrosynthesis/coupled-strategies",
        json={
            "target_smiles": "CCOC(=O)c1cc(N)cc2c1OC(C)(C)C2",
            "top_k": 4,
            "include_l0": True,
            "use_context": False,
            "include_one_step_fallbacks": True,
        },
    )

    assert response.status_code == 200
    result = response.json()["data"]
    assert result["experimental"] is True
    assert result["target_smiles"] == "CCOC(=O)c1cc(N)cc2c1OC(C)(C)C2"
    assert result["request_options"] == {
        "top_k": 4,
        "include_l0": True,
        "use_context": False,
        "include_one_step_fallbacks": True,
    }


def test_coupled_strategy_contract_rejects_more_than_ten_results() -> None:
    response = client().post(
        "/api/v1/retrosynthesis/coupled-strategies",
        json={"target_smiles": "CN", "top_k": 11},
    )

    assert response.status_code == 422


def test_prepare_reaction_returns_typed_error() -> None:
    response = client().post(
        "/api/v1/reactions/prepare",
        json={"reaction_smiles": "invalid"},
    )

    assert response.status_code == 422
    assert response.json()["detail"] == {
        "code": "INVALID_REACTION",
        "message": "INVALID_REACTION",
    }


def test_recommendation_contract_forwards_validated_options() -> None:
    response = client().post(
        "/api/v1/recommendations",
        json={
            "reaction_smiles": "CCBr.N>>CCN",
            "library_mode": "compact",
            "top_k": 4,
            "use_rxnmapper": False,
            "ranking_preferences": {
                "profile_id": "default",
                "weights": {},
            },
        },
    )

    assert response.status_code == 200
    payload = response.json()
    assert payload["api_schema_version"] == "1.0"
    assert payload["data"]["query_reaction_smiles"] == "CCBr.N>>CCN"
    assert payload["data"]["recommendation_mode"] == "generic"
    assert payload["data"]["library_mode"] == "compact"
    assert payload["data"]["recommendations"][0]["recipe_id"] == "recipe:1"
    assert (
        payload["data"]["recommendations"][0]["synthesis_protocol"]["materials"][0][
            "cas"
        ]
        == "584-08-7"
    )


def test_recommendation_contract_accepts_weak_label_mode() -> None:
    response = client().post(
        "/api/v1/recommendations",
        json={
            "reaction_smiles": "Brc1ccccc1.CN>>CNc1ccccc1",
            "recommendation_mode": "weak_label_fallback",
            "top_k": 8,
        },
    )

    assert response.status_code == 200
    assert response.json()["data"]["recommendation_mode"] == ("weak_label_fallback")


def test_recommendation_contract_rejects_unknown_mode() -> None:
    response = client().post(
        "/api/v1/recommendations",
        json={
            "reaction_smiles": "Brc1ccccc1.CN>>CNc1ccccc1",
            "recommendation_mode": "label_only_magic",
        },
    )

    assert response.status_code == 422


def test_reaction_svg_rendering_contract() -> None:
    web = client()
    drawing = web.post(
        "/api/v1/render/reaction",
        json={"reaction_smiles": "CCBr.N>>CCN"},
    )

    assert drawing.status_code == 200
    assert drawing.headers["content-type"].startswith("image/svg+xml")
    assert drawing.content.startswith(b"<svg")


def test_both_web_profiles_return_the_same_adverse_experiment_as_standalone(tmp_path) -> None:
    from app.web_api.runtime import LocalRecommendationRuntime
    from condition_recommender import assess_step_plausibility
    from tests.condition_recommender.test_shared_core_retrieval import QUERY, engine, record

    good, failed = record(1, QUERY), record(2, QUERY)
    failed["yield_pct"] = 0
    recommender = engine(tmp_path, [good, failed], sqlite=True)
    expected = assess_step_plausibility(QUERY, recommender.index, recommender.shared_core_index,
                                        match_limit=1).to_dict()
    runtime = LocalRecommendationRuntime(index_path=tmp_path / "generic_index.sqlite", shared_core_enabled=True)
    for focused in (True, False):
        web = TestClient(create_app(runtime=runtime, frontend_dist="missing", recommendation_only=focused))
        res = web.post("/api/v1/steps/evidence", json={"reaction_smiles": QUERY, "match_limit": 1})
        assert res.status_code == 200, res.text
        data = res.json()["data"]
        for key in ("grade", "index_source_identity", "query_evidence_quality", "support_counts"):
            assert data[key] == expected[key]
        assert data["closest_adverse_match"]["precedent"]["observation_id"] == "obs-2"
        assert data["closest_adverse_match"]["outcome"] == "zero_yield"
        assert data["enhanced"]["promotion"] == "neutral"
        assert data["enhanced"]["experimental_outcome"] == "mixed"
        assert data["enhanced"]["positive_match"]["precedent"]["observation_id"] == "obs-1"
        assert data["enhanced"]["adverse_match"]["precedent"]["observation_id"] == "obs-2"
        assert data["procedures_by_observation"] == {}
        response = web.post("/api/v1/steps/evidence", json={"reaction_smiles": QUERY,
                            "recipe": {"temperature_c": 25}, "match_limit": 2})
        assert response.status_code == 200, response.text
        view = response.json()["data"]
        assert view["grade"] == data["grade"]
        matched = next(group for group in view["recipe_evidence"]["outcome_counts"] if group["status"] == "matches_stated_fields")
        assert matched["zero_yield"] == 1 and matched["at_or_above_threshold"] == 1
        assert web.post("/api/v1/steps/evidence", json={"reaction_smiles": QUERY, "match_limit": 0}).status_code == 422


def test_feature_analysis_and_molecule_rendering_contracts() -> None:
    web = client()
    feature_result = web.post(
        "/api/v1/features/analyze",
        json={"input_smiles": "Brc1ccccc1", "use_rxnmapper": False},
    )
    drawing = web.post(
        "/api/v1/render/molecule",
        json={"molecule_smiles": "Brc1ccccc1"},
    )

    assert feature_result.status_code == 200
    assert feature_result.json()["data"]["input_kind"] == "molecule"
    assert feature_result.json()["data"]["overview"]["atom_count"] == 6
    assert drawing.status_code == 200
    assert drawing.headers["content-type"].startswith("image/svg+xml")
    assert drawing.content.startswith(b"<svg")


def test_retrosynthesis_contract_forwards_operator_options() -> None:
    response = client().post(
        "/api/v1/retrosynthesis",
        json={
            "target_smiles": "CCN",
            "library_mode": "compact",
            "top_k": 7,
            "include_l0": False,
            "use_context": True,
            "diversify": True,
            "use_precursor_realism": True,
            "use_forward_validation": False,
        },
    )

    assert response.status_code == 200
    payload = response.json()["data"]
    assert payload["target_smiles"] == "CCN"
    assert payload["library_mode"] == "compact"
    assert payload["precursor_realism_enabled"] is True
    assert payload["forward_validation_enabled"] is False
    assert payload["strategies"][0]["representative"]["precursor_smiles"] == "CCBr.N"


def test_forward_synthesis_contract_supports_blind_prediction_and_step_audit() -> None:
    web = client()
    blind = web.post(
        "/api/v1/forward-synthesis",
        json={
            "starting_materials": "CCBr.N",
            "library_mode": "compact",
            "top_k": 7,
            "include_l0": False,
            "include_self_reactions": False,
        },
    )
    audit = web.post(
        "/api/v1/forward-synthesis",
        json={
            "starting_materials": "CCBr.N",
            "intended_product": "CCN",
            "operator_hint": "OP1:test",
            "recipe": {"temperature_c": 80},
            "library_mode": "compact",
        },
    )

    assert blind.status_code == 200
    assert blind.json()["data"]["analysis_mode"] == "blind_prediction"
    assert (
        blind.json()["data"]["prediction"]["candidates"][0]["product_smiles"] == "CCN"
    )
    assert audit.status_code == 200
    assert audit.json()["data"]["analysis_mode"] == "step_assessment"
    assert audit.json()["data"]["assessment"]["disposition"] == "clear"
    assert audit.json()["data"]["assessment"]["operator_hint"] == "OP1:test"


def test_forward_synthesis_contract_rejects_reaction_smiles_inputs() -> None:
    response = client().post(
        "/api/v1/forward-synthesis",
        json={"starting_materials": "CCBr.N>>CCN"},
    )

    assert response.status_code == 422


def test_retrosynthesis_conditions_contract_is_independent() -> None:
    response = client().post(
        "/api/v1/retrosynthesis/conditions",
        json={
            "reaction_smiles": "CCBr.N>>CCN",
            "library_mode": "compact",
            "top_k": 3,
        },
    )

    assert response.status_code == 200
    payload = response.json()["data"]
    assert payload["status"] == "recommended_direct"
    assert payload["query_reaction_smiles"] == "CCBr.N>>CCN"


def test_conditioned_forward_reaudit_requires_the_proposed_step() -> None:
    response = client().post(
        "/api/v1/retrosynthesis/conditions",
        json={
            "reaction_smiles": "CCBr.N>>CCN",
            "use_forward_validation": True,
        },
    )

    assert response.status_code == 422


def test_retrosynthesis_contract_requires_one_target() -> None:
    response = client().post(
        "/api/v1/retrosynthesis",
        json={"target_smiles": "", "library_mode": "compact"},
    )

    assert response.status_code == 422


def test_request_contract_rejects_unknown_fields() -> None:
    response = client().post(
        "/api/v1/recommendations",
        json={
            "reaction_smiles": "CCBr.N>>CCN",
            "unknown_option": True,
        },
    )

    assert response.status_code == 422
