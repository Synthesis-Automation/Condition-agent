"""Use synthetic report artifacts to exercise the release decision without touching a held-out corpus."""

import json
import sys
from pathlib import Path

from condition_recommender import release_validation_cli
from condition_recommender.evaluation_identity import domain_hashes, file_sha256, identity_digest, retrieval_settings
from condition_recommender.evaluation_panel import panel_protocol
from condition_recommender.release_validation import build_release_readiness_report


def _write(root, name, value):
    path = root / f"{name}.json"
    path.write_text(json.dumps(value), encoding="utf-8")
    return path


def test_release_gate_binds_source_protocol_measurements_and_human_form(tmp_path: Path, monkeypatch):
    settings = retrieval_settings()
    hashes = domain_hashes()
    measured = dict(query_count=100, covered_query_count=80, seen_recipe_query_count=60, topk_recipe_match_count=50,
                    coverage_rate=0.8, topk_recipe_recovery_rate=0.5, hard_incompatible_recommendation_count=0,
                    seen_recipe_top1_recovery_rate=0.4)
    cohorts, baselines = {}, {}
    for name, mode, role in (("grouped", "grouped_random", "development"),
                             ("scaffold", "scaffold_disjoint", "development"),
                             ("untouched", "grouped_random", "untouched")):
        root = tmp_path / name
        root.mkdir()
        panel = root / "frozen_panel.sqlite"
        panel.write_bytes(f"Synthetic fixture for {name}".encode())
        queries = [f"{name}-{i}" for i in range(100)]
        previous = [{"index_identity": k} for k in ("grouped", "scaffold", "calibration")] if role == "untouched" else []
        common = dict(source_identity="source", partition=role, prior_exclusions=previous,
                      protocol=panel_protocol(), panel_sha256=file_sha256(panel))
        manifest = _write(root, "frozen_panel_manifest", {
            **common, "status": "frozen_before_retrieval_outcomes", "code_definition_sha256": hashes,
            "splits": {mode: {"query_ids": queries}}})
        frozen = dict(**common, manifest_path=str(manifest), manifest_sha256=file_sha256(manifest),
                      query_ids_sha256=identity_digest(queries))
        split = dict(split_mode=mode, leakage_group_count=0, reference_overlap_count=0, mapping_equivalence_overlap_count=0,
                     canonical_reaction_overlap_count=0, scaffold_overlap_count=0)
        report = dict(split=split, metrics=measured, frozen_panel=frozen, parameters={"top_k": 5},
                      evaluation_identity={**settings, "index_identity": name})
        cohorts[name] = _write(root, "scored", report)
        baselines[name] = _write(root, "baseline", {**report, "evaluation_identity": {**report["evaluation_identity"], "engine": "baseline"}})
    calibration = _write(tmp_path, "calibration", dict(
        promoted=True, promotion_reasons=[], calibration_definition_id="generic_calibration.v1",
        evaluation_identity={**settings, "index_identity": "calibration"},
        development_identity={**settings, "index_identity": "grouped"},
        validation_metrics={"selected": measured, "current": measured}))
    conversion = _write(tmp_path, "conversion", dict(input_row_count=10, output_row_count=10, failed_shard_count=0, integrity={"valid": True}))
    index = _write(tmp_path, "index", {"valid": True, "index_id": "source"})
    out = tmp_path / "readiness.json"
    args = (conversion, index, *cohorts.values(), calibration, out)
    shared_review = {"index_sha256": file_sha256(tmp_path / "grouped/frozen_panel.sqlite"),
                     "purpose": "release_review", "evaluation_identity": {**settings, "index_identity": "grouped"}}
    review_dir = tmp_path / "synthetic_review"
    review_dir.mkdir()
    _write(review_dir, "review_report", shared_review)
    provenance = {}
    for label, filename in (("packet_report", "review_report.json"), ("review_packet", "review_packet.jsonl"),
                            ("html_packet", "review_packet.html"), ("review_form", "review_form.csv"),
                            ("answer_key", "answer_key.jsonl")):
        artifact = review_dir / filename
        if not artifact.exists():
            artifact.write_text("Synthetic unit-test input", encoding="utf-8")
        provenance[f"{label}_sha256"] = file_sha256(artifact)
    human = {**shared_review, "schema_version": "1.1", "artifact_type": "generic_chemist_review_summary",
             "completed": True, "packet_directory": str(review_dir), "provenance": provenance,
             "reviewer": {"name": "Synthetic fixture", "independent": True, "signed_off": True},
             "unresolved_systematic_defect_count": 0, "unresolved_systematic_defects": [],
             "metrics": dict(acceptable_recommendation_count=1, recommendation_candidate_count=1,
                             negative_control_count=1, candidate_count=2, rejected_negative_control_count=1,
                             accepted_negative_control_count=0)}
    review = _write(tmp_path, "review", human)
    def run():
        return build_release_readiness_report(*args, baseline_evaluation_paths=baselines, chemist_review_summary_path=review)

    cli_args = [str(item) for item in args] + ["--chemist-review-summary-path", str(review)]
    for name, path in baselines.items():
        cli_args.extend([f"--{name}-baseline", str(path)])
    monkeypatch.setattr(sys, "argv", ["release", *cli_args])
    release_validation_cli.main()
    assert json.loads(out.read_text())["production_release_ready"]
    for field, value in (("index_sha256", "wrong"), ("purpose", "development"),
                         ("evaluation_identity", {**settings, "index_identity": "calibration"})):
        _write(tmp_path, "review", {**human, field: value})
        assert not run()["production_release_ready"]
    _write(tmp_path, "review", human)
    untouched = json.loads(cohorts["untouched"].read_text())
    for changes in ({"covered_query_count": 0, "coverage_rate": 0},
                    {"covered_query_count": 74, "coverage_rate": 0.74},
                    {"topk_recipe_match_count": 47, "topk_recipe_recovery_rate": 0.47},
                    {"topk_recipe_match_count": None}):
        _write(cohorts["untouched"].parent, "scored", {**untouched, "metrics": {**measured, **changes}})
        assert not run()["gates"]["frozen_quality_limits_met"]
    # A matching pair of doctored limits cannot replace the project protocol.
    for path in (cohorts["untouched"], baselines["untouched"]):
        value = json.loads(path.read_text())
        value["metrics"] = measured
        value["frozen_panel"]["protocol"]["maximum_coverage_loss"] = 1.0
        _write(path.parent, path.stem, value)
    assert not run()["machine_release_ready"]
