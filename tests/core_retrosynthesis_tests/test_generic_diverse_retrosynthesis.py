"""Generic graph-operator compilation and diverse-search regressions."""

from __future__ import annotations

import gzip
import json
from dataclasses import replace
from pathlib import Path

import pytest

from reactive_taxonomy import featurize_reaction
from core_retrosynthesis import (
    GenericTemplateLibrary,
    FullScaleBuildConfig,
    audit_operator_library_coverage,
    build_full_scale_operator_library,
    build_generic_library,
    compile_generic_templates,
    disconnect_generic_target,
    disconnect_generic_target_detailed,
    disconnect_operator_ladder,
    render_comparison_html,
)
from core_retrosynthesis.diverse_benchmark import run_diverse_benchmark
from core_retrosynthesis.generic_compiler import (
    analyze_generic_reaction,
    classify_reaction_smiles,
    classify_reaction_with_site,
)
from core_retrosynthesis.operator_benchmark import (
    run_operator_coverage_benchmark,
)
from core_retrosynthesis import generic_search as generic_search_module
from core_retrosynthesis.step_precedents import lookup_reaction_precedents
from core_retrosynthesis.sources import (
    iter_library_rows,
    resolve_library_mode,
    source_shard_files,
)


REACTIONS = {
    "acyl_substitution": (
        "O=C(O)c1ccccc1.NCc1ccccc1>>"
        "O=C(NCc1ccccc1)c1ccccc1"
    ),
    "c_c_coupling": (
        "Brc1ccccc1.OB(O)c1ccccc1>>"
        "c1ccc(-c2ccccc2)cc1"
    ),
    "carbonyl_oxidation": "OCCc1ccccc1>>O=CCc1ccccc1",
    "carbonyl_reduction": "O=Cc1ccccc1>>OCc1ccccc1",
    "conjugate_addition": (
        "CC1C(=O)CCCC1=O.O=[N+]([O-])/C=C/c1ccccc1Cl>>"
        "CC1(C(C[N+](=O)[O-])c2ccccc2Cl)C(=O)CCCC1=O"
    ),
    "carbonyl_condensation": (
        "CCN.O=Cc1ccc(Oc2ccccc2)cc1>>"
        "CCNCc1ccc(Oc2ccccc2)cc1"
    ),
    "ring_formation": "C#CC.[N-]=[N+]=NCC>>CCn1cc(C)nn1",
}


@pytest.mark.parametrize("policy,support", [("exact", 2), ("relaxed", 1)])
def test_legacy_mixed_and_relaxed_templates_cannot_cite_failed_source_witnesses(policy, support) -> None:
    library = build_generic_library(
        [{"reaction_id": "r1", "reference_id": "ref1", "reaction_smiles": "CCBr.N>>CCN"}],
        levels=("L1",), admission_mode="data_driven",
    )
    original = library.templates[0]
    witness = replace(original.precedents[0], precursor_smiles="[13CH3]CBr.N")
    template = replace(original, precedents=(witness,), stereo_policy=policy, observation_support=support)
    old = replace(library, definition={}, templates=(template,))
    candidates, diagnostics = disconnect_generic_target_detailed("CCN", old)
    assert not candidates
    assert diagnostics.source_revalidation_failure_count == 1
    assert diagnostics.template_budget_excluded_count == 0
    lookup = lookup_reaction_precedents(
        step_id="s", template_id=template.template_id, operator_id=template.operator_id,
        product_smiles="CCN", precursor_smiles="CCBr.N", library=old,
    )
    assert lookup.available_precedent_count == 0 and not lookup.matches


def test_disputed_supplied_center_cannot_train_or_replay_an_operator():
    from core_retrosynthesis.generic_compiler import template_source_verified
    from core_retrosynthesis.mapping import materialize_atom_mapping
    from forward_synthesis import build_forward_library

    left = "[CH3:1][CH2:2][CH2:3][OH:4]"
    correct = f"{left}>>[CH3:1][CH2:2][CH:3]=[O:4]"
    swapped = f"{left}>>[CH3:3][CH2:2][CH:1]=[O:4]"
    result = compile_generic_templates({"reaction_smiles": swapped}, admission_mode="data_driven")
    assert not result.templates and result.rejection_reason == "source_mapping_conflict"
    assert materialize_atom_mapping(swapped) is None
    library = build_generic_library([{"reaction_smiles": correct}], levels=("L1",), admission_mode="data_driven")
    template, = library.templates
    assert template_source_verified(template, library)
    witness = replace(template.precedents[0], mapped_reaction_smiles=swapped)
    legacy = replace(template, precedents=(witness,))
    assert not template_source_verified(legacy, library)
    forward = build_forward_library(replace(library, templates=(legacy,)), require_source_round_trip=False)
    assert not forward.operators and forward.rejection_counts == {"source_mapping_conflict": 1}


def _row(kind: str, *, ordinal: int = 1) -> dict:
    return _row_from_reaction(
        REACTIONS[kind],
        reaction_id=f"{kind}-{ordinal}",
        reference_id=f"reference-{kind}-{ordinal}",
        sampling_cohort=kind,
    )


def _row_from_reaction(
    reaction_smiles: str,
    *,
    reaction_id: str,
    reference_id: str,
    sampling_cohort: str = "synthetic",
) -> dict:
    analysis = featurize_reaction(reaction_smiles)
    assert analysis.valid and analysis.reaction_core is not None
    value = analysis.to_dict()
    return {
        "reaction_id": reaction_id,
        "reference_id": reference_id,
        "reaction_smiles": reaction_smiles,
        "reaction_core": value["reaction_core"],
        "reaction_observation": value["observation"],
        "reaction_completeness": value["reaction_completeness"],
        "_sampling_cohort": sampling_cohort,
    }


@pytest.mark.parametrize("kind", tuple(REACTIONS))
@pytest.mark.parametrize("engine", ("reaction_core", "rdchiral"))
def test_compiles_source_round_tripped_diverse_archetypes(
    kind: str,
    engine: str,
) -> None:
    result = compile_generic_templates(_row(kind), engine=engine)

    assert result.rejection_reason is None
    assert result.templates
    assert {template.transformation_kind for template in result.templates} == {kind}
    assert all(template.reaction_smarts.count(">>") == 1 for template in result.templates)


def test_generic_reduction_generalizes_and_hard_filters_archetype() -> None:
    library = build_generic_library(
        (_row("carbonyl_reduction"),),
        engine="reaction_core",
    )

    candidates = disconnect_generic_target(
        "OCc1ccc(F)cc1",
        library,
        transformations=("carbonyl_reduction",),
        top_k=5,
    )
    incompatible = disconnect_generic_target(
        "COc1ccc(F)cc1",
        library,
        transformations=("carbonyl_reduction",),
        top_k=5,
    )

    assert candidates
    assert candidates[0].precursor_smiles == "O=Cc1ccc(F)cc1"
    assert candidates[0].forward_validation_status == "verified_signature"
    assert incompatible == ()


def test_generic_library_serialization_round_trip() -> None:
    library = build_generic_library(
        (_row("carbonyl_reduction"), _row("ring_formation")),
        engine="reaction_core",
    )

    loaded = GenericTemplateLibrary.from_dict(library.to_dict())

    assert loaded == library


def test_data_driven_compiler_admits_unclassified_graph_edits() -> None:
    row = _row_from_reaction(
        "CC=CC>>CCCC",
        reaction_id="hydrogenation-1",
        reference_id="hydrogenation-reference-1",
    )

    supported = compile_generic_templates(row, admission_mode="supported")
    data_driven = compile_generic_templates(
        row,
        levels=("L0", "L1", "L2"),
        admission_mode="data_driven",
    )

    assert supported.rejection_reason == "unsupported_edit_archetype"
    assert data_driven.templates
    assert all(
        template.transformation_kind is None
        for template in data_driven.templates
    )
    assert len({template.operator_id for template in data_driven.templates}) == 1
    assert len({template.realization_id for template in data_driven.templates}) == 1
    assert all(template.operator_signature for template in data_driven.templates)


def test_operator_consolidates_suzuki_handle_realizations() -> None:
    product = "c1ccc(-c2ccccc2)cc1"
    rows = (
        _row_from_reaction(
            f"Brc1ccccc1.OB(O)c1ccccc1>>{product}",
            reaction_id="suzuki-acid",
            reference_id="suzuki-reference-acid",
        ),
        _row_from_reaction(
            "CC1(C)OB(c2ccccc2)OC1(C)C.Clc1ccccc1>>"
            f"{product}",
            reaction_id="suzuki-pinacol",
            reference_id="suzuki-reference-pinacol",
        ),
    )

    library = build_generic_library(
        rows,
        levels=("L0", "L1", "L2"),
        admission_mode="data_driven",
    )

    assert len(library.operators) == 1
    assert len(library.operators[0].realization_ids) == 2
    assert len({template.synthon_signature for template in library.templates}) == 1
    assert len({template.operator_id for template in library.templates}) == 1
    assert len({template.realization_id for template in library.templates}) == 2
    assert len(library.completion_groups) == 2
    assert all(
        len(group.realization_ids) == 1 for group in library.completion_groups
    )

    candidates = disconnect_operator_ladder(product, library, top_k=6)
    levels = [candidate.abstraction_level for candidate in candidates]
    level_rank = {"L2": 0, "L1": 1, "L0": 2}
    assert candidates
    assert levels[0] == "L2"
    assert [level_rank[level] for level in levels] == sorted(
        level_rank[level] for level in levels
    )


def test_realization_identity_ignores_unrelated_substrate_scaffold() -> None:
    rows = tuple(
        _row_from_reaction(
            reaction,
            reaction_id=f"reduction-{ordinal}",
            reference_id=f"reduction-reference-{ordinal}",
        )
        for ordinal, reaction in enumerate(
            (
                "O=Cc1ccccc1>>OCc1ccccc1",
                "O=Cc1ccc(F)cc1>>OCc1ccc(F)cc1",
            ),
            start=1,
        )
    )

    library = build_generic_library(
        rows,
        levels=("L0", "L1", "L2"),
        admission_mode="data_driven",
    )

    assert len({template.realization_id for template in library.templates}) == 1
    assert all(template.observation_support == 2 for template in library.templates)
    assert len(library.completion_groups) == 1


def test_missing_serialized_core_is_recomputed_only_when_verified() -> None:
    row = _row("carbonyl_reduction")
    row.pop("reaction_core")
    row.pop("reaction_observation")

    recovered = compile_generic_templates(
        row,
        admission_mode="data_driven",
    )
    rejected = compile_generic_templates(
        {"reaction_id": "unmappable", "reaction_smiles": "not-a-reaction"},
        admission_mode="data_driven",
    )

    assert recovered.templates
    assert recovered.diagnostics is not None
    assert recovered.diagnostics["recovered_stored_inputs"] is True
    assert rejected.rejection_reason == "atom_mapping_unavailable"
    assert rejected.rejection_stage == "mapping"


def test_source_screen_precedes_operator_round_trip_and_support() -> None:
    row = {**_row("carbonyl_reduction"), "source_dataset": "cbyd",
           "reaction_signature": {"signature_id": "fixture"}}
    consistent = {"source_transfer_assessment": {"mapping": {"issues": []}}}
    conflicting = {"source_transfer_assessment": {"mapping": {"issues": [
        "source_product_atom_origin_unverified", "source_mapped_inputs_disagree",
    ]}}}
    records = [
        {**row, "source": consistent, "reaction_id": "clean",
         "admission_reasons": ["partial_atom_mapping", "source_model_mapping_requires_review"]},
        {**row, "source": conflicting, "reaction_id": "conflict"},
        {**row, "source": consistent, "reaction_signature": None, "reaction_id": "lookup"},
        {**row, "reaction_id": "unassessed"},
        {**_row("carbonyl_reduction"), "reaction_id": "older"},
    ]
    ledger = []
    library = build_generic_library(records, admission_mode="data_driven", admission_callback=ledger.append)
    assert library.accepted_observation_count == 2
    assert {p.reaction_id for t in library.templates for p in t.precedents} == {"clean", "older"}
    assert all(t.observation_support == 2 for t in library.templates)
    rejected = {entry["reaction_id"]: entry for entry in ledger if entry["status"] == "rejected"}
    assert {name: entry["reason"] for name, entry in rejected.items()} == {
        "conflict": "source_mapping_conflict",
        "lookup": "source_reaction_signature_unavailable",
        "unassessed": "source_mapping_conflict",
    }
    assert all(entry["stage"] == "source" for entry in rejected.values())
    assert rejected["conflict"]["diagnostics"] == {
        "source_exclusions": ["source_mapped_inputs_disagree", "source_product_atom_origin_unverified"],
        "recomputed_evidence": False,
    }


def test_product_index_preserves_results_and_reports_pruning() -> None:
    library = build_generic_library(
        (_row("carbonyl_reduction"), _row("carbonyl_condensation")),
        levels=("L1", "L2"),
        admission_mode="data_driven",
    )

    indexed, diagnostics = disconnect_generic_target_detailed(
        "OCc1ccc(F)cc1",
        library,
        top_k=5,
    )
    unindexed = disconnect_generic_target(
        "OCc1ccc(F)cc1",
        GenericTemplateLibrary.from_dict(
            {**library.to_dict(), "retrieval_index": None}
        ),
        top_k=5,
    )

    assert [item.precursor_smiles for item in indexed] == [
        item.precursor_smiles for item in unindexed
    ]
    assert diagnostics.indexed_template_count < len(library.templates)
    assert diagnostics.valid_candidate_count >= len(indexed)


def test_staged_validation_stops_after_enough_verified_actions() -> None:
    library = build_generic_library(
        (_row("carbonyl_reduction"), _row("carbonyl_condensation")),
        levels=("L1", "L2"),
        admission_mode="data_driven",
    )

    exhaustive, exhaustive_diagnostics = disconnect_generic_target_detailed(
        "OCc1ccc(F)cc1",
        library,
        top_k=5,
    )
    staged, staged_diagnostics = disconnect_generic_target_detailed(
        "OCc1ccc(F)cc1",
        library,
        top_k=5,
        stop_after_valid_candidates=1,
    )

    assert staged
    assert staged[0].forward_validation_status == "verified_signature"
    assert staged[0].precursor_smiles == exhaustive[0].precursor_smiles
    assert staged_diagnostics.valid_candidate_count == 1
    assert staged_diagnostics.validation_attempt_count <= (
        exhaustive_diagnostics.validation_attempt_count
    )


def test_rdchiral_mapping_prevents_unchanged_halogen_swap() -> None:
    mapped_source = (
        "[CH3:1][CH2:2][O:3][C:4]([c:6]1[cH:10][nH:9][n:8][cH:7]1)=[O:5]."
        "[CH3:11][n:12]1[n:16][cH:15][c:14]([C:17]([CH2:19]Br)=[O:18])"
        "[cH:13]1>>[CH3:1][CH2:2][O:3][C:4]([c:6]1[cH:10][n:9]"
        "([CH2:19][C:17]([c:14]2[cH:13][n:12]([CH3:11])[n:16][cH:15]2)"
        "=[O:18])[n:8][cH:7]1)=[O:5]"
    )
    row = _row_from_reaction(
        mapped_source,
        reaction_id="mapped-n-alkylation",
        reference_id="mapped-n-alkylation-reference",
    )
    library = build_generic_library(
        (row,),
        levels=("L1", "L2"),
        admission_mode="data_driven",
    )

    candidates = disconnect_generic_target(
        "Cn1ncc2cc(Br)cc(F)c21",
        library,
        levels=("L1",),
        top_k=5,
    )

    assert candidates
    assert candidates[0].precursor_smiles == "CBr.Fc1cc(Br)cc2cn[nH]c12"
    assert candidates[0].operator_id == library.operators[0].operator_id
    assert candidates[0].condition_query_reaction_smiles
    assert ":" in candidates[0].condition_query_reaction_smiles
    assert ">>" in candidates[0].condition_query_reaction_smiles


def test_competition_audit_warns_without_changing_ranking(monkeypatch) -> None:
    reaction = "Cc1[nH]cnc1CCl.NCCS>>NCCSCc1c(C)[nH]cn1"
    library = build_generic_library(
        (
            _row_from_reaction(
                reaction,
                reaction_id="cysteamine-s-alkylation",
                reference_id="cysteamine-s-alkylation-reference",
            ),
        ),
        levels=("L1", "L2"),
        admission_mode="data_driven",
    )

    audited = disconnect_generic_target(
        "NCCSCc1c(C)[nH]cn1",
        library,
        top_k=5,
    )
    monkeypatch.setattr(
        generic_search_module,
        "_selectivity_warnings",
        lambda reaction_smiles: (),
    )
    unaudited = disconnect_generic_target(
        "NCCSCc1c(C)[nH]cn1",
        library,
        top_k=5,
    )

    assert audited[0].precursor_smiles == "Cc1[nH]cnc1CCl.NCCS"
    assert audited[0].selectivity_warnings
    assert audited[0].selectivity_warnings[0].selected_outcome.element == "S"
    assert {
        outcome.element
        for outcome in audited[0].selectivity_warnings[0].competing_outcomes
    } == {"N"}
    assert [
        (candidate.precursor_smiles, candidate.score)
        for candidate in audited
    ] == [
        (candidate.precursor_smiles, candidate.score)
        for candidate in unaudited
    ]


def test_resumable_full_scale_merge_deduplicates_observations(tmp_path) -> None:
    source = tmp_path / "source"
    output = tmp_path / "output"
    source.mkdir()
    row = _row("carbonyl_reduction")
    for ordinal in (1, 2):
        with gzip.open(
            source / f"part-{ordinal:05d}.jsonl.gz",
            "wt",
            encoding="utf-8",
        ) as handle:
            handle.write(json.dumps(row) + "\n")

    config = FullScaleBuildConfig(levels=("L1", "L2"))
    progress_events = []
    library, report = build_full_scale_operator_library(
        source,
        output,
        config=config,
        progress_callback=progress_events.append,
        progress_interval_seconds=0.01,
    )
    first_manifests = {
        path.name: path.stat().st_mtime_ns
        for path in (output / "shards").glob("*.manifest.json")
    }
    _, repeated_report = build_full_scale_operator_library(
        source,
        output,
        config=config,
    )

    assert library.source_row_count == 2
    assert library.accepted_observation_count == 1
    assert report["duplicate_accepted_observations"] == 1
    assert repeated_report["accepted_observations"] == 1
    assert first_manifests == {
        path.name: path.stat().st_mtime_ns
        for path in (output / "shards").glob("*.manifest.json")
    }
    assert (output / "operator_library_v3.json.gz").is_file()
    assert (output / "support.sqlite3").is_file()
    assert progress_events[0]["phase"] == "compile"
    assert progress_events[0]["completed_shards"] == 0
    assert {event["phase"] for event in progress_events} >= {
        "compile",
        "merge",
        "finalize",
        "complete",
    }
    assert progress_events[-1]["phase"] == "complete"


def test_mode_source_uses_combined_rows_and_manifest_shards(tmp_path) -> None:
    root = tmp_path / "literature"
    mode_dir = root / "compact"
    batch_dir = mode_dir / "batches" / "batch-one"
    shards_dir = batch_dir / "shards"
    shards_dir.mkdir(parents=True)
    first = {**_row("carbonyl_reduction"), "source_path": "NaBH4.csv"}
    second = {**_row("c_c_coupling"), "source_path": "Suzuki.csv"}
    combined_path = mode_dir / "combined_records.jsonl.gz"
    with gzip.open(combined_path, "wt", encoding="utf-8") as handle:
        handle.write(json.dumps(first) + "\n")
        handle.write(json.dumps(second) + "\n")
    shard_path = shards_dir / "part-00000.jsonl.gz"
    with gzip.open(shard_path, "wt", encoding="utf-8") as handle:
        handle.write(json.dumps(first) + "\n")
    manifest_path = batch_dir / "shard_manifest.json"
    manifest_path.write_text(
        json.dumps(
            {
                "source_files": [{"coverage_complete": True}],
                "shards": [
                    {
                        "status": "complete",
                        "output_path": "shards/part-00000.jsonl.gz",
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    (mode_dir / "combined_batch_manifest.json").write_text(
        json.dumps({"batch_manifests": [{"path": str(manifest_path)}]}),
        encoding="utf-8",
    )

    selected = resolve_library_mode(root, "compact")

    assert selected == mode_dir
    assert [row["source_path"] for row in iter_library_rows(selected)] == [
        "NaBH4.csv",
        "Suzuki.csv",
    ]
    assert [
        row["source_path"]
        for row in iter_library_rows(selected, include=("Suzuki*.csv",))
    ] == ["Suzuki.csv"]
    assert source_shard_files(selected) == (shard_path,)


def test_source_shards_resolve_multi_source_saved_batch_manifests(
    tmp_path: Path,
) -> None:
    mode_dir = tmp_path / "compact"
    batch_dir = mode_dir / "batches" / "multi-source"
    conversion_dir = mode_dir / "converted_sources" / "source-a"
    shard_dir = conversion_dir / "shards"
    shard_dir.mkdir(parents=True)
    batch_dir.mkdir(parents=True)
    shard_path = shard_dir / "part-00000.jsonl.gz"
    with gzip.open(shard_path, "wt", encoding="utf-8") as handle:
        handle.write(json.dumps(_row("carbonyl_reduction")) + "\n")
    conversion_manifest = conversion_dir / "shard_manifest.json"
    conversion_manifest.write_text(
        json.dumps(
            {
                "artifact_type": "generic_sharded_conversion",
                "source_files": [{"coverage_complete": True}],
                "shards": [
                    {
                        "status": "complete",
                        "output_path": "shards/part-00000.jsonl.gz",
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    batch_manifest = batch_dir / "shard_manifest.json"
    batch_manifest.write_text(
        json.dumps(
            {
                "artifact_type": "saved_recommendation_batch_manifest",
                "source_files": [{"coverage_complete": True}],
                "source_manifests": [
                    {
                        "path": "relocated/missing/shard_manifest.json",
                        "relative_path": (
                            "../../converted_sources/source-a/"
                            "shard_manifest.json"
                        ),
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    (mode_dir / "combined_batch_manifest.json").write_text(
        json.dumps({"batch_manifests": [{"path": str(batch_manifest)}]}),
        encoding="utf-8",
    )

    assert source_shard_files(mode_dir) == (shard_path,)


def test_coverage_audit_attributes_operator_recovery(tmp_path) -> None:
    row = _row("carbonyl_reduction")
    library = build_generic_library(
        (row,),
        levels=("L1", "L2"),
        admission_mode="data_driven",
    )

    report = audit_operator_library_coverage(
        (row,),
        library,
        tmp_path,
        top_k=5,
        max_candidates_to_validate=10,
    )

    assert report["stage_counts"] == {"operator_recovered": 1}
    assert report["metrics"]["top5_operator_recall"] == 1.0
    assert (tmp_path / "coverage_audit.json").is_file()
    assert (tmp_path / "coverage_cases.jsonl.gz").is_file()


def test_generic_identity_separates_operator_and_synthon() -> None:
    identity = analyze_generic_reaction("CC=CC>>CCCC")

    assert identity is not None
    assert identity.named_annotation is None
    assert identity.operator_signature
    assert identity.synthon_signature.startswith("SYN1:")
    assert identity.disconnection_site_key.startswith("SITE1:")


def test_structural_classifier_does_not_use_family_names() -> None:
    row = _row("acyl_substitution")
    row["source_declared_family"] = "incorrect_family_label"

    result = compile_generic_templates(row, engine="reaction_core")

    assert result.templates[0].transformation_kind == "acyl_substitution"
    assert classify_reaction_smiles(REACTIONS["acyl_substitution"]) == (
        "acyl_substitution"
    )
    assert classify_reaction_smiles("CCO>>CCO") is None


def test_disconnection_site_ignores_suzuki_handle_form() -> None:
    product = "Cc1ccc(-c2ccccc2)cc1"
    boronic_acid = f"Brc1ccccc1.Cc1ccc(B(O)O)cc1>>{product}"
    pinacol_chloride = (
        "CC1(C)OB(c2ccc(C)cc2)OC1(C)C.Clc1ccccc1>>"
        f"{product}"
    )

    acid_kind, acid_site = classify_reaction_with_site(boronic_acid)
    pinacol_kind, pinacol_site = classify_reaction_with_site(pinacol_chloride)

    assert acid_kind == pinacol_kind == "c_c_coupling"
    assert acid_site.startswith("SITE1:")
    assert acid_site == pinacol_site


def test_disconnection_site_is_invariant_to_mapped_source_serialization() -> None:
    template = compile_generic_templates(
        _row("conjugate_addition"),
        engine="reaction_core",
        levels=("L1",),
    ).templates[0]
    precedent = template.precedents[0]

    mapped = classify_reaction_with_site(precedent.mapped_reaction_smiles)
    canonical = classify_reaction_with_site(
        f"{precedent.precursor_smiles}>>{precedent.product_smiles}"
    )

    assert mapped == canonical


def test_site_diverse_ranking_exposes_distinct_product_bonds() -> None:
    library = build_generic_library((_row("c_c_coupling"),), engine="reaction_core")

    candidates = disconnect_generic_target(
        "Cc1ccc(-c2ccc(-c3ccc(F)cc3)cc2)cc1",
        library,
        transformations=("c_c_coupling",),
        top_k=4,
        max_candidates_to_validate=20,
        diversify_sites=True,
    )

    unique_sites = {candidate.disconnection_site_key for candidate in candidates}
    assert len(unique_sites) >= 2
    assert len({candidate.disconnection_site_key for candidate in candidates[:2]}) == 2


def test_diverse_benchmark_writes_leakage_safe_artifacts(tmp_path) -> None:
    rows = tuple(
        _row(kind, ordinal=ordinal)
        for kind in ("carbonyl_reduction", "ring_formation")
        for ordinal in range(1, 7)
    )

    report = run_diverse_benchmark(
        rows,
        tmp_path,
        test_fraction=0.3,
        max_targets_per_transformation=2,
        top_k=3,
        max_candidates_to_validate=5,
    )

    assert report["split"]["evaluated_targets"] >= 2
    assert set(report["metrics"]) == {
        "baseline",
        "core_context",
        "core_l1_context",
        "core_l2_context",
        "core_site_diverse",
        "ensemble_baseline_core_context",
        "ensemble_baseline_core_site_diverse",
    }
    assert report["metrics"]["core_context"]["valid_candidate_fraction"] == 1.0
    assert report["metrics"]["core_context"]["top1_site_recall"] > 0.0
    assert (
        report["metrics"]["core_context"]["top10_site_recall"]
        >= report["metrics"]["core_context"]["top1_site_recall"]
    )
    assert report["target_results"][0]["expected_disconnection_site_key"]
    assert report["target_results"][0]["difficulty"] in {
        "single_site",
        "multi_site",
    }
    assert report["metrics_by_difficulty"]
    assert (tmp_path / "baseline_templates.json.gz").is_file()
    assert (tmp_path / "core_templates.json.gz").is_file()
    assert (tmp_path / "comparison.json").is_file()


def test_operator_benchmark_reports_equivalence_levels(tmp_path) -> None:
    reactions = (
        "CC=CC>>CCCC",
        "CCC=CC>>CCCCC",
        "Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1",
    )
    rows = tuple(
        _row_from_reaction(
            reactions[ordinal % len(reactions)],
            reaction_id=f"operator-{ordinal}",
            reference_id=f"operator-reference-{ordinal}",
        )
        for ordinal in range(18)
    )

    report = run_operator_coverage_benchmark(
        rows,
        tmp_path,
        test_fraction=0.3,
        max_targets=8,
        max_targets_per_operator=2,
        top_k=10,
        max_candidates_to_validate=20,
    )

    assert report["census"]["operator_count"] >= 2
    assert report["census"]["unannotated_observation_count"] > 0
    assert report["split"]["evaluated_unannotated_targets"] > 0
    assert "top10_synthon_recall" in report["metrics"]["data_ladder"]
    assert "top10_operator_recall" in report["metrics"]["data_ladder"]
    assert (tmp_path / "operator_census.json").is_file()
    assert (tmp_path / "operator_library.json.gz").is_file()
    assert (tmp_path / "coverage_comparison.json").is_file()
    document = render_comparison_html(
        report,
        methods=("supported_l1_l2", "data_ladder"),
        top_k=3,
    )
    assert "Operator @25" in document
    assert "correct operator" in document
