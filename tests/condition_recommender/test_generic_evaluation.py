import csv
import json
import sqlite3
import xml.etree.ElementTree as ET
from dataclasses import replace
from pathlib import Path

import pytest
from reactive_taxonomy import (
    REACTION_CORE_PROJECTION_ALGORITHM_VERSION,
    REACTION_CORE_PROJECTION_SCHEMA_VERSION,
    REACTION_SIGNATURE_SCHEMA_VERSION,
    reaction_signature_definition_versions,
)

from condition_recommender.evaluation import (
    compare_generic_baselines,
    evaluate_generic_index,
    grouped_holdout_split,
)
from condition_recommender.core_evaluation import evaluate_reaction_core_index
from condition_recommender.evaluation_features import reaction_scaffold_tokens
from condition_recommender.edit_prototypes import anonymous_edit_prototype
from condition_recommender.calibration import (
    calibrate_generic_ranking,
    load_generic_calibration_rules,
    validate_generic_calibration_rules,
)
from condition_recommender.chemist_review import (
    _write_structure_svg,
    generate_chemist_review_packet,
)
from condition_recommender.chemist_review_adjudication import (
    adjudicate_chemist_review,
    valid_completed_chemist_review,
)
from condition_recommender.generic_indexing import (
    build_generic_index,
    load_generic_index,
    validate_generic_index_artifact,
)
from condition_recommender.generic_index_cli import _iter_records
from condition_recommender.sqlite_indexing import (
    SQLiteLookupMapping,
    SQLiteReactionRows,
    build_sqlite_generic_index,
    load_sqlite_generic_index,
    save_sqlite_generic_index,
)
from condition_recommender.support import (
    evidence_unit,
    load_evidence_support_rules,
    summarize_evidence_support,
)
from condition_recommender.release_validation import (
    build_release_readiness_report,
)


def _signature(index: int) -> dict:
    return {
        "schema_version": REACTION_SIGNATURE_SCHEMA_VERSION,
        "definition_versions": reaction_signature_definition_versions(),
        "signature_id": f"RS3:{index}",
        "exact_signature_key": f"L0:{index}",
        "handle_signature_key": "L1:shared",
        "transformation_signature_key": "L2:shared",
        "bond_edit_signature_key": "L3:shared",
        "environment_signature_key": f"L4:{index % 2}",
        "formed_bond_types": ["C-N:SINGLE"],
        "broken_bond_types": ["B-C:SINGLE"],
        "order_changes": [],
        "partners": [
            {
                "component_index": 0,
                "handle_tokens": ["B(OH)2", "N-H"],
                "anchor_contexts": ["Ar"],
                "role": "transfer_partner",
                "reactivity_profile": {
                    "schema_version": "1.0",
                    "context_kind": "aromatic",
                    "context": {
                        "context_kind": "aromatic",
                        "ring_family": "benzene",
                        "ring_sizes": [6],
                        "ortho_occupancy_count": 0,
                        "ortho_capacity": 2,
                        "ortho_burden_class": "none",
                        "heteroatoms": [],
                    },
                    "steric": {
                        "accessibility_class": "open",
                        "accessibility_score": 0.0,
                    },
                    "electronic": {
                        "activation_axis": "electronic_demand",
                        "activation_class": "balanced",
                        "activation_score": 0.0,
                    },
                    "reactive_center": {},
                    "modifiers": [],
                },
                "nearby_groups": [],
            }
        ],
        "spectator_groups": [],
        "transformation_class": "generic_c_n_coupling",
        "named_family": None,
        "family_confidence": 0.0,
        "topology": {
            "schema_version": "2.0",
            "reaction_scope": "intermolecular",
            "formed_bond_scopes": ["intermolecular"],
            "formed_ring_sizes": [],
            "ring_count_delta": 0,
        },
    }


def _record(index: int, *, canonical_group: str | None = None) -> dict:
    recipe_id = f"RCR1:{index % 2}"
    recipe_core_id = f"RCORE1:{index % 2}"
    return {
        "schema_version": "10.1",
        "converter_definition_version": "generic_conversion.v10.1",
        "admission_tier": "verified",
        "index_eligibility": "eligible",
        "precedent_tier": "trusted",
        "core_eligibility": "trusted_core",
        "core_eligibility_definition_version": "core_eligibility.v1@1.0",
        "chemistry_status": "verified",
        "condition_status": "resolved_complete",
        "condition_stage_status": "single_stage",
        "outcome_status": "usable",
        "reaction_id": f"reaction-{index}",
        "observation_id": f"observation-{index}",
        "canonical_reaction_id": canonical_group or f"CRX1:{index}",
        "reaction_smiles": "C.N>>CN",
        "yield_pct": 50.0 + index,
        "source_dataset": f"dataset-{index % 2}",
        "reference_id": f"REF1:{index}",
        "reference_condition_series_id": f"RCS1:{index}",
        "reaction_signature": _signature(index),
        "resolved_recipe_id": recipe_id,
        "resolved_recipe_core_id": recipe_core_id,
        "resolved_recipe": {
            "recipe_id": recipe_id,
            "recipe_core_id": recipe_core_id,
        },
        "condition_resolution": {"has_uncertainty": False},
    }


def _core(token: str = "shared") -> dict:
    return {
        "schema_version": REACTION_CORE_PROJECTION_SCHEMA_VERSION,
        "algorithm_version": REACTION_CORE_PROJECTION_ALGORITHM_VERSION,
        "core_id": f"RCP2:{token}",
        "exact_core_key": "RCX2:shared",
        "typed_core_key": "RCT2:shared",
        "shape_core_key": "RSH2:shared",
        "center_transition_key": "RCS2:shared",
        "mapping_equivalence_key": f"RME1:{token}",
        "event_count": 1,
        "evidence_status": "verified",
        "quality": {"status": "pass"},
        "warnings": [],
    }


def test_sqlite_index_round_trip_is_deterministic(tmp_path: Path) -> None:
    index = build_generic_index([_record(1), _record(2)])
    first_path = tmp_path / "first.sqlite"
    second_path = tmp_path / "second.sqlite"
    first = save_sqlite_generic_index(index, first_path)
    second = save_sqlite_generic_index(index, second_path)
    loaded = load_sqlite_generic_index(first_path)
    assert first["index_id"] == second["index_id"]
    assert first_path.read_bytes() == second_path.read_bytes()
    assert tuple(loaded.rows) == index.rows
    assert tuple(load_generic_index(first_path).rows) == index.rows
    integrity = validate_generic_index_artifact(first_path)
    assert integrity["valid"]
    assert integrity["row_count"] == 2
    assert integrity["schema_version"] == "1.0"


@pytest.mark.parametrize("mixed_versions", [False, True])
def test_streamed_sqlite_index_matches_in_memory_builder(
    tmp_path: Path, mixed_versions: bool
) -> None:
    records = [_record(2), _record(1)]
    if mixed_versions:
        records[0]["schema_version"] = "10.2"
        records[0]["converter_definition_version"] = "generic_conversion.v10.2"
    expected_index = build_generic_index(records)
    expected_path = tmp_path / "expected.sqlite"
    streamed_path = tmp_path / "streamed.sqlite"
    expected_report = save_sqlite_generic_index(expected_index, expected_path)

    streamed_report = build_sqlite_generic_index(records, streamed_path)
    streamed_index = load_sqlite_generic_index(streamed_path)

    assert streamed_report["index_id"] == expected_report["index_id"]
    assert tuple(streamed_index.rows) == expected_index.rows
    assert (
        streamed_index.record_schema_versions == expected_index.record_schema_versions
    )
    assert (
        streamed_index.converter_definition_versions
        == expected_index.converter_definition_versions
    )
    for field in (
        "reaction_ids",
        "exact",
        "handles",
        "transformations",
        "bond_edits",
        "environments",
        "core_exact",
        "core_typed",
        "core_shapes",
        "core_centers",
        "environment_features",
        "fallback_features",
        "partial_transformations",
        "families",
    ):
        assert dict(getattr(streamed_index, field)) == dict(
            getattr(expected_index, field)
        )
    assert not streamed_path.with_suffix(".sqlite.stage").exists()
    assert not streamed_path.with_suffix(".sqlite.tmp").exists()


def test_generic_index_cli_streams_jsonl_records(tmp_path: Path) -> None:
    source = tmp_path / "records.jsonl"
    source.write_text(
        '{"reaction_id":"one"}\n{"reaction_id":"two"}\n',
        encoding="utf-8",
    )

    assert list(_iter_records(source)) == [
        {"reaction_id": "one"},
        {"reaction_id": "two"},
    ]


def test_loader_rejects_retired_json_runtime_index(tmp_path: Path) -> None:
    path = tmp_path / "generic_index.json.gz"
    path.write_text("{}", encoding="utf-8")

    with pytest.raises(ValueError, match="JSON recommendation indexes are retired"):
        load_generic_index(path)
    with pytest.raises(ValueError, match="supports SQLite only"):
        validate_generic_index_artifact(path)


def test_sqlite_index_round_trip_is_lazy_and_equivalent(tmp_path: Path) -> None:
    index = build_generic_index([_record(1), _record(2)])
    path = tmp_path / "generic_index.sqlite"

    report = save_sqlite_generic_index(index, path)
    loaded = load_sqlite_generic_index(path)

    assert report["row_count"] == 2
    assert isinstance(loaded.rows, SQLiteReactionRows)
    assert isinstance(loaded.exact, SQLiteLookupMapping)
    assert tuple(loaded.rows) == index.rows
    for field in (
        "reaction_ids",
        "exact",
        "handles",
        "transformations",
        "bond_edits",
        "environments",
        "core_exact",
        "core_typed",
        "core_shapes",
        "core_centers",
        "environment_features",
        "fallback_features",
        "partial_transformations",
        "families",
    ):
        assert dict(getattr(loaded, field)) == dict(getattr(index, field))
    assert load_generic_index(path).select((1, 0)) == (
        index.rows[1],
        index.rows[0],
    )
    prototype = anonymous_edit_prototype(index.rows[0].signature)
    assert prototype is not None
    assert loaded.rows.edit_graph_candidate_positions(prototype) == (0, 1)
    assert validate_generic_index_artifact(path)["valid"]


def test_mapping_equivalence_deduplicates_only_unreferenced_support() -> None:
    first = _record(1, canonical_group="CRX1:first-map")
    second = _record(2, canonical_group="CRX1:second-map")
    replicated = _record(3, canonical_group="CRX1:third-map")
    for index, record in enumerate((first, second, replicated), start=1):
        record["reaction_core"] = _core(str(index))
        record["reaction_core"]["mapping_equivalence_key"] = "RME1:shared"
    first["reference_id"] = ""
    second["reference_id"] = ""
    index = build_generic_index([first, second, replicated])

    support = summarize_evidence_support(index.rows)
    units = {evidence_unit(row) for row in index.rows}

    assert load_evidence_support_rules()["definition_id"] == (
        "evidence_support.v1"
    )
    assert support.observation_count == 3
    assert support.mapping_equivalence_count == 1
    assert support.mapping_equivalence_row_count == 3
    assert support.independent_count == 2
    assert support.mapping_deduplicated_independent_count == 1
    assert units == {
        "mapping_equivalence:RME1:shared",
        "reference:REF1:3",
    }


def test_reaction_core_calibration_report_and_blind_review(
    tmp_path: Path,
) -> None:
    records = []
    for index in range(10):
        record = _record(index)
        record["reaction_core"] = _core(str(index))
        records.append(record)
    index_path = tmp_path / "index.sqlite"
    save_sqlite_generic_index(build_generic_index(records), index_path)
    output = tmp_path / "core_calibration"

    report = evaluate_reaction_core_index(
        index_path,
        output,
        test_fraction=0.3,
        seed=11,
        top_k=2,
        minimum_pool_size=1,
    )

    assert report["schema_version"] == "1.0"
    assert report["split"]["leakage_group_count"] == 0
    assert report["metrics"]["core_query_count"] == 3
    assert report["metrics"]["coverage_rate"] == 1.0
    assert report["metrics"]["topk_recipe_recovery_rate"] == 1.0
    assert report["by_retrieval_level"]["reaction_core_exact"][
        "query_count"
    ] == 3
    assert report["by_quality_status"]["pass"]["coverage_rate"] == 1.0
    assert report["mapping_equivalence"]["all_rows"][
        "mapping_equivalence_group_count"
    ] == 10
    assert (output / "reaction_core_calibration_report.json").is_file()
    assert (output / "reaction_core_calibration_report.md").is_file()
    assert (output / "reaction_core_calibration_cases.jsonl").is_file()
    review_path = output / "reaction_core_chemist_review.csv"
    with review_path.open("r", encoding="utf-8-sig", newline="") as handle:
        review_rows = list(csv.DictReader(handle))
    assert len(review_rows) == 3
    assert review_rows[0]["chemist_core_match"] == ""
    assert review_rows[0]["chemist_notes"] == ""


def test_index_rejects_previous_record_contract() -> None:
    record = _record(1)
    record["schema_version"] = "3.4"
    record["converter_definition_version"] = "generic_conversion.v2.4"

    with pytest.raises(ValueError, match="regenerate converted records"):
        build_generic_index([record])


@pytest.mark.parametrize(
    ("field", "value", "message"),
    (
        ("schema_version", "stale", "record schema"),
        (
            "converter_definition_version",
            "generic_conversion.stale",
            "converter version",
        ),
    ),
)
def test_index_rejects_unlisted_record_contracts(
    field: str,
    value: str,
    message: str,
) -> None:
    record = _record(1)
    record[field] = value

    with pytest.raises(ValueError, match=message):
        build_generic_index([record])


def test_index_rejects_stale_converted_records() -> None:
    stale = _record(1)
    stale["reaction_signature"] = {
        **stale["reaction_signature"],
        "schema_version": "1.0",
    }
    with pytest.raises(ValueError, match="regenerate converted records"):
        build_generic_index([stale])


def test_loader_rejects_stale_index_schema(tmp_path: Path) -> None:
    path = tmp_path / "index.sqlite"
    save_sqlite_generic_index(build_generic_index([_record(1)]), path)
    with sqlite3.connect(path) as connection:
        payload = json.loads(
            connection.execute(
                "SELECT payload FROM metadata WHERE singleton = 1"
            ).fetchone()[0]
        )
        payload["schema_version"] = "1.0"
        connection.execute(
            "UPDATE metadata SET payload = ? WHERE singleton = 1",
            (json.dumps(payload, sort_keys=True),),
        )
    with pytest.raises(ValueError, match="rebuild the index"):
        load_sqlite_generic_index(path)


def test_sqlite_index_detects_tampering(tmp_path: Path) -> None:
    path = tmp_path / "index.sqlite"
    save_sqlite_generic_index(build_generic_index([_record(1)]), path)
    with sqlite3.connect(path) as connection:
        connection.execute(
            "UPDATE precedents SET payload = ? WHERE position = 0",
            (b"not-a-compressed-record",),
        )

    integrity = validate_generic_index_artifact(path)

    assert not integrity["valid"]
    assert "precedent_payload_invalid" in integrity["issues"]


def test_grouped_split_keeps_duplicate_reactions_together() -> None:
    index = build_generic_index(
        [
            _record(1, canonical_group="CRX1:duplicate"),
            _record(2, canonical_group="CRX1:duplicate"),
            _record(3),
            _record(4),
        ]
    )
    first = grouped_holdout_split(index.rows, test_fraction=0.5, seed=7)
    second = grouped_holdout_split(index.rows, test_fraction=0.5, seed=7)
    assert first == second
    assert not set(first.train_group_ids).intersection(first.test_group_ids)
    duplicate_locations = {
        "train" if row in first.train_rows else "test"
        for row in index.rows
        if row.canonical_reaction_id == "CRX1:duplicate"
    }
    assert len(duplicate_locations) == 1


def test_evaluation_groups_mapping_equivalence_across_publications() -> None:
    from condition_recommender.evaluation import _leakage_summary

    records = [_record(i) for i in range(4)]
    for i, record in enumerate(records):
        record["reaction_core"] = _core("same" if i < 2 else str(i))
    index = build_generic_index(records)
    split = grouped_holdout_split(index.rows, seed=7, test_fraction=0.5)
    assert (index.rows[0] in split.train_rows) == (index.rows[1] in split.train_rows)
    assert _leakage_summary(split)["mapping_equivalence_overlap_count"] == 0


def test_query_cap_does_not_put_unscored_test_rows_into_training(tmp_path: Path) -> None:
    path = tmp_path / "index.sqlite"
    save_sqlite_generic_index(build_generic_index([_record(i) for i in range(20)]), path)
    reports = []
    ids = []
    for number in range(2):
        out = tmp_path / str(number)
        progress = []
        reports.append(evaluate_generic_index(
            path, out, test_fraction=0.5, seed=7, max_queries=3,
            progress_callback=lambda count, total: progress.append((count, total)),
        ))
        ids.append([json.loads(line)["observation_id"] for line in
                    (out / "evaluation_cases.jsonl").read_text().splitlines()])
        assert progress == [(1, 3), (2, 3), (3, 3)]
    assert ids[0] == ids[1]
    assert reports[0]["split"]["train_record_count"] == 10
    assert reports[0]["split"]["test_record_count"] == 10
    assert reports[0]["split"]["unscored_test_record_count"] == 7
    assert reports[0]["metrics"]["query_count"] == 3


def test_frozen_panel_excludes_prior_evidence_and_cannot_be_overwritten(tmp_path: Path) -> None:
    from condition_recommender.evaluation_panel import freeze_evaluation_panel

    source, prior = tmp_path / "source.sqlite", tmp_path / "prior.sqlite"
    save_sqlite_generic_index(build_generic_index([_record(i) for i in range(12)]), source)
    save_sqlite_generic_index(build_generic_index([_record(0), _record(1)]), prior)
    output = tmp_path / "frozen"
    manifest = freeze_evaluation_panel(
        source, output, size=8, seed=4, exclusion_paths=(prior,),
        max_queries=2, split_modes=("grouped_random",),
    )
    rows = load_generic_index(output / "frozen_panel.sqlite").rows
    assert not {row.observation_id for row in rows} & {"observation-0", "observation-1"}
    split = manifest["splits"]["grouped_random"]
    assert not set(split["train_ids"]) & set(split["test_ids"])
    assert set(split["query_ids"]) <= set(split["test_ids"])
    assert manifest["panel_sha256"] and manifest["code_definition_sha256"]
    options = {"test_fraction": 0.2, "seed": 4, "max_queries": 2, "top_k": 5, "minimum_pool_size": 2,
               "frozen_panel_manifest": output / "frozen_panel_manifest.json"}
    full_report = evaluate_generic_index(output / "frozen_panel.sqlite", tmp_path / "shared", **options)
    explicit_baseline = evaluate_generic_index(output / "frozen_panel.sqlite", tmp_path / "baseline",
                                              experimental_shared_core=False, **options)
    assert full_report["evaluation_identity"]["engine"] == "shared_core"
    assert explicit_baseline["evaluation_identity"]["engine"] == "baseline"
    assert full_report["frozen_panel"] == explicit_baseline["frozen_panel"]
    with pytest.raises(ValueError, match="frozen panel"):
        evaluate_generic_index(output / "frozen_panel.sqlite", tmp_path / "wrong",
                               **{**options, "top_k": 4})
    with pytest.raises(FileExistsError, match="overwrite"):
        freeze_evaluation_panel(source, output, size=8, seed=4)


def test_grouped_split_keeps_publication_references_together() -> None:
    records = [_record(index) for index in range(1, 5)]
    records[0]["reference_id"] = "REF1:shared"
    records[1]["reference_id"] = "REF1:shared"
    index = build_generic_index(records)

    split = grouped_holdout_split(index.rows, test_fraction=0.5, seed=7)
    locations = {
        "train" if row in split.train_rows else "test"
        for row in index.rows
        if row.reference_id == "REF1:shared"
    }

    assert len(locations) == 1


def test_grouped_evaluation_writes_leakage_safe_metrics(tmp_path: Path) -> None:
    index_path = tmp_path / "index.sqlite"
    output = tmp_path / "evaluation"
    save_sqlite_generic_index(
        build_generic_index([_record(index) for index in range(10)]),
        index_path,
    )
    report = evaluate_generic_index(
        index_path,
        output,
        test_fraction=0.3,
        seed=11,
        top_k=2,
        minimum_pool_size=1,
        experimental_shared_core=False,
    )
    assert report["split"]["leakage_group_count"] == 0
    assert report["split"]["reference_overlap_count"] == 0
    assert report["split"]["canonical_reaction_overlap_count"] == 0
    assert report["split"]["test_group_count"] == 3
    assert report["metrics"]["query_count"] == 3
    assert report["metrics"]["coverage_rate"] == 1.0
    assert report["metrics"]["hard_incompatible_recommendation_count"] == 0
    assert report["schema_version"] == "1.7"
    assert report["definition_versions"] == {
        "compatibility": "1.3",
        "retrieval": "1.9",
        "similarity": "1.0",
        "ranking": "1.4",
        "evidence_support": "1.2",
    }
    assert (output / "evaluation_report.json").is_file()
    cases = [
        json.loads(line)
        for line in (output / "evaluation_cases.jsonl").read_text().splitlines()
    ]
    assert len(cases) == 3
    assert cases[0]["top_recommendation_score_trace"] is not None
    assert report["metrics"]["explanation_complete_rate"] == 1.0
    assert "generic_c_n_coupling" in report["by_transformation_class"]


def test_shared_core_evaluation_indexes_only_training_records(tmp_path: Path) -> None:
    from condition_recommender.shared_core_index import load_shared_core_index

    index_path = tmp_path / "index.sqlite"
    index = build_generic_index([_record(index) for index in range(10)])
    save_sqlite_generic_index(index, index_path)
    split = grouped_holdout_split(index.rows, test_fraction=0.3, seed=11)
    output = tmp_path / "evaluation"
    report = evaluate_generic_index(
        index_path, output, test_fraction=0.3, seed=11,
    )
    train = load_generic_index(output / "train_index.sqlite")
    load_shared_core_index(output / "train_index.shared_core.sqlite", train)
    train_ids = {row.observation_id for row in train.rows}
    assert train_ids == {row.observation_id for row in split.train_rows}
    assert train_ids.isdisjoint(row.observation_id for row in split.test_rows)
    assert report["parameters"]["experimental_shared_core"] is True
    assert report["shared_core_manifest"]["row_count"] == len(split.train_rows)
    assert report["split"]["leakage_group_count"] == 0


def test_scaffold_disjoint_split_has_no_reactive_scaffold_overlap() -> None:
    reactions = (
        "Brc1ccccc1.N>>Nc1ccccc1",
        "BrC1CCCCC1.N>>NC1CCCCC1",
        "Brc1cccc2ccccc12.N>>Nc1cccc2ccccc12",
        "BrC1CCCC1.N>>NC1CCCC1",
    )
    records = []
    for index, reaction_smiles in enumerate(reactions, start=1):
        record = _record(index)
        record["reaction_smiles"] = reaction_smiles
        records.append(record)
    split = grouped_holdout_split(
        build_generic_index(records).rows,
        test_fraction=0.5,
        seed=7,
        split_mode="scaffold_disjoint",
    )

    train_tokens = {token for row in split.train_rows for token in row.scaffold_tokens}
    test_tokens = {token for row in split.test_rows for token in row.scaffold_tokens}
    assert split.split_mode == "scaffold_disjoint"
    assert not train_tokens.intersection(test_tokens)


def test_murcko_scaffold_clears_orphaned_double_bond_stereo() -> None:
    reaction = (
        "Ic1ccccc1."
        "CCCC/C=C/C(=C(/C=C\\c1ccccc1)[Si](C)(C)O)c1ccccc1"
        ">>CCCC/C=C/C(=C(/C=C\\c1ccccc1)c1ccccc1)c1ccccc1"
    )

    tokens = reaction_scaffold_tokens(
        reaction,
        {"partners": [{"component_index": 1}]},
    )

    assert tokens
    assert all(token.startswith("BM:") for token in tokens)


def test_forward_time_split_uses_latest_publication_groups() -> None:
    records = []
    for index, year in enumerate((2001, 2005, 2010, 2020), start=1):
        record = _record(index)
        record["reference_identity"] = {"publication_year": year}
        records.append(record)
    split = grouped_holdout_split(
        build_generic_index(records).rows,
        test_fraction=0.5,
        split_mode="forward_time",
    )

    train_years = {row.publication_year for row in split.train_rows}
    test_years = {row.publication_year for row in split.test_rows}
    assert split.split_mode == "forward_time"
    assert max(train_years) <= min(test_years)
    assert split.cutoff_year == min(test_years)


def test_source_disjoint_split_has_no_dataset_overlap() -> None:
    index = build_generic_index([_record(index) for index in range(8)])
    split = grouped_holdout_split(
        index.rows,
        test_fraction=0.5,
        seed=7,
        split_mode="source_disjoint",
    )

    assert not {row.source_dataset for row in split.train_rows}.intersection(
        row.source_dataset for row in split.test_rows
    )


def test_grouped_split_validates_inputs() -> None:
    one_group = build_generic_index([_record(1)]).rows
    with pytest.raises(ValueError, match="two canonical"):
        grouped_holdout_split(one_group)
    with pytest.raises(ValueError, match="between zero and one"):
        grouped_holdout_split(one_group, test_fraction=1.0)


def test_baseline_comparison_uses_one_split_and_writes_report(
    tmp_path: Path,
) -> None:
    index_path = tmp_path / "index.sqlite"
    output = tmp_path / "baselines"
    save_sqlite_generic_index(
        build_generic_index([_record(index) for index in range(10)]),
        index_path,
    )

    comparison = compare_generic_baselines(
        index_path,
        output,
        test_fraction=0.3,
        seed=11,
        top_k=2,
        minimum_pool_size=1,
    )

    assert set(comparison["strategies"]) == {
        "family_only",
        "generic_only",
        "hybrid",
        "transformation_prior",
        "legacy_pilot",
    }
    assert comparison["strategies"]["family_only"]["coverage_rate"] == 0.0
    assert comparison["strategies"]["generic_only"]["coverage_rate"] == 1.0
    assert (
        comparison["split"]
        == json.loads((output / "hybrid" / "evaluation_report.json").read_text())[
            "split"
        ]
    )
    assert (output / "baseline_comparison.json").is_file()
    assert (output / "baseline_comparison.md").is_file()


def test_calibration_cannot_promote_same_or_unmeasured_validation_index(
    tmp_path: Path,
) -> None:
    development_path = tmp_path / "development.sqlite"
    validation_path = tmp_path / "validation.sqlite"
    output = tmp_path / "calibration"
    records = [_record(index) for index in range(30)]
    save_sqlite_generic_index(build_generic_index(records), development_path)
    save_sqlite_generic_index(build_generic_index(records), validation_path)

    report = calibrate_generic_ranking(
        development_path,
        validation_path,
        output,
    )

    assert not report["promoted"]
    assert report["promotion_reasons"]
    assert (output / "calibration_report.json").is_file()
    assert not (output / "recommended_ranking_definition.json").exists()


def test_calibration_definition_rejects_stale_schema() -> None:
    rules = {**load_generic_calibration_rules(), "schema_version": "stale"}

    with pytest.raises(ValueError, match="calibration schema"):
        validate_generic_calibration_rules(rules)


def _drawn_bond_strokes(side: ET.Element) -> int:
    return sum(node.get("class", "").startswith("bond-") for node in side.iter())


def test_chemist_review_packet_randomizes_candidates_and_separates_key(
    tmp_path: Path,
) -> None:
    index_path = tmp_path / "index.sqlite"
    records = [_record(index) for index in range(12)]
    for record in records[8:]:
        record["reaction_signature"] = {
            **record["reaction_signature"],
            "bond_edit_signature_key": "L3:alternate",
        }
    save_sqlite_generic_index(build_generic_index(records), index_path)
    output = tmp_path / "review"

    report = generate_chemist_review_packet(
        index_path,
        output,
        max_cases=4,
        seed=17,
        top_k=1,
        minimum_pool_size=1,
    )

    assert report["case_count"] == 2
    assert report["negative_control_count"] >= 1
    assert (output / "review_packet.jsonl").is_file()
    assert (output / "review_packet.html").is_file()
    assert (output / "answer_key.jsonl").is_file()
    assert (output / "review_form.csv").is_file()
    assert len(tuple((output / "structures").glob("*.svg"))) == 2
    packet_text = (output / "review_packet.jsonl").read_text()
    assert "negative_control" not in packet_text
    assert "Control candidate" not in packet_text
    assert "matching_chemistry" not in packet_text and "model_rank" not in packet_text
    assert "precedent_reaction_ids" not in packet_text and "Assess compatibility" not in packet_text
    assert report["evaluation_identity"]["engine"] == "shared_core"
    assert "negative_control" in (output / "answer_key.jsonl").read_text()

    review_html = (output / "review_packet.html").read_text(encoding="utf-8")
    assert 'alt="Reactants on the left and recorded products on the right"' in review_html
    for line in packet_text.splitlines():
        case = json.loads(line)
        assert f'src="{case["structure_svg"]}"' in review_html
        drawing = ET.parse(output / case["structure_svg"])
        reactants = drawing.find(".//*[@id='reactants']")
        products = drawing.find(".//*[@id='products']")
        assert reactants is not None and products is not None
        # C.N has no bonds. The CN target must have a drawn bond of its own.
        assert _drawn_bond_strokes(reactants) == 0
        assert _drawn_bond_strokes(products) > 0


def test_review_draws_every_recorded_product_and_omits_the_agent_field(tmp_path: Path) -> None:
    row = build_generic_index([_record(0)]).rows[0]

    def draw(reaction_smiles: str, filename: str) -> ET.ElementTree:
        path = tmp_path / filename
        assert _write_structure_svg(replace(row, reaction_smiles=reaction_smiles), path)
        return ET.parse(path)

    # The ester hydrolysis produces both ethanol and acetic acid. Changing the
    # agent field should have no effect on either side of the drawing.
    with_agent = draw("CCOC(=O)C.O>CO>CCO.CC(=O)O", "both.svg")
    without_agent = draw("CCOC(=O)C.O>>CCO.CC(=O)O", "no-agent.svg")
    for side in ("reactants", "products"):
        with_side = with_agent.find(f".//*[@id='{side}']")
        without_side = without_agent.find(f".//*[@id='{side}']")
        assert with_side is not None and without_side is not None
        assert ET.tostring(with_side) == ET.tostring(without_side)

    both_products = with_agent.find(".//*[@id='products']")
    assert both_products is not None
    individual_strokes = []
    for product in ("CCO", "CC(=O)O"):
        single = draw(f"CCOC(=O)C.O>>{product}", "single.svg")
        single_product = single.find(".//*[@id='products']")
        assert single_product is not None
        individual_strokes.append(_drawn_bond_strokes(single_product))
    assert all(individual_strokes)
    assert _drawn_bond_strokes(both_products) == sum(individual_strokes)


@pytest.mark.parametrize("observed_side", ["reactant", "product"])
def test_review_highlights_only_the_side_named_by_an_edit(tmp_path: Path, observed_side: str) -> None:
    row = build_generic_index([_record(0)]).rows[0]
    atom = {"side": observed_side, "component_index": 0, "atom_index": 1}
    signature = {**row.signature, "edits": [{"atom_1": atom}]}
    row = replace(row, reaction_smiles="CCO>>CC=O", signature=signature)
    path = tmp_path / "reaction.svg"
    assert _write_structure_svg(row, path)
    drawing = ET.parse(path)
    for side in ("reactant", "product"):
        panel = drawing.find(f".//*[@id='{side}s']")
        assert panel is not None
        highlight = panel.find(".//{http://www.w3.org/2000/svg}ellipse[@class='atom-1']")
        assert (highlight is not None) == (side == observed_side)


@pytest.mark.parametrize("smiles", ["CC>>", ">>CC", "CC>>CC.invalid", "CC>>bad"])
def test_review_withholds_incomplete_structure_drawing(tmp_path: Path, smiles: str) -> None:
    row = replace(build_generic_index([_record(0)]).rows[0], reaction_smiles=smiles)
    drawing_path = tmp_path / "reaction.svg"
    assert not _write_structure_svg(row, drawing_path)
    assert not drawing_path.exists()


def test_completed_chemist_review_is_unblinded_with_bound_provenance(
    tmp_path: Path,
) -> None:
    index_path = tmp_path / "index.sqlite"
    records = [_record(index) for index in range(12)]
    for record in records[8:]:
        record["reaction_signature"] = {
            **record["reaction_signature"],
            "bond_edit_signature_key": "L3:alternate",
        }
    save_sqlite_generic_index(build_generic_index(records), index_path)
    review_dir = tmp_path / "review"
    generate_chemist_review_packet(
        index_path,
        review_dir,
        max_cases=4,
        top_k=1,
        minimum_pool_size=1,
    )
    form_path = review_dir / "review_form.csv"
    with form_path.open("r", encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
        fieldnames = tuple(rows[0])
    for row in rows:
        row["chemist_decision"] = "incompatible"
        row["chemist_confidence"] = "high"
    with form_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    summary = adjudicate_chemist_review(
        review_dir,
        review_dir / "review_summary.json",
        reviewer_name="Independent Chemist",
        independent_reviewer=True,
        reviewer_signoff=True,
    )

    assert summary["completed"]
    assert not valid_completed_chemist_review(summary)  # Development exercise with every option rejected.
    assert summary["purpose"] == "development" and summary["evaluation_identity"]
    assert summary["metrics"]["candidate_count"] == len(rows)
    assert summary["metrics"]["negative_control_rejection_rate"] == 1.0
    assert len(summary["provenance"]["review_form_sha256"]) == 64
    with pytest.raises(FileExistsError, match="chemist has started"):
        generate_chemist_review_packet(index_path, review_dir)
    packet = review_dir / "review_packet.jsonl"
    packet.write_text(packet.read_text() + "\n", encoding="utf-8")
    with pytest.raises(ValueError, match="generation manifest"):
        adjudicate_chemist_review(review_dir, review_dir / "summary.json", reviewer_name="Example",
                                  independent_reviewer=True, reviewer_signoff=True)


def test_chemist_review_does_not_unblind_an_incomplete_form(
    tmp_path: Path,
) -> None:
    review_dir = tmp_path / "review"
    review_dir.mkdir()
    (review_dir / "review_form.csv").write_text(
        "case_id,candidate_id,chemist_decision\nCASE-1,CAND-1,\n",
        encoding="utf-8",
    )
    (review_dir / "answer_key.jsonl").write_text(
        "not valid JSON\n",
        encoding="utf-8",
    )
    (review_dir / "review_packet.jsonl").write_text("{}\n", encoding="utf-8")
    (review_dir / "review_packet.html").write_text("<html></html>", encoding="utf-8")
    (review_dir / "review_report.json").write_text(
        '{"candidate_count": 1}\n',
        encoding="utf-8",
    )

    with pytest.raises(ValueError, match="complete before unblinding"):
        adjudicate_chemist_review(
            review_dir,
            review_dir / "summary.json",
            reviewer_name="Independent Chemist",
            independent_reviewer=True,
            reviewer_signoff=True,
        )


def test_chemist_review_summary_requires_independent_signed_provenance() -> None:
    assert not valid_completed_chemist_review(
        {
            "schema_version": "1.0",
            "artifact_type": "generic_chemist_review_summary",
            "completed": True,
            "reviewer": {
                "name": "Reviewer",
                "independent": False,
                "signed_off": True,
            },
            "unresolved_systematic_defect_count": 0,
            "provenance": {},
        }
    )


def test_release_report_keeps_human_review_as_a_separate_gate(
    tmp_path: Path,
) -> None:
    conversion = {
        "failed_shard_count": 0,
        "input_row_count": 10,
        "output_row_count": 10,
        "integrity": {"valid": True},
        "index_eligibility_counts": {"ineligible": 2, "review_only": 3},
    }
    index = {
        "valid": True,
        "transformation_class_counts": {"generic": 5},
    }
    evaluation = {
        "split": {
            "reference_overlap_count": 0,
            "canonical_reaction_overlap_count": 0,
            "scaffold_overlap_count": 0,
        },
        "metrics": {
            "query_count": 2,
            "hard_incompatible_recommendation_count": 0,
        },
        "definition_versions": {"ranking": "1.0"},
    }
    calibration = {"promoted": True}
    values = {
        "conversion": conversion,
        "index": index,
        "grouped": evaluation,
        "scaffold": evaluation,
        "untouched": evaluation,
        "calibration": calibration,
    }
    paths = {}
    for name, value in values.items():
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(value), encoding="utf-8")
        paths[name] = path

    report = build_release_readiness_report(
        paths["conversion"],
        paths["index"],
        paths["grouped"],
        paths["scaffold"],
        paths["untouched"],
        paths["calibration"],
        tmp_path / "release.json",
    )

    assert not report["machine_release_ready"]
    assert not report["gates"]["frozen_quality_limits_met"]
    assert not report["gates"]["current_shared_engine_and_definitions"]
    assert not report["production_release_ready"]
    assert not report["human_review"]["summary_supplied"]
