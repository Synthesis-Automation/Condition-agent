import csv
import gzip
import json
from pathlib import Path

import pytest

from condition_registry import CONDITION_RECIPE_COMPONENT_BUCKETS
from condition_recommender.ingestion import (
    INTERMEDIATE_OBSERVATION_SCHEMA_VERSION,
    detect_adapter,
    preprocess_file,
    preprocess_files,
)
from condition_recommender.conversion.generic import convert_record
from condition_recommender.conversion.engine import convert_datasets
from condition_recommender.conversion.input_schema import iter_conversion_records
from condition_recommender.models import IndexEligibility


def _write_csv(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _read_records(path: str | Path) -> list[dict]:
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return [json.loads(line) for line in handle]


def _literature_row() -> dict[str, str]:
    return {
        "reaction_id": "lit-1",
        "duplicate_reaction_ids": "lit-1, lit-1-copy",
        "source_files": "example.rdf",
        "reaction_type": "Suzuki source label",
        "yield_pct": "81.5",
        "temperature_c": "80",
        "time_h": "2",
        "reactant_smiles": "Brc1ccccc1.OB(O)c1ccccc1",
        "product_smiles": "c1ccc(-c2ccccc2)cc1",
        "reaction_smiles": "Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1",
        "title": "Example coupling",
        "authors": "A. Chemist; B. Chemist",
        "citation": "Example Journal (2024), 1, 1-2",
        "reference": "Example Journal (2024), 1, 1-2",
        "reactant_cas": "",
        "product_cas": "",
        "reagent_cas": "584-08-7",
        "catalyst_cas": "14221-01-3",
        "solvent_cas": "108-88-3",
        "reactant_amd": "",
        "product_amd": "",
        "reagent_amd": "base grade",
        "catalyst_amd": "supported",
        "solvent_amd": "",
        "experimental_procedure": "Stirred at 80 C for 2 h.",
        "stages": "1",
        "steps": "1",
        "product_yield_1": "81.5",
        "product_yield_2": "",
        "product_yield_3": "",
        "product_yield_4": "",
        "product_yield_5": "",
        "product_yield_6": "",
        "product_yield_7": "",
        "product_yields_json": json.dumps({"1": 81.5}),
        "reactants_json": json.dumps(
            [
                {"index": 1, "cas_rn": "", "smiles": "Brc1ccccc1"},
                {"index": 2, "cas_rn": "", "smiles": "OB(O)c1ccccc1"},
            ]
        ),
        "products_json": json.dumps(
            [
                {
                    "index": 1,
                    "cas_rn": "",
                    "yield_pct": "81.5",
                    "smiles": "c1ccc(-c2ccccc2)cc1",
                }
            ]
        ),
        "reagents_json": json.dumps(
            [{"index": 1, "cas_rn": "584-08-7", "amd": "base grade"}]
        ),
        "catalysts_json": json.dumps(
            [{"index": 1, "cas_rn": "14221-01-3", "amd": "supported"}]
        ),
        "solvents_json": json.dumps([{"index": 1, "cas_rn": "108-88-3"}]),
        "notes": "source note",
        "structure_warnings": "",
    }


def _hitea_row() -> dict[str, str]:
    return {
        "Dataset entry number": "15408",
        "ReactionClass": "Pd coupling",
        "SCREEN_ID": "SCRN_11",
        "NOTEBOOK_ID": "NB-1",
        "REACTION_ID": "RXN-1",
        "KeyWord_STD": "SUZUKI",
        "ReactionGroup": "Metal Mediated",
        "RXN_SMILES": "[CH3:1][Br:2]>>[CH3:1][OH:2]",
        "PCAT_CMPD_ID": "P-1",
        "PRODUCT_STRUCTURE": "CO",
        "Product_Yield_PCT_Area_UV": "20",
        "Product_UV_Analysis_Wavelength_nm": "280",
        "Product_Yield_Mass_Ion_Count": "547137.877",
        "Product_Selectivity": "18.2",
        "Solvent_1_Name": "MeCN",
        "Reaction_T": "25",
        "Reaction_Time_hrs": "18",
        "Catalyst_1_eq": "0.0625",
        "Catalyst_1_ID[1]": "MFCD00012453",
        "catalyst_1_ID_1_SMILES": "CC(=O)[O-].[Pd+2]",
        "Catalyst_1_ID[2]": "",
        "catalyst_1_ID_2_SMILES": "",
        "Catalyst_1_Short_Hand": "Pd catalyst",
        "Catalyst_2_eq": "",
        "Catalyst_2_ID[1]": "",
        "catalyst_2_ID_1_SMILES": "",
        "Catalyst_2_ID[2]": "",
        "catalyst_2_ID_2_SMILES": "",
        "Catalyst_2_Short_Hand": "",
        "Reactant_1_eq": "1",
        "Reactant_1_ID": "MFCD1",
        "Reactant_1_SMILES": "CBr",
        "Reactant_2_eq": "",
        "Reactant_2_ID": "",
        "reactant_2_SMILES": "",
        "Reactant_3_eq": "",
        "Reactant_3_ID": "",
        "reactant_3_SMILES": "",
        "Reagent_1_eq": "3",
        "Reagent_1_ID": "MFCD00006493",
        "Reagent_1_Short_Hand": "Base",
        "Reagent_2_eq": "",
        "Reagent_2_ID": "",
        "Reagent_2_Short_Hand": "",
        "yie_react": "",
    }


def _weak_row(*, fg_a: str = "ArH", fg_b: str = "ArBr") -> dict[str, str]:
    return {
        "yield%": "48.01",
        "Base": "K2CO3",
        "Catalyst": "XantPhos Pd(allyl)Cl",
        "Solvent": "DMAc",
        "Ligand": "XantPhos",
        "Additive": "KOPiv",
        "Coupling Reagent": "",
        "Secondary Solvent": "water",
        "Tertiary Solvent": "",
        "Reaction Type": "CH-Activation",
        "FG A": fg_a,
        "FG B": fg_b,
        "z-Score": "0.42",
        "conditions": "17 h at 25 °C",
    }


def _uspto_row() -> dict[str, str]:
    return {
        "source": "US20090239848A1",
        "canonical_rxn": "CBr.CN>>CNC",
        "catalyst1": "[Pd]",
        "solvent1": "CO",
        "solvent2": "",
        "reagent1": "N",
        "reagent2": "[Na+].[OH-]",
        "remapped_rxn": (
            "[CH3:1][Br:2].[NH2:3][CH3:4].[Pd]>>"
            "[CH3:1][NH:3][CH3:4]"
        ),
        "confidence": "0.91",
    }


def test_literature_preprocessing_is_source_faithful(tmp_path: Path) -> None:
    source = tmp_path / "literature.csv"
    output = tmp_path / "intermediate"
    _write_csv(source, [_literature_row()])

    report = preprocess_file(source, output)
    record = _read_records(report["output_path"])[0]

    assert report["adapter_id"] == "literature_csv.v2"
    assert report["adapter_version"] == "2.0"
    assert report["input_row_count"] == report["output_row_count"] == 1
    assert record["schema_version"] == INTERMEDIATE_OBSERVATION_SCHEMA_VERSION
    assert record["observation_kind"] == "structure_backed"
    assert record["reaction"]["supplied_mapping_status"] == "not_supplied"
    assert record["reaction"]["source_reaction_type"] == "Suzuki source label"
    assert record["reaction"]["source_labels"]["title"] == "Example coupling"
    assert len(record["reaction"]["source_labels"]["reactants"]) == 2
    assert record["source"]["reference"].startswith("Example Journal")
    assert record["source"]["source_groups"]["source_files"] == "example.rdf"
    assert {
        item["source_role_hint"] for item in record["conditions"]["components"]
    } == {
        "catalyst",
        "reagent",
        "solvent",
    }
    assert record["conditions"]["stages"][0]["temperature_c"] == 80.0
    catalyst = next(
        item
        for item in record["conditions"]["components"]
        if item["source_role_hint"] == "catalyst"
    )
    assert catalyst["source_slot"] == "catalysts_json"
    assert catalyst["provenance"]["additional_material_description"] == [
        "supported"
    ]
    assert record["outcomes"][1]["source_field"] == "product_yields_json[1]"
    assert record["outcomes"][1]["metadata"]["product_smiles"].startswith("c1ccc")
    assert record["raw_fields"]["notes"] == "source note"


def test_literature_preprocessing_flags_structured_scalar_conflicts(
    tmp_path: Path,
) -> None:
    source = tmp_path / "literature.csv"
    output = tmp_path / "intermediate"
    row = _literature_row()
    row["reagent_cas"] = "497-19-8"
    _write_csv(source, [row])

    report = preprocess_file(source, output)
    record = _read_records(report["output_path"])[0]

    assert record["ingestion_status"] == "review"
    assert (
        "CONFLICTING_STRUCTURED_FIELD:reagents_json:reagent_cas"
        in record["warnings"]
    )
    reagent = next(
        item
        for item in record["conditions"]["components"]
        if item["source_role_hint"] == "reagent"
    )
    assert reagent["identifiers"][0]["value"] == "584-08-7"


def test_hitea_preprocessing_groups_identifiers_and_preserves_outcome_basis(
    tmp_path: Path,
) -> None:
    source = tmp_path / "hitea.csv"
    output = tmp_path / "intermediate"
    _write_csv(source, [_hitea_row()])

    report = preprocess_file(source, output)
    record = _read_records(report["output_path"])[0]

    assert report["adapter_id"] == "hitea_approved_csv.v1"
    assert record["reaction"]["supplied_mapping_status"] == "supplied_unvalidated"
    assert record["source"]["source_groups"]["screen_id"] == "SCRN_11"
    catalyst = next(
        item
        for item in record["conditions"]["components"]
        if item["component_key"] == "catalyst_1_component_1"
    )
    assert {item["identifier_type"] for item in catalyst["identifiers"]} == {
        "mfcd",
        "smiles",
    }
    group = record["conditions"]["component_groups"][0]
    assert group["display_name"] == "Pd catalyst"
    assert group["amount"]["value"] == 0.0625
    assert record["outcomes"][0]["outcome_type"] == "uv_area_yield_pct"
    assert record["outcomes"][0]["metadata"]["wavelength_nm"] == 280.0


def test_uspto_preprocessing_prefers_mapped_reaction_and_preserves_conditions(
    tmp_path: Path,
) -> None:
    source = tmp_path / "USPTO_condition_reactions_cleaned.csv"
    output = tmp_path / "intermediate"
    _write_csv(source, [_uspto_row()])

    assert detect_adapter(source).adapter_id == "uspto_condition_csv.v1"
    report = preprocess_file(source, output)
    record = _read_records(report["output_path"])[0]

    assert report["adapter_id"] == "uspto_condition_csv.v1"
    assert record["ingestion_status"] == "accepted"
    assert record["reaction"]["reaction_smiles"].startswith("[CH3:1][Br:2]")
    assert record["reaction"]["supplied_mapping_status"] == "supplied_unvalidated"
    assert (
        record["reaction"]["source_labels"]["reaction_smiles_source_field"]
        == "remapped_rxn"
    )
    assert record["reaction"]["source_labels"]["mapping_confidence"] == 0.91
    assert record["source"]["reference"] == "US20090239848A1"
    assert record["source"]["source_groups"]["patent_id"] == "US20090239848A1"
    assert [
        (item["source_slot"], item["source_role_hint"])
        for item in record["conditions"]["components"]
    ] == [
        ("catalyst1", "catalyst"),
        ("solvent1", "solvent"),
        ("reagent1", "reagent"),
        ("reagent2", "reagent"),
    ]
    assert all(
        item["identifiers"][0]["identifier_type"] == "smiles"
        for item in record["conditions"]["components"]
    )

    raw_record = next(iter_conversion_records(report["output_path"]))
    converted = convert_record(raw_record)
    assert converted.reaction_signature is not None
    assert converted.evidence_quality == "validated_atom_mapping"


def test_uspto_smiles_conditions_resolve_to_names_and_cas(
    tmp_path: Path,
) -> None:
    source = tmp_path / "USPTO_condition_reactions_cleaned.csv"
    output = tmp_path / "intermediate"
    row = _uspto_row()
    row.update(
        {
            "catalyst1": "",
            "solvent1": "OCC",
            "solvent2": "Cc1ccccc1",
            "reagent1": "CCN(CC)CC",
            "reagent2": "",
        }
    )
    _write_csv(source, [row])

    report = preprocess_file(source, output)
    raw_record = next(iter_conversion_records(report["output_path"]))
    converted = convert_record(raw_record)
    components = {
        component["raw_identifier"]: component
        for bucket in CONDITION_RECIPE_COMPONENT_BUCKETS
        for component in converted.resolved_recipe[bucket]
    }

    assert {
        item.identifier_type for item in raw_record.condition_component_inputs
    } == {"smiles"}
    assert components["OCC"]["identity_status"] == "resolved"
    assert components["OCC"]["canonical_name"] == "Ethanol"
    assert components["OCC"]["cas"] == "64-17-5"
    assert components["Cc1ccccc1"]["identity_status"] == "resolved"
    assert components["Cc1ccccc1"]["canonical_name"] == "Toluene"
    assert components["Cc1ccccc1"]["cas"] == "108-88-3"
    assert components["CCN(CC)CC"]["identity_status"] == "resolved"
    assert components["CCN(CC)CC"]["canonical_name"] == "Triethylamine"
    assert components["CCN(CC)CC"]["cas"] == "121-44-8"


def test_uspto_preprocessing_falls_back_when_remapped_reaction_is_unusable(
    tmp_path: Path,
) -> None:
    source = tmp_path / "uspto.csv"
    output = tmp_path / "intermediate"
    row = _uspto_row()
    row["remapped_rxn"] = "CBr.CN>>CNC"
    _write_csv(source, [row])

    report = preprocess_file(source, output)
    record = _read_records(report["output_path"])[0]

    assert record["reaction"]["reaction_smiles"] == row["canonical_rxn"]
    assert record["reaction"]["supplied_mapping_status"] == "not_supplied"
    assert (
        record["reaction"]["source_labels"]["reaction_smiles_source_field"]
        == "canonical_rxn"
    )
    assert "REMAPPED_REACTION_HAS_NO_ATOM_MAPS" in record["warnings"]
    assert "CANONICAL_REACTION_SMILES_FALLBACK" in record["warnings"]


def test_weak_label_preprocessing_retains_formerly_filtered_rows(
    tmp_path: Path,
) -> None:
    source = tmp_path / "weak.csv"
    output = tmp_path / "intermediate"
    _write_csv(source, [_weak_row(fg_a="ArH", fg_b="ArH")])

    report = preprocess_file(source, output)
    record = _read_records(report["output_path"])[0]

    assert report["adapter_id"] == "weak_label_v2_1.v1"
    assert report["output_row_count"] == 1
    assert record["observation_kind"] == "label_only"
    assert record["reaction"]["reaction_smiles"] is None
    assert not record["reaction"]["structure_available"]
    assert "WEAK_LABEL_IDENTICAL_SITE_LABELS" in record["warnings"]
    assert record["conditions"]["stages"][0]["time_h"] == 17.0
    assert record["conditions"]["stages"][0]["temperature_c"] == 25.0
    assert record["outcomes"][1]["outcome_type"] == "source_z_score"


def test_preprocessing_cache_is_checksum_and_adapter_bound(tmp_path: Path) -> None:
    source = tmp_path / "literature.csv"
    output = tmp_path / "intermediate"
    _write_csv(source, [_literature_row()])

    first = preprocess_file(source, output)
    first_bytes = Path(first["output_path"]).read_bytes()
    reused = preprocess_file(source, output)

    assert not first["reused"]
    assert reused["reused"]
    assert Path(reused["output_path"]).read_bytes() == first_bytes
    assert not (output / "literature.csv.preprocessing.json").exists()

    changed = _literature_row()
    changed["yield_pct"] = "82"
    _write_csv(source, [changed])
    rebuilt = preprocess_file(source, output)

    assert not rebuilt["reused"]
    assert rebuilt["source_sha256"] != first["source_sha256"]


def test_batch_rejects_colliding_source_filenames(tmp_path: Path) -> None:
    first = tmp_path / "one" / "source.csv"
    second = tmp_path / "two" / "source.csv"
    first.parent.mkdir()
    second.parent.mkdir()
    _write_csv(first, [_literature_row()])
    _write_csv(second, [_literature_row()])

    with pytest.raises(ValueError, match="colliding names"):
        preprocess_files((first, second), tmp_path / "output")


def test_adapter_detection_rejects_unknown_schema(tmp_path: Path) -> None:
    source = tmp_path / "unknown.csv"
    _write_csv(source, [{"unknown": "value"}])

    with pytest.raises(ValueError, match="No registered source adapter"):
        detect_adapter(source)


def test_generic_converter_consumes_structure_backed_intermediate_file(
    tmp_path: Path,
) -> None:
    source = tmp_path / "literature.csv"
    output = tmp_path / "intermediate"
    _write_csv(source, [_literature_row()])
    preprocessing = preprocess_file(source, output)

    raw_record = next(iter_conversion_records(preprocessing["output_path"]))
    converted = convert_record(raw_record)

    assert raw_record.primary_outcome_type == "reported_product_yield_pct"
    assert len(raw_record.condition_component_inputs) == 3
    assert converted.reaction_signature is not None
    assert converted.resolved_recipe_id.startswith("RCR2:")
    assert converted.source["input_schema_version"] == (
        INTERMEDIATE_OBSERVATION_SCHEMA_VERSION
    )
    assert converted.source["primary_outcome_type"] == "reported_product_yield_pct"


def test_assay_order_cannot_move_a_byproduct_yield_onto_the_target(tmp_path: Path) -> None:
    from condition_recommender.conversion.intermediate import raw_record_from_intermediate
    from condition_recommender.conversion.refresh import raw_record_from_canonical
    from condition_recommender.generic_indexing import build_generic_index
    from condition_recommender.support import supports_condition_recipe

    source = tmp_path / "literature.csv"
    _write_csv(source, [_literature_row()])
    path = preprocess_file(source, tmp_path / "intermediate")["output_path"]
    original, = _read_records(path)
    target = dict(original["outcomes"][1], raw_value="0", value=0)
    other = dict(target, raw_value="80", value=80, metadata={"product_smiles": "CCO"})
    identities = set()
    for assays in ([target, other], [other, target]):
        raw = raw_record_from_intermediate({**original, "outcomes": assays})
        canonical = convert_record(raw).to_dict()
        indexed, = build_generic_index([canonical]).rows
        assert indexed.yield_pct == 0 and not supports_condition_recipe(indexed)
        assert canonical["source"]["target_yield"]["warnings"] == ("NONMATCHING_MEASUREMENT_PRODUCT",)
        assert canonical["source"]["raw_fields"]["source_observation"]["outcomes"] == assays
        identities.add((canonical["observation_id"], canonical["canonical_reaction_id"], indexed.recipe_id))
        legacy = {**canonical, "converter_definition_version": "generic_conversion.v10.5", "yield_pct": 80}
        assert raw_record_from_canonical(legacy).yield_pct == 0
    assert len(identities) == 1
    with pytest.raises(ValueError, match="original source assays"):
        raw_record_from_canonical({**legacy, "source": {}})


def test_labeled_target_assays_preserve_basis_and_reject_conflicting_or_non_yield_fields() -> None:
    from condition_recommender.conversion.outcomes import project_target_yield

    def project(*assays):
        return project_target_yield("CCO>>CC=O", assays)

    isolated = {"outcome_type": "reported_product_yield_pct", "unit": "percent", "value": 73,
                "raw_value": "isolated yield: 73%", "metadata": {"product_smiles": "CC=O"}}
    nmr = dict(isolated, raw_value="73% (NMR)")
    result = project(isolated, nmr)
    assert result.value_pct == 73 and result.measurement_bases == ("isolated", "nmr")
    assert project(isolated, dict(nmr, raw_value="81% (NMR)", value=81)).status == "unusable"
    for wrong_text in (0, "0%", "73% ee"):
        assert project(dict(isolated, raw_value=wrong_text)).status == "unusable"
    assert project(dict(isolated, outcome_type="source_z_score", value=73)).status == "unreported"
    assert project(dict(isolated, metadata={"measurement_basis": "NMR"})).status == "unusable"


def test_generic_converter_retains_but_never_indexes_label_only_observation(
    tmp_path: Path,
) -> None:
    source = tmp_path / "weak.csv"
    output = tmp_path / "intermediate"
    _write_csv(source, [_weak_row()])
    preprocessing = preprocess_file(source, output)

    raw_record = next(iter_conversion_records(preprocessing["output_path"]))
    converted = convert_record(raw_record)

    assert raw_record.reaction_smiles == ""
    assert raw_record.condition_component_inputs
    assert converted.reaction_signature is None
    assert converted.canonical_reaction_id is None
    assert converted.index_eligibility == IndexEligibility.INELIGIBLE
    assert converted.resolved_recipe is not None


def test_conversion_engine_accepts_intermediate_artifact(tmp_path: Path) -> None:
    source = tmp_path / "literature.csv"
    intermediate = tmp_path / "intermediate"
    converted = tmp_path / "converted"
    _write_csv(source, [_literature_row()])
    preprocessing = preprocess_file(source, intermediate)

    report = convert_datasets(preprocessing["output_path"], converted)

    assert report["file_count"] == 1
    assert report["row_count"] == 1
    assert report["source_row_counts"] == {"literature_reaction_dataset": 1}
    with (converted / "records.jsonl").open(encoding="utf-8") as handle:
        record = json.loads(next(handle))
    assert record["source"]["input_schema_version"] == (
        INTERMEDIATE_OBSERVATION_SCHEMA_VERSION
    )
