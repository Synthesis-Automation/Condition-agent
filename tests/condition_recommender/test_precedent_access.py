"""Exact observation and reference navigation through real processed catalogs."""

from pathlib import Path

import pytest

from condition_recommender.precedent_access import (
    read_precedent_observations,
    related_experiments,
)
from condition_recommender.processed_catalog import ProcessedCatalog
from tests.condition_recommender.test_reported_experiments import (
    REACTION,
    assay,
    catalog,
    material,
    source_record,
)


@pytest.fixture(scope="module")
def primary(tmp_path_factory: pytest.TempPathFactory) -> ProcessedCatalog:
    zero = source_record(
        "zero",
        outcomes=[assay(89, "CCCl"), assay(0)],
        conditions={
            "procedure_text": "Entry A. First addition.\nSecond addition.",
            "components": [{**material("base"), "amount": {"value": 0.125, "unit": "mmol"}}],
            "stages": [{"stage_index": 1, "component_keys": ["base"], "temperature_c": 0}],
        },
    )
    unknown = source_record("unknown")
    unknown["source"]["experimental_procedure"] = "Entry B. Single addition."
    for row in (zero, unknown):
        row.update(
            resolved_recipe={"recipe_id": "shared-recipe"},
            condition_status="resolved",
            condition_stage_status="single_stage",
        )
    rejected = source_record("rejected", reaction="CCCl.N>>CCN")
    rejected.update(reaction_id="different-reaction", admission_tier="rejected")
    unrelated = source_record("other-paper")
    unrelated.update(reference_id="other", reference_identity={"raw_reference": "Other paper"})
    no_reference = source_record("no-reference")
    no_reference.update(reference_id=None, reference_identity=None)
    rows = [zero, unknown, rejected, unrelated, no_reference]
    return ProcessedCatalog(catalog(tmp_path_factory.mktemp("primary"), rows))


def test_shared_reaction_reference_and_recipe_never_pool_reports(primary: ProcessedCatalog) -> None:
    result = read_precedent_observations(
        [primary], ["unknown", "missing", "zero", "unknown", "missing"]
    )
    assert result["scope"] == "exact_observation_ids"
    assert result["experimental_feasibility"] == "not_established"
    assert result["missing_observation_ids"] == ["missing"] and result["returned_count"] == 2
    unknown, zero = result["records"]
    assert [r["observation_id"] for r in result["records"]] == ["unknown", "zero"]
    for record in (unknown, zero):
        assert record["reaction_id"] == "shared-reaction" and record["reference_id"] == "ref"
        assert record["recipe_id"] == "shared-recipe"
        assert record["catalog_id"] == primary.catalog_id and record["primary_catalog"]
        report = record["reported"]
        assert report["source_locator"]["source_record_id"] == record["observation_id"]
        assert report["reference"]["raw_reference"] == "Original experiment"
    assert unknown["reported"]["procedure_text"] == "Entry B. Single addition."
    assert unknown["reported"]["outcome_status"] == "unreported"
    assert unknown["reported"]["yield_pct"] is None
    assert "target_yield" in unknown["reported"]["missing_fields"]
    report = zero["reported"]
    assert report["procedure_text"] == "Entry A. First addition.\nSecond addition."
    assert report["outcome_status"] == "measured" and report["yield_pct"] == 0
    assert report["reported_outcomes"] == (assay(89, "CCCl"), assay(0))
    assert "NONMATCHING_MEASUREMENT_PRODUCT" in zero["warnings"]
    assert report["stages"][0]["temperature_c"] == 0
    component, = report["components"]
    assert (component["amount"], component["amount_unit"], component["stage_index"]) == (
        0.125, "mmol", 1,
    )


def test_counterion_and_charge_are_part_of_the_assayed_product(tmp_path: Path) -> None:
    row = source_record(
        "salt",
        reaction="CN.Cl>>C[NH3+].[Cl-]",
        outcomes=[assay(81, "CN"), assay(42, "[Cl-].C[NH3+]")],
    )
    database = ProcessedCatalog(catalog(tmp_path, [row]))
    record, = read_precedent_observations([database], ["salt"])["records"]
    assert record["reported"]["yield_pct"] == 42
    assert "NONMATCHING_MEASUREMENT_PRODUCT" in record["warnings"]


def test_unverified_graphs_retain_linkage_without_transferring_results(tmp_path: Path) -> None:
    mismatch = source_record("mismatch", outcomes=[assay(65)])
    mismatch["source"]["raw_fields"]["source_observation"]["reaction"]["reaction_smiles"] = (
        "CCCl.O>>CCO"
    )
    missing = source_record("no-product", reaction="CCBr.O>>", outcomes=[assay(92)])
    conflict = source_record(
        "conflict",
        reaction="[CH3:1][CH2:2][CH2:3][OH:4]>>[CH3:3][CH2:2][CH:1]=[O:4]",
        outcomes=[assay(0, "CCC=O")],
    )
    database = ProcessedCatalog(catalog(tmp_path, [mismatch, missing, conflict]))
    result = read_precedent_observations([database], ["mismatch", "no-product", "conflict"])
    assert not result["missing_observation_ids"] and result["returned_count"] == 3
    for original, record in zip((mismatch, missing, conflict), result["records"]):
        assert record["observation_id"] == original["observation_id"]
        assert record["reference_id"] == "ref" and record["reaction_smiles"] == original["reaction_smiles"]
        assert record["source_transfer_blocked"] and record["warnings"]
    for record in result["records"][:2]:
        assert record["reported"] is None
        assert "EXACT_SOURCE_MATERIALS_UNVERIFIED" in record["warnings"]
    disputed = result["records"][2]
    assert "SUPPLIED_MAPPING_CONFLICT" in disputed["warnings"]
    assert disputed["reported"]["yield_pct"] == 0
    assert disputed["reported"]["source_transfer_blocked"]


def test_reference_navigation_includes_rejected_siblings_only_in_that_catalog(
    primary: ProcessedCatalog, tmp_path: Path,
) -> None:
    other = ProcessedCatalog(catalog(tmp_path, [source_record("elsewhere")]))
    result = related_experiments([primary, other], "unknown", limit=2)
    assert result["scope"] == "shared_reference_only" and result["status"] == "searched"
    assert result["catalog_id"] == primary.catalog_id and result["reference_id"] == "ref"
    assert result["returned_count"] == 2 and not result["truncated"]
    assert result["hits"] == [
        {"observation_id": "rejected", "reaction_smiles": "CCCl.N>>CCN", "reference_id": "ref"},
        {"observation_id": "zero", "reaction_smiles": REACTION, "reference_id": "ref"},
    ]
    capped = related_experiments([primary], "zero", limit=1)
    assert capped["truncated"] and capped["returned_count"] == len(capped["hits"]) == 1
    no_reference = related_experiments([primary], "no-reference", limit=100)
    assert no_reference["status"] == "missing_reference" and not no_reference["hits"]
    with pytest.raises(KeyError, match="missing"):
        related_experiments([primary], "missing", limit=1)


def test_supplemental_observations_and_ambiguous_ids(
    primary: ProcessedCatalog, tmp_path: Path,
) -> None:
    other = ProcessedCatalog(catalog(tmp_path, [source_record("extra"), source_record("zero")]))
    result = read_precedent_observations([primary, other], ["extra"])
    record, = result["records"]
    assert record["catalog_id"] == other.catalog_id and not record["primary_catalog"]
    with pytest.raises(ValueError, match="ambiguous"):
        read_precedent_observations([primary, other], ["zero"])
    with pytest.raises(ValueError, match="ambiguous"):
        related_experiments([primary, other], "zero", limit=10)


def test_bounded_inputs_are_validated_before_deduplication(primary: ProcessedCatalog) -> None:
    assert read_precedent_observations([primary], ["zero"] * 100)["returned_count"] == 1
    for ids in ([], ["zero"] * 101, ["  "], [None], "zero"):
        with pytest.raises(ValueError, match="observation IDs"):
            read_precedent_observations([primary], ids)
    for limit in (0, 101, True, 1.5):
        with pytest.raises(ValueError, match="limit"):
            related_experiments([primary], "zero", limit)
    with pytest.raises(ValueError, match="observation ID"):
        related_experiments([primary], " ", limit=1)
