"""Small source-contract tests for the standalone HiTEA screen reader."""

import gzip
import json
from pathlib import Path

import pytest

from scope_poc.hitea import HiTeaReading, iter_hitea

RXN = "[Na+].[Cl-].[CH3:1][C@H:2](F)Br.[Cl-]>O>[CH3:1][C@H:2](F)Cl"


def _row() -> dict:
    return {
        "source": {
            "corpus_id": "hitea",
            "source_groups": {"screen_id": "SCRN_X"},
            "source_record_id": "RKB-1",
            "source_row_number": 2,
        },
        "observation_id": "obs1",
        "reaction": {"reaction_smiles": RXN},
        "outcomes": [{"outcome_type": "uv_area_yield_pct", "unit": "percent", "value": 0}],
        "conditions": {
            "components": [
                {
                    "component_key": "cat",
                    "group_key": "c1",
                    "identifiers": [{"identifier_type": "mfcd", "value": "ID_1"}],
                },
                {
                    "component_key": "solv",
                    "identifiers": [{"identifier_type": "name", "value": "MeCN"}],
                },
            ],
            "component_groups": [
                {
                    "group_key": "c1",
                    "display_name": "A",
                    "amount": {"unit": "equivalent", "value": 0.1},
                },
            ],
            "stages": [{"stage_index": 1, "temperature_c": 0, "time_h": 2}],
        },
        "raw_fields": {"Reactant_1_eq": "1.0", "Reactant_2_eq": "2.0"},
    }


def _read(tmp_path: Path, row: dict) -> HiTeaReading:
    path = tmp_path / "source.jsonl.gz"
    with gzip.open(path, "wt", encoding="utf-8") as f:
        f.write(json.dumps(row) + "\n")
    return next(iter_hitea(path))


def test_canonical_reaction_preserves_stereo_charges_agents_and_multiplicity(
    tmp_path: Path,
) -> None:
    row = _row()
    result = _read(tmp_path, row)
    assert result.mapped == RXN
    assert result.reaction == "C[C@H](F)Br.[Cl-].[Cl-].[Na+]>O>C[C@H](F)Cl"
    assert result.screen == "SCRN_X" and result.source_id == "RKB-1"
    assert result.observation_id == "obs1" and result.source_row_number == 2
    assert result.value == 0 and result.status == "numeric"
    row["reaction"]["reaction_smiles"] = RXN.replace(":1", ":11").replace(
        "[Na+].[Cl-]", "[Cl-].[Na+]"
    )
    assert _read(tmp_path, row).reaction == result.reaction
    row["reaction"]["reaction_smiles"] = RXN.replace("@", "@@")
    assert _read(tmp_path, row).reaction != result.reaction


def test_source_recipe_ignores_outcome_and_record_identity(tmp_path: Path) -> None:
    row = _row()
    result = _read(tmp_path, row)
    assert "A 0.1 eq" in result.recipe_description
    assert "0 °C" in result.recipe_description and "MeCN" in result.recipe_description
    row["observation_id"] = "obs2"
    row["outcomes"][0]["value"] = 80
    row["conditions"]["components"].reverse()
    assert _read(tmp_path, row).recipe == result.recipe
    for path, value in [
        (("conditions", "components", 0, "identifiers", 0, "value"), "EtOH"),
        (("conditions", "component_groups", 0, "amount", "value"), 0.2),
        (("conditions", "stages", 0, "time_h"), 3),
        (("conditions", "stages", 0, "temperature_c"), 1),
        (("raw_fields", "Reactant_2_eq"), "3.0"),
    ]:
        other = _row()
        parent = other
        for key in path[:-1]:
            parent = parent[key]
        parent[path[-1]] = value
        assert _read(tmp_path, other).recipe != result.recipe


@pytest.mark.parametrize(
    "value,status",
    [(None, "missing"), (101, "invalid"), (-1, "invalid"), ("20", "invalid"), (True, "invalid")],
)
def test_unusable_uv_area_is_never_zero(tmp_path: Path, value: object, status: str) -> None:
    row = _row()
    row["outcomes"][0]["value"] = value
    row["outcomes"].append({"outcome_type": "reported_yield_pct", "unit": "percent", "value": 92})
    reading = _read(tmp_path, row)
    assert reading.status == status and reading.value is None


def test_repeated_outcome_or_missing_precursors_requires_review(tmp_path: Path) -> None:
    row = _row()
    row["outcomes"].append(dict(row["outcomes"][0], value=10))
    assert _read(tmp_path, row).status == "invalid"
    row = _row()
    row["reaction"]["reaction_smiles"] = ">>C"
    result = _read(tmp_path, row)
    assert result.reaction == "" and result.status == "invalid" and result.value == 0


def test_unreported_components_do_not_establish_recipe_matches(tmp_path: Path) -> None:
    row = _row()
    row["conditions"].update(components=[], component_groups=[])
    first = _read(tmp_path, row)
    row["observation_id"] = "obs2"
    assert _read(tmp_path, row).recipe != first.recipe


def test_secondary_fields_must_confirm_precursors_and_product(tmp_path: Path) -> None:
    row = _row()
    row["reaction"]["reaction_smiles"] = "C[C@H](F)Cl.N>>C[C@H](F)N"
    fields = row["raw_fields"]
    fields.update(
        Reactant_1_SMILES="N", reactant_2_SMILES="C[C@H](F)Cl", PRODUCT_STRUCTURE="C[C@H](F)N"
    )
    assert not _read(tmp_path, row).review_reason
    fields["PRODUCT_STRUCTURE"] = "C[C@@H](F)N"
    assert _read(tmp_path, row).review_reason == "product_field_disagrees"
    fields["reactant_2_SMILES"] = "CC(F)Cl"
    assert _read(tmp_path, row).review_reason == "reactant_fields_disagree"
    row["reaction"]["reaction_smiles"] = "N.CCCl>>CCCl"
    assert _read(tmp_path, row).review_reason == "target_already_in_inputs"


@pytest.mark.parametrize(
    "key", ["Product_UV_Analysis_Wavelength_nm", "Reagent_2_eq", "Catalyst_1_eq"]
)
def test_distinct_source_formulations_are_not_replicates(tmp_path: Path, key: str) -> None:
    row = _row()
    before = _read(tmp_path, row)
    row["raw_fields"][key] = "1.0"
    assert _read(tmp_path, row).recipe != before.recipe
