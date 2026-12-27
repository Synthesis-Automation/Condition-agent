"""Regression checks for graph-only calculations on complete chemical forms."""

from dataclasses import asdict, replace
import json

import pytest
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import rdFingerprintGenerator

from condition_registry import similarity
from condition_registry.similarity import (
    compare_profiles,
    morgan_tanimoto,
    substance_profile,
)

_CARBONATE = "O=C([O-])[O-].[K+].[K+]"


@pytest.mark.parametrize(
    "bad_fields",
    [
        {"schema_version": "other"},
        {"definition_version": "other"},
        {"unexpected_field": True},
        {"morgan": {"radius": 2, "fpSize": 2048, "includeChirality": False}},
        {"isolated_cations": ["K", "K"]},
        {"molecular_elements": ["Xx"]},
        {"donor_max_valence": {"N": True}},
        {"scales": {"neutral": {"unknown_role": {"mass": 5}}, "ionic": {}}},
    ],
)
def test_invalid_definitions_rejected(bad_fields):
    rules = json.loads(similarity._RULES_PATH.read_text("utf8"))
    similarity._validate_rules(rules)
    with pytest.raises(ValueError):
        similarity._validate_rules({**rules, **bad_fields})


@pytest.mark.parametrize(
    "scales",
    [
        {"mass": 0},
        {"mass": float("inf")},
        {"mass": True},
        {"mass": "10"},
        {"logp": 10},
        {"pKa": 5},
    ],
)
def test_ionic_descriptor_vocabulary_and_scales_are_validated(scales):
    rules = json.loads(similarity._RULES_PATH.read_text("utf8"))
    rules["scales"]["ionic"]["base"] = scales
    with pytest.raises(ValueError, match="descriptors"):
        similarity._validate_rules(rules)


def test_chiral_morgan_parity_order_and_mapping():
    left = "C[C@H](O)F"
    right = "C[C@@H](O)F"
    generator = rdFingerprintGenerator.GetMorganGenerator(
        radius=2, fpSize=2048, includeChirality=True
    )
    expected = DataStructs.TanimotoSimilarity(
        generator.GetFingerprint(Chem.MolFromSmiles(left)),
        generator.GetFingerprint(Chem.MolFromSmiles(right)),
    )
    assert morgan_tanimoto(left, right) == expected < 1
    assert morgan_tanimoto("OCC", "[CH3:1][CH2:2][OH:3]") == 1
    assert morgan_tanimoto(_CARBONATE, "[K+].[O-]C(=O)[O-].[K+]") == 1


@pytest.mark.parametrize(
    "unusable",
    [
        None,
        "",
        "C1",
        "*",
        "[CH3]",
        "CCO other",
        "[K+]",
        "CCO.O",
        "[K+].[OH-].[K+].[OH-]",
        "[Na+].[K+].[OH-].[OH-]",
    ],
)
def test_invalid_ambiguous_and_incomplete_forms_supply_no_scores(unusable):
    unknown = substance_profile(unusable, "base")
    assert unknown.warnings and unknown.form == "unknown"
    assert unknown.smiles is unknown.formula is None
    result = compare_profiles(unknown, substance_profile(_CARBONATE, "base"))
    assert result.structure is result.properties is result.donor_similarity is None
    assert not result.components and not result.warnings


def test_potential_donor_similarity_counts_repeated_local_environments():
    mono = substance_profile("CN(C)CC", "ligand")
    bis = substance_profile("CN(C)CCN(C)C", "ligand")
    assert bis.donor_environments == mono.donor_environments * 2
    assert compare_profiles(mono, bis).donor_similarity == 0.5
    assert not substance_profile("CN(C)CC", "base").donor_environments
    aryl = substance_profile("CP(C)c1ccccc1", "ligand")
    assert aryl.donor_environments == ("P(CH3, CH3, c)",)
    assert aryl == substance_profile("c1ccccc1P(C)C", "ligand")
    assert compare_profiles(aryl, mono).donor_similarity == 0
    assert (
        compare_profiles(aryl, substance_profile("CC", "ligand")).donor_similarity
        is None
    )


def test_donor_graph_exclusions():
    assert not substance_profile("c1c[nH]cc1", "ligand").donor_environments
    assert not substance_profile("C[N+](C)(C)C.[Cl-]", "ligand").donor_environments
    assert substance_profile("CNC(C)=O", "ligand").donor_environments == ("O(C)",)
    assert substance_profile("O=P(C)(C)C", "ligand").donor_environments == ("O(P)",)


def test_ionic_descriptor_stoichiometry_and_hydration_are_preserved():
    dry = substance_profile(_CARBONATE, "base")
    wet = substance_profile(_CARBONATE + ".O.O", "base")
    assert dry.form == wet.form == "ionic"
    assert dry.formula == "CK2O3" and wet.formula == "CH4K2O5"
    assert dry.anion_centers == wet.anion_centers == ("O",)
    result = compare_profiles(dry, wet)
    values = {d.key: d for d in result.components}
    assert values["cation_count"].left == values["anion_charge"].left == 2
    assert values["anion_size"].left == 4
    assert values["waters"].left == 0 and values["waters"].right == 2
    assert values["waters"].score == 0
    assert values["mass"].right - values["mass"].left == pytest.approx(36.03)
    assert "logp" not in values
    assert dry.warnings and not result.warnings
    assert 0 < result.properties < 1


@pytest.mark.parametrize("other", ["[K+].[F-]", "[H-].[Na+]", "CCN(CC)CC"])
def test_distinct_anionic_centers_or_forms_keep_graph_only(other):
    result = compare_profiles(
        substance_profile(_CARBONATE, "base"), substance_profile(other, "base")
    )
    assert result.structure is not None
    assert result.properties is None and not result.components and result.warnings


def test_metal_bonds_are_outside_descriptor_domain():
    metal = substance_profile("CCCC[Li]", "base")
    assert metal.form == "unsupported" and metal.warnings
    assert metal.smiles and not metal.descriptors
    result = compare_profiles(metal, substance_profile("CCCCN", "base"))
    assert result.structure is not None and result.properties is None


def test_missing_descriptor_excluded_with_explanation_and_explicit_weights():
    water = substance_profile("O", "solvent")
    alcohol = substance_profile("CCO", "solvent")
    result = compare_profiles(water, alcohol)
    scores = {c.key: c for c in result.components}
    assert scores["hba"].left == scores["hbd"].left == 1
    assert scores["logp"].left is scores["logp"].score is None
    assert scores["logp"].right is not None and scores["logp"].weight == 0
    assert water.warnings and not result.warnings
    assert scores["mass"].score == pytest.approx(
        1 - abs(scores["mass"].left - scores["mass"].right) / 100
    )
    assert sum(c.weight for c in result.components) == pytest.approx(1)
    assert result.properties == pytest.approx(
        sum(c.score * c.weight for c in result.components if c.score is not None)
    )
    assert all(c.method and c.unit for c in result.components)
    reverse = compare_profiles(alcohol, water)
    assert reverse.properties == result.properties
    assert result.definition_version == water.definition_version
    assert water.rdkit_version == rdBase.rdkitVersion
    json.dumps([asdict(water), asdict(result)], allow_nan=False)


def test_comparison_checks_role_versions_and_descriptor_correspondence():
    neutral = substance_profile("CCO", "solvent")
    with pytest.raises(ValueError, match="Unsupported"):
        substance_profile("CCO", "unknown")
    with pytest.raises(ValueError, match="same role"):
        compare_profiles(neutral, substance_profile("CCN", "base"))
    for field in ("definition_version", "schema_version", "rdkit_version"):
        with pytest.raises(ValueError, match="Recalculate"):
            compare_profiles(neutral, replace(neutral, **{field: "old"}))
    first, *rest = neutral.descriptors
    reordered = replace(neutral, descriptors=tuple(reversed(neutral.descriptors)))
    assert compare_profiles(neutral, reordered).properties == 1
    with pytest.raises(ValueError, match="keys"):
        compare_profiles(neutral, replace(neutral, descriptors=tuple(rest)))
    with pytest.raises(ValueError, match="units"):
        compare_profiles(
            neutral, replace(neutral, descriptors=(replace(first, unit="kg"), *rest))
        )
