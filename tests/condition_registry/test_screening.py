"""Molecule-only eligibility checks for one-factor exploratory panels."""

from dataclasses import replace

import pytest

from condition_registry import resolve_identifier
from condition_registry.screening import screening_anchor_issue, screening_issue
from condition_registry.similarity import SubstanceProfile, substance_profile


def _ligand(name: str) -> SubstanceProfile:
    record = resolve_identifier(name).substance
    assert record and record.smiles
    return substance_profile(record.smiles, "ligand")


@pytest.mark.parametrize("name", ["SPhos", "RuPhos", "tBuXPhos", "QPhos"])
def test_tertiary_phosphines_allow_varied_environments_and_ferrocenes(name):
    a, b = _ligand("XPhos"), _ligand(name)
    assert (
        screening_anchor_issue(b)
        == screening_issue(a, b)
        == screening_issue(b, a)
        == ""
    )


def test_ferrocene_count_is_structural_not_an_arbitrary_iron_exception():
    dppf = _ligand("DPPF")
    assert not screening_issue(dppf, _ligand("XantPhos"))
    assert screening_issue(_ligand("XPhos"), dppf) == "ligand_donor_mismatch"
    for fragments in ("[Fe].CP(C)C.CP(C)C", "[Fe+2].[Cl-].[Cl-].CP(C)C"):
        assert (
            screening_anchor_issue(substance_profile(fragments, "ligand"))
            == "unsupported_ligand_form"
        )


@pytest.mark.parametrize(
    "smiles",
    [
        "COP(OC)OC",
        "C[PH]C",
        "CP(C)(C)=O",
        "NCCN",
        "C[PH+](C)C.[Cl-]",
        "C[N+](C)(C)C.[Cl-]",
    ],
)
def test_different_donors_and_precursor_salts_stay_out_of_tertiary_phosphines(smiles):
    assert screening_issue(_ligand("XPhos"), substance_profile(smiles, "ligand"))


def test_non_phosphorus_donor_class_and_multiplicity():
    phen = _ligand("1,10-Phenanthroline")
    assert not screening_issue(phen, substance_profile("c1cccnc1c1ccccn1", "ligand"))
    for other in ("n1ccccc1", "NCCN", "CN(C)CCN(C)C"):
        assert (
            screening_issue(phen, substance_profile(other, "ligand"))
            == "ligand_donor_mismatch"
        )


@pytest.mark.parametrize(
    "smiles",
    [
        "[Na+].[Na+].[O-]C(=O)[O-]",
        "[Cs+].[Cs+].[O-]C(=O)[O-]",
    ],
)
def test_carbonates_can_change_alkali_counterion(smiles):
    anchor = substance_profile("[K+].[K+].[O-]C(=O)[O-]", "base")
    assert not screening_issue(anchor, substance_profile(smiles, "base"))


@pytest.mark.parametrize(
    "smiles",
    [
        "[K+].[OH-]",
        "[K+].CC(C)(C)[O-]",
        "[K+].[H-]",
        "[K+].[F-]",
        "[Ba+2].[OH-].[OH-]",
        "[Ca+2].[O-]C(=O)[O-]",
        "O.[Na+].[Na+].[O-]C(=O)[O-]",
        "[Na+].[Na+].[O-]S(=O)(=O)[O-]",
    ],
)
def test_ionic_base_counterion_count_charge_hydration_and_anion_environment(smiles):
    anchor = substance_profile("[K+].[K+].[O-]C(=O)[O-]", "base")
    assert (
        screening_issue(anchor, substance_profile(smiles, "base"))
        == "ionic_base_mismatch"
    )


def test_neutral_nitrogen_bases_exclude_reactive_or_conflicting_graphs():
    anchor = substance_profile("CCN(CC)CC", "base")
    assert not screening_issue(anchor, substance_profile("CCN(C(C)C)C(C)C", "base"))
    assert (
        screening_issue(anchor, substance_profile("[Na+].[OH-]", "base"))
        == "base_form_mismatch"
    )
    for other in ("O=C(O)CCCC(=O)O", "CC#N", "CCC[Li]", "CN(C)C=O", "CCN"):
        assert screening_issue(anchor, substance_profile(other, "base"))


@pytest.mark.parametrize(
    "smiles", ["O", "CCO", "CC(=O)OC(C)=O", "CCN(CC)CC", "c1ccncc1"]
)
def test_aprotic_solvent_excludes_h_bond_donors_anhydrides_and_basic_sites(smiles):
    thf = substance_profile("C1CCOC1", "solvent")
    assert screening_issue(thf, substance_profile(smiles, "solvent"))


def test_aprotic_solvents_retain_nitrile_amide_ester_and_ether_possibilities():
    thf = substance_profile("C1CCOC1", "solvent")
    for other in ("CC#N", "CN(C)C=O", "CC(=O)OCC", "CC1CCCO1"):
        assert not screening_issue(thf, substance_profile(other, "solvent"))


def test_protic_solvents_still_exclude_carboxylic_acids():
    ethanol = substance_profile("CCO", "solvent")
    assert not screening_issue(ethanol, substance_profile("CC(C)O", "solvent"))
    for acid in ("CCC(=O)O", "O=C(O)C(F)(F)F"):
        assert (
            screening_issue(ethanol, substance_profile(acid, "solvent"))
            == "acid_or_anhydride"
        )


def test_missing_graph_unrecognized_role_and_stale_descriptors():
    anchor = substance_profile("CCO", "solvent")
    assert (
        screening_anchor_issue(substance_profile(None, "base")) == "missing_structure"
    )
    assert screening_anchor_issue(replace(anchor, role="other")) == "unsupported_role"
    assert (
        screening_anchor_issue(replace(anchor, definition_version="old"))
        == "invalid_profile"
    )
    assert screening_issue(anchor, substance_profile("CCN", "base")) == "role_mismatch"


def test_isotope_labels_are_outside_general_purpose_screens():
    profile = substance_profile("[2H]C([2H])([2H])O", "solvent")
    assert screening_anchor_issue(profile) == "isotope_label"
