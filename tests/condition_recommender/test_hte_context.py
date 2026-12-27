"""Screen-context checks against actual edit projections and source-label mappings."""

from dataclasses import asdict, replace
import json

import pytest

from condition_recommender.hte_context import reaction_handles


_SUZUKI = "Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1"
_COUPLING = "Brc1ccccc1.CCN>>CCNc1ccccc1"


def test_suzuki_uses_edited_handles_in_any_partner_order():
    a = reaction_handles(_SUZUKI)
    b = reaction_handles("OB(O)c1ccccc1.Brc1ccccc1>>c1ccc(-c2ccccc2)cc1")
    assert a.signature_id == b.signature_id
    for pair in (a, b):
        assert pair.signatures == ("LG|Ar|Br", "TM|Ar|B(OH)2")
        assert pair.matches("Suzuki-Miyaura", ("ArB(OH)2", "ArBr"))
        assert pair.matches("other source annotation", ("ArBr", "ArB(OH)2"))
        assert not pair.matches("Suzuki-Miyaura", ("ArCl", "ArB(OH)2"))
        assert not pair.matches("Suzuki-Miyaura", ("ArBr", "ArB(OR)2"))
        assert not pair.matches("Suzuki-Miyaura", ("ArBr", "ArBr"))
        assert not pair.matches("Suzuki-Miyaura", ("ArBr", "unknown"))
        assert pair.formed_bond.edit_type == "formed"
        assert pair.formed_bond.product_atom_1 and pair.formed_bond.product_atom_2
        assert len({p.component_index for p in pair.participants}) == 2
        assert all(p.site_id and p.active_atom_indices for p in pair.participants)
        assert dict(pair.definition_versions)["source_label_crosswalk"]
        assert pair.evidence_quality
        json.dumps(asdict(pair), allow_nan=False)


def test_aryl_amine_and_unchanged_halogen_are_distinguished():
    query = reaction_handles("Brc1ccc(Cl)cc1.Nc1ccccc1>>Clc1ccc(Nc2ccccc2)cc1")
    assert query.matches("Buchwald-Hartwig", ("ArBr", "ArNH2"))
    assert not query.matches("Buchwald-Hartwig", ("ArCl", "ArNH2"))
    assert not query.matches("Buchwald-Hartwig", ("ArBr", "RNH2"))
    assert not query.matches("Buchwald-Hartwig", ("ArBr", "ArNHR"))


@pytest.mark.parametrize(
    "amine,product,label,branched",
    [
        ("CCN", "CCNc1ccccc1", "RNH2", False),
        ("CC(C)N", "CC(C)Nc1ccccc1", "RNH2", True),
        ("CNC", "CN(C)c1ccccc1", "R2NH", False),
        ("CC(C)NC", "CN(c1ccccc1)C(C)C", "R2NH", True),
    ],
)
def test_alpha_branching_stays_attached_to_the_matching_site(
    amine, product, label, branched
):
    pair = reaction_handles(f"{amine}.Brc1ccccc1>>{product}")
    assert pair.participants[1].alpha_branched is branched
    assert pair.matches("C-N", ("ArBr", label)) is not branched
    assert pair.matches("C-N", (label + " a-branch", "ArBr")) is branched


def test_unknown_or_conflicting_environment_cannot_choose_a_bin():
    pair = reaction_handles(_COUPLING)
    first, amine = pair.participants
    assert amine.center_substitution_class == "primary"
    unknown = replace(pair, participants=(first, replace(amine, alpha_branched=None)))
    assert not unknown.matches("C-N", ("ArBr", "RNH2"))
    assert not unknown.matches("C-N", ("ArBr", "RNH2 a-branch"))
    wrong = replace(
        pair,
        participants=(first, replace(amine, center_substitution_class="secondary")),
    )
    assert not wrong.matches("C-N", ("ArBr", "RNH2"))


def test_alcohol_attachment_class_and_branch_are_both_checked():
    primary = reaction_handles("Brc1ccccc1.CCO>>CCOc1ccccc1")
    branched = reaction_handles("Brc1ccccc1.CC(C)O>>CC(C)Oc1ccccc1")
    assert primary.matches("C-O", ("ArBr", "Alkyl-OH primary"))
    assert not primary.matches("C-O", ("ArBr", "Alkyl-OH a-branch"))
    assert branched.matches("C-O", ("ArBr", "Alkyl-OH a-branch"))
    assert not branched.matches("C-O", ("ArBr", "Alkyl-OH primary"))
    first, alcohol = primary.participants
    unknown = replace(
        primary, participants=(first, replace(alcohol, attachment_carbon_classes=()))
    )
    assert not unknown.matches("C-O", ("ArBr", "Alkyl-OH primary"))


def test_contextual_crosswalk_selects_the_terminal_alkyne_site():
    pair = reaction_handles("Brc1ccccc1.C#CC>>CC#Cc1ccccc1")
    assert pair.matches("Sonogashira", ("ArBr", "alkyne"))
    assert not pair.matches("other", ("ArBr", "alkyne"))
    assert not pair.matches("Sonogashira", ("ArCl", "alkyne"))


def test_validated_atom_map_retains_product_and_reactant_provenance():
    pair = reaction_handles(
        "[CH3:1][CH2:2][Br:3].[NH2:4][CH3:5]>>[CH3:1][CH2:2][NH:4][CH3:5]"
    )
    assert pair.evidence_quality == "validated_atom_mapping"
    assert pair.matches("", ("Alkyl-Br", "RNH2"))
    bond = pair.formed_bond
    assert {bond.atom_1.atom_map_number, bond.atom_2.atom_map_number} == {2, 4}
    assert {
        bond.product_atom_1.atom_map_number,
        bond.product_atom_2.atom_map_number,
    } == {2, 4}


@pytest.mark.parametrize(
    "reaction,message",
    [
        ("", "reaction SMILES"),
        ("invalid", "reaction SMILES"),
        ("CC>>CC", "verify reaction edits"),
        ("CCO>>CC=O", "one intermolecular"),
        ("CC(O)C.CO>>COC(C)C", "ambiguous_atom_correspondence"),
        (
            "[CH3:1][CH2:2][CH2:3][OH:4]>>[CH3:3][CH2:2][CH:1]=[O:4]",
            "conflicting_edit_evidence",
        ),
        ("Clc1ccccn1.CCN>>CCNc1ccccn1", "No exact screen-label mapping"),
    ],
)
def test_invalid_conflicting_or_unsupported_queries_never_force_a_source_pair(
    reaction, message
):
    with pytest.raises(ValueError, match=message):
        reaction_handles(reaction)
