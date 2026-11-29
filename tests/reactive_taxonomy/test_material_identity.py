"""Material identity preserves chemical form and descriptor provenance."""

import pytest

from reactive_taxonomy.material_identity import identify_material
from reactive_taxonomy.chemistry.molecule_components import (
    canonical_material_side, canonical_molecule_components, join_molecule_components,
)


def test_material_order_and_atom_maps_do_not_change_identity():
    ordinary = identify_material("CCO")
    mapped = identify_material("[OH:3][CH2:2][CH3:1]")
    assert ordinary.canonical_smiles == mapped.canonical_smiles == "CCO"
    assert ordinary.molecular_weight == mapped.molecular_weight == pytest.approx(46.069)
    assert ordinary.molecular_weight_unit == "g/mol"
    assert ordinary.rdkit_version
    assert ordinary.to_dict()["schema_version"] == "material_identity.v1"


def test_enhanced_group_identity_survives_component_order_and_joint_inversion():
    single = "Brc1ccc2c(c1)[C@@H]1CN(Cc3ccccc3)C[C@H]1CO2"
    mirror = single.replace("[C@@H]", "[C@H]", 1).replace("[C@H]1CO2", "[C@@H]1CO2")
    pair = single + " |&1:7,18|"
    expected = canonical_material_side(pair)
    assert expected == canonical_material_side(mirror + " |&2:7,18|") == identify_material(pair).canonical_smiles
    assert canonical_material_side(single + " |a:7,18|") == single
    assert len({expected, canonical_material_side(single), canonical_material_side(mirror),
                canonical_material_side(single + " |o1:7,18|"),
                canonical_material_side(single.replace("[C@@H]", "[C@H]") + " |&1:7,18|"),
                canonical_material_side(single.replace("[C@@H]", "C").replace("[C@H]", "C"))}) == 6
    joined = join_molecule_components(["O", pair, pair])
    assert canonical_molecule_components(joined) == tuple(sorted((expected, expected, "O")))
    assert canonical_material_side("O." + single + " |&1:8,19|") == join_molecule_components([pair, "O"])


@pytest.mark.parametrize("smiles", [
    None, "", "C[C@H](F)Cl |&1:11|", "C[C@H](F)Cl |&1:1|.O",
    "C[C@H](F)Cl.C[C@H](F)Br |&1:1,5|",
])
def test_material_sides_abstain_if_components_cannot_preserve_the_claim(smiles):
    assert canonical_material_side(smiles) is None


@pytest.mark.parametrize("left,right", [
    ("C[C@H](O)F", "C[C@@H](O)F"), ("C[C@H](O)F", "CC(O)F"),
    ("[13CH3]CO", "CCO"), ("C[NH3+]", "CN"),
    ("[Na+].[O-]C(=O)C", "CC(=O)O"), ("CC=O", "C=CO"),
    ("C/C=C/C", "C/C=C\\C"),
])
def test_material_identity_does_not_relax_chemistry(left, right):
    assert identify_material(left).canonical_smiles != identify_material(right).canonical_smiles


def test_complete_salt_form_and_unspecified_stereo_are_visible():
    salt = identify_material("[Na+].[O-]C(=O)C")
    assert salt.component_count == 2
    assert salt.molecular_weight == pytest.approx(82.034, abs=0.01)
    assert identify_material("CC(=O)[O-].[Na+]").canonical_smiles == salt.canonical_smiles
    assert salt.warnings
    assert "Unspecified stereochemistry" in identify_material("CC(O)F").warnings[0]


@pytest.mark.parametrize("smiles", [None, "", " ", "invalid", "C(C)(C)(C)(C)C", "*", "[CH3]"])
def test_invalid_or_unsupported_material_cannot_receive_a_mass_stop(smiles):
    with pytest.raises(ValueError):
        identify_material(smiles)
