"""Regression cases for tracing an original RDKit bond through one reaction."""

import json

import pytest

from reactive_taxonomy.bond_fate import bond_fate


D03 = "N#Cc1cc(Cl)ccc1Br.Nc1ccccn1>>N#Cc1cc(Cl)ccc1Nc1ccccn1"
MAPPED = "[CH3:21][CH2:33][Br:9].[NH3:7]>>[NH2:7][CH2:33][CH3:21].[Br-:9]"


def test_d03_preserved_bond_requires_both_observed_endpoints() -> None:
    fate = bond_fate(D03, side="reactant", component_index=0, atom_indices=(4, 5))
    assert fate.status == "preserved"
    assert fate.before.order == fate.after.order == "SINGLE"
    assert fate.before.atom_2.element == fate.after.atom_2.element == "Cl"
    assert fate.before.atom_2.atom_map_number is None
    assert fate.before.atom_1.side == "reactant" and fate.after.atom_1.side == "product"
    assert fate.observation_scope == "correspondence_inference"
    assert fate.edit is None
    reverse = bond_fate(D03, side="product", component_index=0, atom_indices=(4, 5))
    assert (reverse.before, reverse.after) == (fate.before, fate.after)


def test_d03_projected_loss_does_not_invent_byproduct() -> None:
    fate = bond_fate(D03, side="reactant", component_index=0, atom_indices=(9, 8))
    assert fate.status == "broken"
    assert fate.before.atom_1.element == "Br"
    assert fate.after.atom_1 is None and fate.after.atom_2.atom_index == 8
    assert fate.after.state_kind == "endpoint_absent"
    assert fate.observation_scope == "main_product_projection"
    assert fate.after.bond_index is None and fate.edit.edit_type == "broken"


def test_d03_formation_preserves_both_original_components() -> None:
    fate = bond_fate(D03, side="product", component_index=0, atom_indices=(8, 9))
    assert fate.status == "formed" and fate.before.state_kind == "no_bond"
    assert fate.before.atom_1.component_index == 0
    assert fate.before.atom_2.component_index == 1
    assert fate.before.atom_2.atom_index == 0
    assert fate.after.atom_2.atom_index == 9
    assert fate.after.atom_2.local_environment_id
    assert json.loads(json.dumps(fate.to_dict()))["after"]["atom_1"]["element"] == "C"
    assert bond_fate(D03, side="product", component_index=0, atom_indices=(8, 9)) == fate


def test_correspondence_uses_original_component_indices_and_map_numbers_separately() -> None:
    retained = bond_fate(MAPPED, side="product", component_index=0, atom_indices=(1, 2))
    assert retained.status == "preserved"
    assert retained.before.atom_2.atom_index == 0 and retained.after.atom_2.atom_index == 2
    assert retained.before.atom_2.atom_map_number == 21
    assert retained.before.bond_index == 0 and retained.after.bond_index == 1
    lost = bond_fate(MAPPED, side="reactant", component_index=0, atom_indices=(1, 2))
    assert lost.status == "broken" and lost.after.state_kind == "no_bond"
    assert lost.after.atom_2.component_index == 1 and lost.after.atom_2.formal_charge == -1
    assert lost.observation_scope == "observed_product"
    joined = bond_fate(MAPPED, side="product", component_index=0, atom_indices=(0, 1))
    assert joined.status == "formed"
    assert joined.before.atom_1.component_index == 1 and joined.before.atom_1.atom_map_number == 7


@pytest.mark.parametrize("side", ["reactant", "product"])
def test_change_of_order_is_neither_formation_nor_preservation(side: str) -> None:
    fate = bond_fate("[CH2:4]=[CH2:9]>>[CH3:9][CH3:4]", side=side,
                     component_index=0, atom_indices=(0, 1))
    assert fate.status == "order_changed"
    assert (fate.before.order, fate.after.order) == ("DOUBLE", "SINGLE")
    assert fate.before.atom_1.atom_index != fate.after.atom_1.atom_index
    assert fate.edit.old_order == "DOUBLE" and fate.edit.new_order == "SINGLE"


def test_projected_unmapped_boundary_requires_complete_product_and_explicit_edit() -> None:
    fate = bond_fate("[CH3:1]Br.[NH3:2]>>[CH3:1][NH2:2]", side="reactant",
                     component_index=0, atom_indices=(0, 1))
    assert fate.status == "broken" and fate.after.state_kind == "endpoint_absent"
    assert fate.edit.evidence == "supplied_atom_mapping_projected_boundary"


@pytest.mark.parametrize("reaction, pair", [
    ("CCO>>CCO", (0, 1)),
    ("[CH3:1][Br:1].[NH3:2]>>[CH3:1][NH2:2]", (0, 1)),
    ("[CH3:1]Br.[NH3:2]>>[CH3:1]N", (0, 1)),
    ("[CH3:1][O:2][CH3:3].[NH3:4]>>[CH3:1][NH2:4]", (1, 2)),
    ("O=C1CCCCC1.Cl.NNc1ccc(F)cc1>>Fc1ccc2[nH]c3c(c2c1)CCCC3", (0, 1)),
    ("[CH3:1][CH2:2][CH2:3][OH:4]>>[CH3:3][CH2:2][CH:1]=[O:4]", (0, 1)),
    ("[13CH3:1][OH:2]>>[CH2:1]=[O:2]", (0, 1)),
    ("ClCCCl.N>>NCCCl", (0, 1)),
])
def test_absent_ambiguous_or_conflicting_correspondence_stays_unresolved(
    reaction: str, pair: tuple[int, int],
) -> None:
    fate = bond_fate(reaction, side="reactant", component_index=0, atom_indices=pair)
    assert fate.status == "unresolved" and fate.reason
    assert fate.before.state_kind == "bond" and fate.after.state_kind == "unknown"
    assert fate.edit is None


@pytest.mark.parametrize("side, component, pair", [
    ("agent", 0, (0, 1)), ("product", -1, (0, 1)), ("product", False, (0, 1)),
    ("reactant", 3, (0, 1)), ("reactant", 0, (0, 0)), ("reactant", 0, (0, True)),
    ("product", 0, (0, 2)), ("product", 0, (-1, 0)), ("product", 0, (33, 21)),
    ("reactant", 0, ((0, 1), (1, 0))), ("product", 0, (0, 1, 2)),
])
def test_reject_invalid_or_mixed_input_coordinates(
    side: str, component: int, pair: tuple[int, int],
) -> None:
    with pytest.raises(ValueError):
        bond_fate(MAPPED, side=side, component_index=component, atom_indices=pair)
