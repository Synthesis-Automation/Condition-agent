"""Mapped alternatives are local cautions, never reassigned product atoms."""

from rdkit import Chem

from reactive_taxonomy.chemistry.core_context import competing_ring_origins, ring_carbonyl_sites


def test_exchangeable_neighbor_requires_adjacent_retained_and_lost_contacts():
    product = ">>[CH2:1]1[CH2:2][O:3]1"
    assert competing_ring_origins("[OH:9][CH2:1][CH2:2][OH:3]" + product) == ((1, 3, 9),)
    for left in ("[18OH:9][CH2:1][CH2:2][OH:3]", "[Br:9][CH2:1][CH2:2][OH:3]",
                 "[OH2:9].[CH3:1][CH2:2][OH:3]", "[OH:3][CH2:1][CH2:2][OH:3]"):
        assert not competing_ring_origins(left + product)


def test_ring_carbonyl_does_not_count_exocyclic_acyl_substituent():
    assert ring_carbonyl_sites(Chem.MolFromSmiles("O=C1CCC(C(=O)N)CC1")) == {1}
    assert not ring_carbonyl_sites(Chem.MolFromSmiles("OC1CCC(C(=O)N)CC1"))
