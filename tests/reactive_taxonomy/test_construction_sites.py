"""Strategic cuts are compared as joint, stereochemistry-aware sets."""

from reactive_taxonomy.construction_sites import construction_sites


def test_relative_ring_positions_survive_symmetry():
    sites = construction_sites("C1CCCCC1")
    adjacent = frozenset({(0, 1), (1, 2)})
    rotated = frozenset({(2, 3), (3, 4)})
    opposite = frozenset({(0, 1), (3, 4)})
    assert sites.compare(adjacent, rotated).relation == "same_construction"
    difference = sites.compare(adjacent, opposite)
    assert difference.relation != "same_construction"
    assert difference.ambiguous
    assert not difference.left_only and not difference.right_only


def test_peripheral_and_single_fragment_extensions_stay_out():
    assert construction_sites("CCCCCCC").strategic == frozenset({(2, 3), (3, 4)})
    assert not construction_sites("CCCCC").strategic


def test_never_select_a_convenient_arbitrary_symmetry_placement():
    sites = construction_sites("CC(C)(C)C(C)(C)C(C)(C)C(C)(C)C(C)(C)C(C)(C)C")
    assert not sites.symmetries
    assert sites.compare(sites.strategic, sites.strategic).relation == "indeterminate"
