"""A generated source query must locate the actual proposed product bond."""

import pytest
from rdkit import Chem

from reactive_taxonomy.fragment_bond import locate_fragment_bond
from reactive_taxonomy.fragment_search import compile_fragment_query, validate_fragment_target
from reactive_taxonomy.join_queries import join_queries


def _focus(request):
    query = compile_fragment_query(request["query"])
    target = validate_fragment_target(query, request["target_smiles"])
    assert target.matches_target
    return locate_fragment_bond(query, target, request["required_formed_bond"])


def test_context_retains_adjacent_bromide_and_reindexes_new_acyl_bond():
    request, = join_queries("Brc1ccsc1C(=O)c1cccc(F)c1", [[5, 6]])
    assert request == {
        "target_smiles": "O=C(c1cccc(F)c1)c1sccc1Br",
        "query": "O=C(c1ccccc1)c1sccc1Br",
        "required_formed_bond": [1, 8],
        "limit": 4,
    }
    assert _focus(request).target_bond_options == ((1, 9),)
    assert [request] == join_queries(request["target_smiles"], [[9, 1], [1, 9]])


def test_complete_fused_rings_but_no_unrelated_biaryl_extension():
    request, = join_queries("CNC1CC2CCCCC2CC1", [[2, 3]])
    assert Chem.MolFromSmiles(request["query"]).GetRingInfo().NumRings() == 2
    assert request["required_formed_bond"] == [1, 10]
    assert _focus(request).target_bond_options == ((2, 11),)
    request, = join_queries("CCCCOc1ccccc1-c1ccccc1", [[4, 5]])
    assert request["query"] == "COc1ccccc1"
    assert _focus(request).target_bond_options == ((4, 5),)


def test_two_equivalent_ring_edges_stay_ambiguous():
    item, = join_queries("CCOC(=O)C1CCN(CC)CC1", [[7, 8], [8, 11]])
    focus = _focus(item)
    assert "C(=O)O" in item["query"]
    assert focus.target_site_ambiguous
    assert focus.target_bond_options == ((7, 8), (8, 11))


def test_ambiguous_local_sites_with_different_termini_are_not_pooled():
    target = "CCCOCCOCCN"
    a, b = join_queries(target, [[2, 3], [6, 7]])
    assert a["query"] == b["query"] == target
    assert _focus(a).target_bond_options == ((2, 3),)
    assert _focus(b).target_bond_options == ((6, 7),)


@pytest.mark.parametrize("target,edge,opposite", [
    ("CCC[C@H](F)CNC", [3, 5], "CCC[C@@H](F)CNC"),
    ("CC/C=C/CCCO", [2, 3], "CC/C=C\\CCCO"),
])
def test_truncated_cores_retain_required_stereo(target, edge, opposite):
    item, = join_queries(target, [edge])
    assert item["query"] != target
    assert _focus(item).target_bond_options == (tuple(edge),)
    assert not validate_fragment_target(compile_fragment_query(item["query"]), opposite).matches_target


def test_if_cut_would_destroy_a_stereocenter_use_whole_product():
    target = "C[C@H](O)C(F)CCO"
    item, = join_queries(target, [[0, 1]])
    assert item["query"] == target
    assert _focus(item).target_bond_options == ((0, 1),)


@pytest.mark.parametrize("bonds", [None, [[1]], [[0, 0]], [[0, 2]], [[-1, 0]], [[1, 3]], [[0, True]]])
def test_invalid_product_edges_rejected(bonds):
    with pytest.raises(ValueError):
        join_queries("CCO", bonds)


def test_no_search_for_unrepresentable_target_or_empty_join():
    assert join_queries("CCO", []) == []
    assert join_queries("*CC", [[1, 2]]) == []
    with pytest.raises(ValueError):
        join_queries("CC.O", [[0, 1]])
