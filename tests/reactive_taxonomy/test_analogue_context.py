"""Verify product-only context differences under an explicit core alignment."""

from __future__ import annotations

import json

import pytest

from reactive_taxonomy.analogue_context import compare_analogue_context


def _ring(**overrides):
    args = {
        "target_smiles": "Oc1cc(F)ccc1", "product_smiles": "Oc1cc(Cl)ccc1",
        "core_smiles": "c1ccccc1", "target_match": (1, 2, 3, 5, 6, 7),
        "product_match": (1, 2, 3, 5, 6, 7), "core_bonds": ((0, 1),),
    }
    return compare_analogue_context(**{**args, **overrides})


def test_change_adjacent_to_join_is_distinct_from_endpoint_change():
    result = _ring()
    assert result == json.loads(json.dumps(_ring(core_bonds=[[1, 0]])))
    assert result["ring_sizes_by_core_bond"] == [[6]]
    assert result["different_site_count"] == 1
    assert result["changes_adjacent_to_join"] and not result["changes_at_join"]
    assert result["join_environment_match"] and not result["ring_review"]
    change, = result["differences"]
    assert change["core_atom"] == 2 and change["distance_to_join"] == 1
    assert change["target_atom"] == change["product_atom"] == 3
    assert change["target"]["substituents"] == ["*F"]
    assert change["product"]["substituents"] == ["*Cl"]
    near = _ring(core_bonds=((1, 2),))
    assert near["changes_at_join"] and not near["join_environment_match"]
    assert not near["changes_adjacent_to_join"]
    far = _ring(core_bonds=((4, 5),))
    assert far["differences"][0]["distance_to_join"] == 2
    assert not far["changes_adjacent_to_join"] and not far["changes_at_join"]


def test_retain_symmetric_placements_and_input_index_order():
    # The alternative placement is intentionally worse and must not be silently realigned.
    alternate = _ring(product_match=[7, 6, 5, 3, 2, 1], core_bonds=[[5, 4], [3, 2]])
    assert alternate["target_bonds"] == [[3, 5], [6, 7]]
    assert alternate["product_bonds"] == [[1, 2], [3, 5]]
    assert alternate["different_site_count"] == 4
    assert alternate["changes_at_join"] and not alternate["join_environment_match"]
    same = _ring(product_smiles="c1cc(O)cc(F)c1", product_match=[2, 4, 5, 7, 0, 1])
    assert not same["differences"] and same["join_environment_match"]


def test_remote_group_change_at_endpoint_keeps_first_shell():
    result = _ring(
        target_smiles="COc1ccccc1", product_smiles="CCOc1ccccc1",
        target_match=(2, 3, 4, 5, 6, 7), product_match=(3, 4, 5, 6, 7, 8),
    )
    assert result["changes_at_join"] and result["join_environment_match"]
    difference, = result["differences"]
    assert difference["target"]["substituents"] == ["*OC"]
    assert difference["product"]["substituents"] == ["*OCC"]
    assert difference["immediate_environment_match"]


def test_geminal_branches_retain_multiplicity_and_explicit_attachment():
    result = _ring(
        target_smiles="CC1(C)CCCCC1", product_smiles="CC1CCCCC1", core_smiles="C1CCCCC1",
        target_match=[1, 3, 4, 5, 6, 7], product_match=[1, 2, 3, 4, 5, 6],
    )
    change, = result["differences"]
    assert change["target"]["substituents"] == ["*C", "*C"]
    assert change["target"]["hydrogen_count"] == 0
    assert change["product"]["hydrogen_count"] == 1
    assert not result["join_environment_match"]


def test_ring_carbonyl_changes_warn_even_outside_join():
    result = _ring(
        target_smiles="O=C1CCCCC1", product_smiles="C1CCCCC1", core_smiles="C1CCCCC1",
        target_match=list(range(1, 7)), product_match=list(range(6)), core_bonds=[[2, 3]],
    )
    assert result["join_environment_match"] and result["ring_review"]
    change, = result["differences"]
    assert change["target"]["ring_carbonyl"] and change["target"]["substituents"] == ["*=O"]
    assert not change["product"]["ring_carbonyl"]
    assert result["warnings"]


@pytest.mark.parametrize(("target", "product", "core", "stereo_type", "spec"), [
    ("C[C@H](O)F", "C[C@@H](O)F", "CC(O)F", "Atom_Tetrahedral", "Specified"),
    ("C[C@H](O)F", "CC(O)F", "CC(O)F", "Atom_Tetrahedral", "Unspecified"),
    ("C/C=C/C", "C/C=C\\C", "CC=CC", "Bond_Double", "Specified"),
    ("C/C=C/C", "CC=CC", "CC=CC", "Bond_Double", "Unspecified"),
])
def test_first_shell_does_not_claim_stereo_agreement(target, product, core, stereo_type, spec):
    result = compare_analogue_context(
        target_smiles=target, product_smiles=product, core_smiles=core,
        target_match=[0, 1, 2, 3], product_match=[0, 1, 2, 3], core_bonds=[[1, 2]],
    )
    assert result["stereo_review"] and result["warnings"]
    assert result["join_environment_match"] and result["ring_sizes_by_core_bond"] == [[]]
    source, = result["product_stereo"]
    proposed, = result["target_stereo"]
    assert source["type"] == stereo_type and source["specification"] == spec
    assert proposed["specification"] == "Specified" and proposed["label"] != source["label"]


def test_query_stereo_and_isotope_mismatches_cannot_be_forced():
    args = dict(target_match=[0, 1, 2, 3], product_match=[0, 1, 2, 3], core_bonds=[[1, 2]])
    with pytest.raises(ValueError):
        _ring(**args, target_smiles="C[C@H](O)F", product_smiles="C[C@@H](O)F", core_smiles="C[C@H](O)F")
    with pytest.raises(ValueError):
        _ring(**args, target_smiles="CC(O)F", product_smiles="[13CH3]C(O)F", core_smiles="CC(O)F")


@pytest.mark.parametrize("invalid", [
    {"target_match": [True, 2, 3, 5, 6, 7]}, {"target_match": [1, 1, 3, 5, 6, 7]},
    {"product_match": [1, 2, 3, 5, 6]}, {"product_match": [1, 2, 3, 5, 6, -1]},
    {"product_match": [1, 2, 5, 3, 6, 7]}, {"product_smiles": "Oc1cc(Cl)ccc1.O"},
    {"core_bonds": []}, {"core_bonds": [[0, 1], [1, 0]]}, {"core_bonds": [[0, 0]]},
    {"core_bonds": [[1, 6]]}, {"core_bonds": [[0, 3]]}, {"core_bonds": [[0, True]]},
    {"target_smiles": "Oc1cc(F)ccc1 alternative"}, {"core_smiles": "c1ccccc1 alternative"},
    {"product_smiles": "[OH:2]c1cc(Cl)ccc1"},
    {"product_smiles": "c1ccc2ccccc2c1", "product_match": [0, 1, 2, 3, 8, 9]},
])
def test_invalid_placements_or_fused_ring_mismatch_raise(invalid):
    with pytest.raises(ValueError):
        _ring(**invalid)
