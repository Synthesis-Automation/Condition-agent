"""Candidate join sets require consensus, exact handoffs and preserved uncertainty."""

import json

import pytest
from rdkit import Chem

from reactive_taxonomy import route_joins
from reactive_taxonomy.route_joins import trace_route_joins


def test_checked_maps_win_and_atom_numbers_are_local_to_each_reaction() -> None:
    result = trace_route_joins([
        "[NH3:7].[Br:2][CH2:3][CH3:4]>>[NH2:7][CH2:3][CH3:4]",
        "[CH3:4][CH2:8][NH2:3].[CH3:9][Br:1]>>[CH3:9][NH:3][CH2:8][CH3:4]",
    ], "CNCC")
    assert result.status == "complete"
    assert result.target_smiles == "CCNC"
    assert all(s.resolved and s.joins[0].basis == "supplied_mapping" for s in result.steps)
    assert [s.joins[0].target_bonds for s in result.steps] == [((1, 2),), ((2, 3),)]
    data = result.to_dict()
    assert data == json.loads(json.dumps(data))
    assert data["steps"][0]["joins"][0]["product_bonds"] == [[1, 2]]


def test_mapped_origin_can_override_a_zero_cut_skeleton_match() -> None:
    reaction = "[CH3:1][Br:2].[CH3:3][OH:4]>>[CH3:1][OH:4]"
    result = trace_route_joins([reaction], "CO")
    assert result.steps[0].joins[0].target_bonds == ((0, 1),)
    unmapped = trace_route_joins(["CBr.CO>>CO"], "CO")
    assert unmapped.status == "partial" and not unmapped.steps[0].joins


@pytest.mark.parametrize(("reaction", "target"), [
    ("[CH3:1][Br:1].[NH3:3]>>[CH3:1][NH2:3]", "CN"),
    ("[CH3:1][Br:2].[NH3:3]>>[CH3:1][NH2:2]", "CN"),
    ("[CH3:1][Br:2].N>>[CH3:1]N", "CN"),
    ("[CH3:1][CH2:2][CH2:3][OH:4]>>[CH3:3][CH2:2][CH:1]=[O:4]", "CCC=O"),
])
def test_bad_maps_never_fall_back_to_guessed_cuts(reaction: str, target: str) -> None:
    result = trace_route_joins([reaction], target)
    assert result.status == "indeterminate"
    assert not result.steps[0].resolved and not result.steps[0].joins
    assert "MAP_UNRESOLVED" in result.steps[0].warnings


def test_unmapped_convergent_branches_and_serialization_invariance() -> None:
    first = trace_route_joins([
        "BrCC.N>>CCN", "OC(=O)CBr.S>>SCC(=O)O", "CCN.OC(=O)CS>>CCNC(=O)CS",
    ], "CCNC(=O)CS")
    second = trace_route_joins([
        "N.CCBr>>NCC", "S.BrCC(=O)O>>OC(=O)CS", "SCC(=O)O.NCC>>SCC(=O)NCC",
    ], "SCC(=O)NCC")
    assert first == second and first.status == "partial"
    assert [s.joins[0].target_bonds for s in first.steps] == [((1, 2),), ((5, 6),), ((2, 3),)]
    assert all(s.resolved and s.joins[0].basis == "graph_hypothesis" for s in first.steps)


def test_same_piperidine_product_but_different_bond_pairs() -> None:
    ester = "COC(=O)C1CCN(C)CC1"
    acid = "CN1CCC(C(=O)O)CC1"
    for precursors, element in [
        ("ClCCN(CCCl)C.CC(=O)OC", "C"),
        ("O=CCC(C(=O)OC)CC=O.CN", "N"),
    ]:
        trace = trace_route_joins([precursors + ">>" + ester, ester + ">>" + acid], acid)
        first, second = trace.steps
        assert first.resolved and second.resolved and not second.joins
        join, = first.joins
        assert join.basis == "graph_hypothesis"
        assert join.pairing_ambiguous
        for smiles, bonds in [(first.product_smiles, join.product_bonds),
                              (trace.target_smiles, join.target_bonds)]:
            assert len(bonds) == 2
            mol = Chem.MolFromSmiles(smiles)
            center, = set(bonds[0]) & set(bonds[1])
            assert mol.GetAtomWithIdx(center).GetSymbol() == element
            assert all(mol.GetBondBetweenAtoms(*pair).IsInRing() for pair in bonds)


def test_distinct_aryl_ketone_assembly_despite_shared_biaryl_join() -> None:
    target = "COc1ccc(-c2ccsc2C(=O)c2cccc(F)c2)cc1"
    aldehyde = "COc1ccc(-c2ccsc2C=O)cc1"
    alcohol = "COc1ccc(-c2ccsc2C(O)c2cccc(F)c2)cc1"
    ketone = "O=C(c1cccc(F)c1)c1sccc1Br"
    aryl = "COc1ccc(B(O)O)cc1"
    first = trace_route_joins([
        f"O=Cc1sccc1Br.{aryl}>>{aldehyde}", f"{aldehyde}.Fc1cccc([Mg]Br)c1>>{alcohol}",
        f"{alcohol}>>{target}",
    ], target)
    second = trace_route_joins([
        f"Brc1ccsc1.O=C(Cl)c1cccc(F)c1>>{ketone}", f"{ketone}.{aryl}>>{target}",
    ], target)
    assert all(s.resolved for s in first.steps + second.steps)
    assert not first.steps[2].joins
    assert first.steps[0].joins[0].target_bonds == second.steps[1].joins[0].target_bonds
    assert first.steps[1].joins[0].target_bonds == ((11, 13),)
    assert second.steps[0].joins[0].target_bonds == ((10, 11),)
    assert second.steps[0].joins[0].product_bonds == ((1, 9),)


def test_aromaticity_and_bond_order_change_are_not_new_adjacencies() -> None:
    result = trace_route_joins(["C1CCCCC1>>c1ccccc1"], "c1ccccc1")
    assert result.steps[0].resolved and not result.steps[0].joins
    assert "AROMATICITY_CHANGE_IN_HYPOTHESIS" in result.steps[0].warnings
    oxidation = trace_route_joins(["[CH3:1][OH:2]>>[CH2:1]=[O:2]"], "C=O")
    assert oxidation.status == "complete" and not oxidation.steps[0].joins


def test_consensus_excludes_lost_joins_and_withholds_alternative_placements() -> None:
    cleavage = trace_route_joins(["CCBr.N>>CCN", "CCN>>CC"], "CC")
    assert cleavage.steps[0].resolved and not cleavage.steps[0].joins
    symmetric = trace_route_joins(["CCBr.N>>CCN", "CCN.CCBr>>CCNCC"], "CCNCC")
    first, second = symmetric.steps
    assert "AMBIGUOUS_FORMATION_SITES" in second.warnings
    assert "AMBIGUOUS_TARGET_PROJECTION" in first.warnings
    assert not any(s.resolved or s.joins for s in symmetric.steps)


def test_missing_terminal_origin_is_not_a_formation_or_an_atom_map() -> None:
    trace = trace_route_joins(["CCBr.N>>CCN", "CCN>>CCNCl"], "CCNCl")
    first, second = trace.steps
    assert first.joins[0].target_bonds == ((1, 2),)
    assert first.joins[0].basis == "graph_hypothesis"
    assert not second.resolved and not second.joins
    assert "TERMINAL_ATOM_ORIGIN_UNKNOWN" in second.warnings


@pytest.mark.parametrize(("reaction", "target"), [
    ("CCBr.N>>CCCN", "CCCN"),
    ("[13CH3]Br.N>>CN", "CN"),
    ("C.C.C.C>>CCCC", "CCCC"),
])
def test_missing_atoms_isotope_mismatch_and_cut_limit_withhold_joins(reaction: str, target: str) -> None:
    result = trace_route_joins([reaction], target)
    assert result.status == "indeterminate"
    assert not result.steps[0].joins and "NO_SKELETON_COVER" in result.steps[0].warnings


@pytest.mark.parametrize(("steps", "target"), [
    (["CCBr.N>>CCN", "CBr.O>>CO"], "CO"),
    (["CCBr.N>>CCN"], "CCO"),
    (["CCBr.N>>CCN.Cl"], "CCN.Cl"),
    (["C>>C1"], "CO"),
    (["C[C@H](F)CBr.N>>C[C@H](F)CN"], "C[C@@H](F)CN"),
])
def test_invalid_or_mismatched_draft_cannot_be_compared(steps: list[str], target: str) -> None:
    result = trace_route_joins(steps, target)
    assert result.status == "invalid" and not result.steps


def test_excess_embeddings_never_establish_consensus(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(route_joins, "_MAX_FITS", 1)
    result = trace_route_joins(["ClCCCCl.CN>>CN1CCC1"], "CN1CCC1")
    assert result.status == "indeterminate" and not result.steps[0].joins
    assert "JOIN_EMBEDDING_LIMIT" in result.steps[0].warnings


def test_impossible_cover_abstains_before_enumerating_cuts(monkeypatch: pytest.MonkeyPatch) -> None:
    target = "C" * 24
    inputs = ".".join(["CCCCCC"] * 4)
    monkeypatch.setattr(route_joins, "_embeddings", lambda *_: pytest.fail("unnecessary embeddings"))
    result = trace_route_joins([f"{inputs}>>{target}"], target)
    assert result.status == "indeterminate"
    assert not result.steps[0].joins
