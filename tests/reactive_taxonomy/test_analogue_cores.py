"""Analogue queries preserve exact topology, draft coordinates and joint coverage."""

import json
from typing import Any

import pytest
from rdkit import Chem

from reactive_taxonomy import analogue_cores as cores
from reactive_taxonomy.analogue_cores import select_analogue_cores
from reactive_taxonomy.construction_sites import construction_sites
from reactive_taxonomy.fragment_search import compile_fragment_query, fragment_embeddings, validate_fragment_target


BIARYL = "COc1ccccc1-c2ccncc2F"
DRAFTS = [[(8, 7)], [], [(9, 10)]]


def test_draft_projection_keeps_empty_group_and_examines_other_regions() -> None:
    choices = select_analogue_cores(BIARYL, draft_joins=DRAFTS)
    first, second = choices[:2]
    assert first.covered_drafts == (0, 2)
    assert {(7, 8), (9, 10)} <= set(first.strategic_bonds)
    assert second.strategic_bonds != first.strategic_bonds
    assert len({c.core_smiles for c in choices}) == len(choices) == 4
    assert select_analogue_cores(BIARYL, limit=2, draft_joins=DRAFTS) == choices[:2]
    assert select_analogue_cores(BIARYL, draft_joins=[[], []]) == select_analogue_cores(BIARYL)
    assert json.loads(json.dumps(first.to_dict())) == first.to_dict()


@pytest.mark.parametrize("target", [
    "O=C1Cc2cc(F)ccc2N1", "COc1cccn1CCO", "CC1CC2CCC1C2", "C1CC2(CCN(C)CC2)CCC1O",
    "CCC[C@H](F)CNC", "CC/C=C/CCCO", "CC[n+]1ccccc1", "NCCCCCCO",
])
def test_all_queries_preserve_target_ring_systems_and_strategic_edges(target: str) -> None:
    mol = Chem.MolFromSmiles(target)
    result = select_analogue_cores(target)
    assert 1 <= len(result) <= 4
    for core in result:
        query = compile_fragment_query(core.core_smiles)
        assert validate_fragment_target(query, target).matches_target
        matches, capped = fragment_embeddings(query, mol)
        assert matches and not capped and len(matches) == core.alignment_count
        assert query.molecule.GetNumAtoms() == core.atom_count
        assert core.strategic_bonds and set(core.strategic_bonds) <= construction_sites(target).strategic
        for match in matches:
            for i in match:
                assert all(not b.IsInRing() or b.GetOtherAtomIdx(i) in match
                           for b in mol.GetAtomWithIdx(i).GetBonds())


def test_complete_lactam_and_n_substitution_survive_ring_selection() -> None:
    oxindole = select_analogue_cores("O=C1Cc2cc(F)ccc2N1")[0]
    assert oxindole.kind == "ring_system" and oxindole.core_smiles == "O=C1Cc2ccccc2N1"
    pyrrole = select_analogue_cores("COc1cccn1CCO")[0]
    assert pyrrole.core_smiles == "Cn1cccc1"
    assert not validate_fragment_target(compile_fragment_query(pyrrole.core_smiles), "c1cc[nH]c1").matches_target


def test_unique_local_query_covers_both_arms_of_each_acyclic_split() -> None:
    result = select_analogue_cores("NCCCCCCO")
    local = next(c for c in result if c.core_smiles == "CCCCCC")
    assert local.strategic_bonds == ((3, 4),)
    assert {e for q in result[:3] for e in q.strategic_bonds} == {(2, 3), (3, 4), (4, 5)}
    # An overlapping placement can make the central edge peripheral in another match.
    assert not any(c.core_smiles == "CCCCCC" for c in select_analogue_cores("CCCCCCC"))
    assert not select_analogue_cores("CCCCC")


@pytest.mark.parametrize("target,opposite", [
    ("CCC[C@H](F)CNC", "CCC[C@@H](F)CNC"),
    ("CC/C=C/CCCO", "CC/C=C\\CCCO"),
])
def test_retained_stereo_is_required_in_cropped_queries(target: str, opposite: str) -> None:
    choices = select_analogue_cores(target)
    assert any(q.atom_count < Chem.MolFromSmiles(target).GetNumAtoms() for q in choices)
    assert not any(validate_fragment_target(compile_fragment_query(q.core_smiles), opposite).matches_target
                   for q in choices)


def test_same_query_in_two_rings_recovers_all_positions_without_picking_one() -> None:
    target = "c1ccncc1Cc1ccncc1"
    query = select_analogue_cores(target)[0]
    assert query.alignment_count == 4
    assert len(query.strategic_bonds) == 12
    assert {(2, 3), (9, 10)} <= set(query.strategic_bonds)


def test_truncated_placements_cannot_support_a_core(monkeypatch: pytest.MonkeyPatch) -> None:
    policy = cores.fragment_search_policy()
    monkeypatch.setattr(cores, "fragment_search_policy", lambda: {**policy, "max_embeddings": 1})
    assert not select_analogue_cores("C1CCCCC1")


def test_reordered_smiles_preserve_choices_and_return_submitted_coordinates() -> None:
    mol = Chem.MolFromSmiles(BIARYL)
    alt = Chem.MolToSmiles(mol, canonical=False, rootedAtAtom=9)
    order = json.loads(mol.GetProp("_smilesAtomOutputOrder"))
    other_drafts = [[(order.index(i), order.index(j)) for i, j in group] for group in DRAFTS]
    choices = select_analogue_cores(BIARYL, draft_joins=DRAFTS)
    other = select_analogue_cores(alt, draft_joins=other_drafts)
    for a, b in zip(choices, other, strict=True):
        assert (a.core_smiles, a.covered_drafts) == (b.core_smiles, b.covered_drafts)
        assert set(a.strategic_bonds) == {tuple(sorted((order[i], order[j]))) for i, j in b.strategic_bonds}


@pytest.mark.parametrize("smiles", ["", "C.C", "C*", "[CH3]", "C" * 145, "C name", "[CH4:1]", "C~C"])
def test_invalid_targets_rejected(smiles: str) -> None:
    with pytest.raises(ValueError):
        select_analogue_cores(smiles)


@pytest.mark.parametrize("drafts", [None, [None], [[(1, True)]], [[(1, 1)]], [[(-1, 0)]], [[(0, 2)]]])
def test_invalid_draft_coordinates_rejected(drafts: Any) -> None:
    with pytest.raises(ValueError):
        select_analogue_cores(BIARYL, draft_joins=drafts)


@pytest.mark.parametrize("limit", [True, 5, 0])
def test_invalid_limit_rejected(limit: int) -> None:
    with pytest.raises(ValueError):
        select_analogue_cores(BIARYL, limit=limit)
