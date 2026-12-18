"""Positive, negative and ambiguous evidence for structural route checks."""

import json

import pytest

from reactive_taxonomy.route_consistency import check_route_consistency


def codes(rx: str) -> set[str]:
    return {f.code for f in check_route_consistency([rx]).findings}


def test_branches_cross_step_map_renumbering_and_component_order() -> None:
    report = check_route_consistency([
        "BrCC.N>>CCN", "CCO>>CC=O", "O=CC.[NH2:7]CC>>CCNCC",
    ], target_smiles="CCNCC")
    assert report.steps[2].depends_on == (1, 2)
    assert report.target_match == "exact"
    assert report.steps[2].mapping_status == "incomplete_product_origins"
    assert report.ranking_impact == "none"
    assert json.loads(json.dumps(report.to_dict()))["schema_version"] == "route_consistency.v1"


def test_whole_salt_and_duplicate_multiplicity() -> None:
    report = check_route_consistency(["CO>>C[O-].[Na+]", "[Na+].C[O-].CBr>>COC"])
    assert report.status == "no_findings"
    report = check_route_consistency(["CO>>C[O-].[Na+]", "[Na+].CBr>>CCl"])
    assert report.findings[0].code == "UNLINKED_INTERMEDIATE"
    report = check_route_consistency(["CC>>C.C", "C>>ClC"])
    assert report.findings[0].code == "UNLINKED_INTERMEDIATE"


@pytest.mark.parametrize("target", ["CCC", "C[C@@H](F)Cl", "C[13C@H](F)Cl", "C[C@H](F)Cl.[K+]"])
def test_strict_final_identity(target: str) -> None:
    report = check_route_consistency(["CC(F)Cl>>C[C@H](F)Cl"], target_smiles=target)
    assert report.target_match == "mismatch"
    assert "TARGET_MISMATCH" in {f.code for f in report.findings}


def test_invalid_structure_does_not_cascade() -> None:
    result = check_route_consistency(["C>>CO", "CO>>CC1"], target_smiles="CCO")
    assert result.status == "invalid" and result.target_match == "unavailable"
    assert [f.code for f in result.findings] == ["INVALID_STRUCTURE"]
    for bad in ["CC", ">>C", "CC>>", "CC>>C name", "C*>>CO", "CC>bad>CC", "CC>>[CH5]"]:
        assert check_route_consistency([bad]).status == "invalid"
    assert check_route_consistency(["C>>CO"], target_smiles="C1").target_match == "invalid"


@pytest.mark.parametrize("bad", ["CC>>CC", [], [1], ["C>>C"] * 101, ["C" * 12001]])
def test_bad_request(bad: object) -> None:
    with pytest.raises(ValueError):
        check_route_consistency(bad)


def test_carbon_accounting_and_internal_carbon_bypass() -> None:
    report = check_route_consistency(["CC>>CCC", "CCC>C>CCCC"])
    assert [f.severity for f in report.findings] == ["review", "notice"]
    assert codes("CCO>>CC=O") == set()
    assert codes("CC(=O)O>>C") == set()
    assert "SKELETAL_CARBON_LOSS" in codes("O=C1CCCCC1>>OC1CCCC1")
    assert "SKELETAL_CARBON_LOSS" in codes("CCCO>>CCO")
    assert "SKELETAL_CARBON_LOSS" not in codes("CCOC>>CCO")


def test_ring_topology_without_making_an_atom_assignment() -> None:
    assert "RING_SIZE_REPLACED" in codes("C1CCCC1.C=O>>C1CCCCC1")
    assert "RING_GRAPH_CHANGED" in codes("n1cnccc1>>n1ccncc1")
    assert "RING_SUBSTITUTION_MOVED" in codes("Cc1ccccc1F>>Cc1ccc(F)cc1")
    assert "RING_SUBSTITUTION_MOVED" not in codes("Cc1ccccc1F>>Clc1ccccc1C")
    assert not codes("c1ccccc1Br.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1")
    assert not codes("NCCCCBr>>N1CCCC1")
    assert not codes("OC1CCCCC1>>O=C1CCCCC1")


def test_mapped_bonds_and_separated_transformations() -> None:
    rx = "[OH:1][CH2:2]CC[CH2:3][OH:4]>>[O:1]=[CH:2]CC[CH:3]=[O:4]"
    assert "MAP_UNRESOLVED" in codes(rx)
    full = rx.replace("CC", "[CH2:5][CH2:6]")
    report = check_route_consistency([full])
    assert [f.code for f in report.findings] == ["SEPARATE_EDIT_SITES"]
    assert [x.atom_maps for x in report.steps[0].mapped_bond_changes] == [(1, 2), (3, 4)]
    assert {x.change_type for x in report.steps[0].mapped_bond_changes} == {"order_changed"}
    assert codes("[CH3:1][Br:3].[OH-:2]>>[CH3:1][OH:2]") == set()


@pytest.mark.parametrize("rx", [
    "[CH3:1][Br:1]>>[CH4:1]", "[CH3:1][Br:2]>>[CH3:1][OH:2]",
    "[13CH4:1]>>[CH4:1]", "[CH3:1]O>>[CH3:1][OH:2]",
    "[CH3:1]O>[NH3:1]>[CH4:1]",
])
def test_bad_maps_never_license_stereo_or_bond_claims(rx: str) -> None:
    report = check_route_consistency([rx])
    assert [f.code for f in report.findings] == ["MAP_UNRESOLVED"]
    assert not report.steps[0].mapped_bond_changes


def test_stereo_reversal_and_missing_correspondence() -> None:
    rx = "F[C@H](Cl)Br>>F[C@@H](Cl)Br"
    assert "RETAINED_CENTER_INVERSION" in codes(rx)
    assert not codes("F[C@H](Cl)Br>>Cl[C@@H](F)Br")
    assert not codes("F[C@H](Cl)Br>>FC(Cl)Br")
    partial = rx.replace("F", "[F:1]")
    assert codes(partial) == {"MAP_UNRESOLVED"}


def test_hidden_chain_growth_when_another_group_departs() -> None:
    assert "CARBON_BLOCK_GROWTH" in codes("CCOC(=O)CCC.O>>O=C(O)CCCC")
    assert not codes("CCOC(=O)CCC.O>>O=C(O)CCC")
    assert not codes("CCBr.C[Mg]Br>>CCC")


def test_alkene_with_retained_ligands() -> None:
    assert "RETAINED_ALKENE_REVERSAL" in codes("F/C=C/Br>>F/C=C\\Br")
    assert not codes("F/C=C/Br>>Br/C=C/F")
    assert not codes("F/C=C/Br>>FC=CBr")


def test_product_may_specify_a_center_left_open_by_target() -> None:
    rx = ["CC(F)C(Cl)Br>>C[C@H](F)[C@@H](Cl)Br"]
    assert check_route_consistency(rx, target_smiles="CC(F)C(Cl)Br").target_match == "more_specific_stereo"
    assert check_route_consistency(rx, target_smiles="C[C@H](F)C(Cl)Br").target_match == "more_specific_stereo"
    assert check_route_consistency(rx, target_smiles="C[C@@H](F)C(Cl)Br").target_match == "mismatch"
    assert check_route_consistency(["FC=CF>>FC=CF"], target_smiles="F/C=C/F").target_match == "mismatch"
    assert check_route_consistency(["FC=CF>>F/C=C/F"], target_smiles="FC=CF").target_match == "more_specific_stereo"


@pytest.mark.parametrize(("draft", "valid", "direction"), [
    ("CC(=O)NCCCCc1ccccc1>>NCCCc1ccccc1", "CC(=O)NCCCCc1ccccc1>>NCCCCc1ccccc1", "loss"),
    ("COc1ccccc1CC>>Oc1ccccc1CCC", "COc1ccccc1CC>>Oc1ccccc1CC", "growth"),
    ("CCOc1ccccc1CC>>Oc1ccccc1CCC", "CCOc1ccccc1CC>>Oc1ccccc1CC", "growth"),
    ("CCCc1ccc(OCC(C)(C)C)cc1>>CCCCc1ccc(O)cc1",
     "CCCc1ccc(OCC(C)(C)C)cc1>>CCCc1ccc(O)cc1", "growth"),
    ("OCc1cccc(OCc2ccccc2)c1>>OCCc1cccc(O)c1",
     "OCc1cccc(OCc2ccccc2)c1>>OCc1cccc(O)c1", "growth"),
])
def test_carbon_changes_during_group_loss(draft: str, valid: str, direction: str) -> None:
    assert not codes(valid)
    result = check_route_consistency([draft])
    if direction == "growth":
        assert codes(draft).intersection({"ADDITIONAL_SKELETAL_EDIT", "CARBON_BLOCK_GROWTH"})
    else:
        assert any(direction in f.message for f in result.findings)


def test_labeled_ring_attachments_cannot_hide_behind_symmetry() -> None:
    assert "RING_SUBSTITUTION_MOVED" in codes("Cc1c(F)cc(Cl)cc1>>Cc1cc(F)c(Cl)cc1")
    assert not codes("Cc1c(F)cc(Cl)cc1>>Cc1c(Br)cc(Cl)cc1")


def test_stereo_single_cut_distinguishes_multiple_ligand_embeddings() -> None:
    source = "CCOC[C@H](F)COCc1ccccc1"
    assert codes(source + ">>CCOC[C@H](F)CO") == set()
    result = check_route_consistency([source + ">>CCOC[C@@H](F)CO"])
    assert any(f.basis == "inferred_single_cleavage" for f in result.findings)


def test_hidden_insertion_when_departing_group_was_the_largest_fragment() -> None:
    rx = "CCCOCCc1ccccc1>>CCCCO"
    hit, = check_route_consistency([rx]).findings
    assert hit.code == "ADDITIONAL_SKELETAL_EDIT"
    assert hit.severity == "notice" and "insertion" in hit.message
    assert not codes("CCCOCCc1ccccc1>>CCCO")
