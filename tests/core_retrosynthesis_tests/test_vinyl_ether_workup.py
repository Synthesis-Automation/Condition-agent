"""Regression cases for atom origin in an aryl vinylation and aqueous workup."""

import pytest
from rdkit import Chem

from core_retrosynthesis.vinyl_ether_workup import assess_vinyl_ether_workup


DONOR = "[CH2:1]=[C:2]([O:3][CH2:4][CH3:5])[Sn:6]([CH3:7])([CH3:8])[CH3:9]"
RING = "[c:10]1[cH:12][cH:13][cH:14][cH:15][cH:16]1"
HALIDE = f"[Br:11]{RING}"
KETONE = f"[CH3:1][C:2](=[O:3]){RING}"
ENOL = f"[CH2:1]=[C:2]([O:3][CH2:4][CH3:5]){RING}"
NET = f"{DONOR}.{HALIDE}>>{KETONE}"


def test_workup_hypotheses_preserve_intermediate_and_mapped_oxygen():
    workup = assess_vinyl_ether_workup(NET)
    assert workup.carbonyl_oxygen_basis == "ether_oxygen_in_net_map"
    coupling_left, intermediate = workup.coupling_reaction_smiles.split(">>")
    hydrolysis_left, product = workup.hydrolysis_reaction_smiles.split(">>")
    assert Chem.MolToSmiles(Chem.MolFromSmiles(coupling_left)) == Chem.MolToSmiles(Chem.MolFromSmiles(f"{DONOR}.{HALIDE}"))
    assert intermediate == Chem.MolToSmiles(Chem.MolFromSmiles(ENOL))
    assert hydrolysis_left == intermediate + ".[OH2:17]"
    assert product == Chem.MolToSmiles(Chem.MolFromSmiles(KETONE.replace("[O:3]", "[O:17]")))
    assert assess_vinyl_ether_workup(workup.coupling_reaction_smiles) is None
    assert assess_vinyl_ether_workup(workup.hydrolysis_reaction_smiles) is None

    water_net = f"[OH2:20].{HALIDE}.{DONOR}>>{KETONE.replace('[O:3]', '[O:20]')}"
    other = assess_vinyl_ether_workup(water_net)
    assert other.carbonyl_oxygen_basis == "workup_water_in_net_map"
    assert other.hydrolysis_reaction_smiles == workup.hydrolysis_reaction_smiles.replace(":17]", ":20]")


@pytest.mark.parametrize("reaction", [
    f"{DONOR}.{HALIDE}>>{ENOL}",
    f"{DONOR}.{HALIDE}>>{KETONE.replace('[cH:12]', '[c:12](F)')}",
    f"{DONOR}.{HALIDE}>>{KETONE.replace('=[O:3]', '=[18O:3]')}",
    f"{DONOR}.{HALIDE}.[CH3:20][OH:21]>>{KETONE.replace('[O:3]', '[O:21]')}",
    f"{DONOR}.{HALIDE}>>{KETONE.replace('=[O:3]', '=[O:20]')}",
    "CCOC=C.Brc1ccccc1>>CC(=O)c1ccccc1",
])
def test_unmatched_transfers_and_isotopes_do_not_generate_stages(reaction):
    assert assess_vinyl_ether_workup(reaction) is None
