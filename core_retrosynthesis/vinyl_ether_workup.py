"""Interpret a mapped aryl vinyl-ether coupling followed by ketone unmasking."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

from rdkit import Chem

from reactive_taxonomy.chemistry.reaction_smiles import split_reaction_fields
from reactive_taxonomy.chemistry.smarts_cache import compile_smarts


_VINYL_DONOR = "[CH2;D1]=[C;D3](-[O;D2;+0]-[C;X4])-[Sn]"
_ARYL_HALIDE = "[c]-[Cl,Br,I]"
_ARYL_KETONE = "[CH3;D1]-[C;D3](=[O;D1;+0])-[c]"
WORKUP_AUDIT_ID = "vinyl_ether_coupling_hydrolysis.v1"


@dataclass(frozen=True)
class VinylEtherWorkup:
    """Two hypothesized stages of one operation; map numbers link the intermediate."""

    carbonyl_oxygen_basis: str
    summary: str
    coupling_reaction_smiles: str
    hydrolysis_reaction_smiles: str
    audit_id: str = WORKUP_AUDIT_ID


def _fragment_smiles(graph: Chem.Mol, anchor: int) -> str:
    atoms = next(group for group in Chem.GetMolFrags(graph) if anchor in group)
    return Chem.MolFragmentToSmiles(graph, atomsToUse=atoms)


@lru_cache(maxsize=1024)
def assess_vinyl_ether_workup(reaction: str) -> VinylEtherWorkup | None:
    """Propose a staged reading of a uniquely mapped vinylstannane-to-aryl-ketone net.

    The exact mapped ketone must be recovered by just the two proposed edits.
    Oxygen isotope labels and ambiguous components require separate review.
    """
    if "Sn" not in reaction:
        return None
    fields = split_reaction_fields(reaction)
    if len(fields) != 3:
        return None
    left, _, right = fields
    reactants, product = Chem.MolFromSmiles(left), Chem.MolFromSmiles(right)
    if reactants is None or product is None:
        return None
    donor_query, aryl_query, ketone_query = (
        compile_smarts(smarts, validate=True) for smarts in (_VINYL_DONOR, _ARYL_HALIDE, _ARYL_KETONE)
    )
    atom = reactants.GetAtomWithIdx
    sites = [
        (vinyl, aryl, carbonyl_oxygen)
        for vinyl in reactants.GetSubstructMatches(donor_query)
        for aryl in reactants.GetSubstructMatches(aryl_query)
        for methyl, carbonyl, carbonyl_oxygen, aromatic in product.GetSubstructMatches(ketone_query)
        if all(atom(i).GetAtomMapNum() and atom(i).GetAtomMapNum() == product.GetAtomWithIdx(j).GetAtomMapNum()
               for i, j in ((vinyl[0], methyl), (vinyl[1], carbonyl), (aryl[0], aromatic)))
    ]
    if len(sites) != 1:
        return None
    (terminal, carbon, oxygen, alkyl, tin), (aryl, halide), carbonyl_oxygen = sites[0]
    groups = Chem.GetMolFrags(reactants)
    coupled = [group for group in groups if carbon in group or aryl in group]
    if len(coupled) != 2:
        return None
    other = [group for group in groups if group not in coupled]
    max_map = max(a.GetAtomMapNum() for a in (*reactants.GetAtoms(), *product.GetAtoms()))
    water_map = max_map + 1
    if other:
        if len(other) != 1 or len(other[0]) != 1:
            return None
        water = atom(other[0][0])
        if (water.GetAtomicNum(), water.GetTotalNumHs(), water.GetFormalCharge(), water.GetIsotope()) != (8, 2, 0, 0):
            return None
        water_map = water.GetAtomMapNum() or water_map
    source_o = atom(oxygen)
    product_o = product.GetAtomWithIdx(carbonyl_oxygen)
    if source_o.GetIsotope() or product_o.GetIsotope() or not source_o.GetAtomMapNum():
        return None
    inherited = source_o.GetAtomMapNum() == product_o.GetAtomMapNum()
    if not inherited and not (other and water_map == product_o.GetAtomMapNum()):
        return None

    edited = Chem.RWMol(reactants)
    edited.RemoveBond(carbon, tin)
    edited.RemoveBond(aryl, halide)
    edited.AddBond(carbon, aryl, Chem.BondType.SINGLE)
    intermediate = _fragment_smiles(edited, carbon)
    edited.RemoveBond(oxygen, alkyl)
    edited.GetBondBetweenAtoms(terminal, carbon).SetBondType(Chem.BondType.SINGLE)
    edited.GetBondBetweenAtoms(carbon, oxygen).SetBondType(Chem.BondType.DOUBLE)
    edited.GetAtomWithIdx(terminal).SetNumExplicitHs(3)
    edited.GetAtomWithIdx(oxygen).SetAtomMapNum(product_o.GetAtomMapNum())
    if _fragment_smiles(edited, carbon) != Chem.MolToSmiles(product):
        return None

    product_o.SetAtomMapNum(water_map)
    coupling_left = ".".join(Chem.MolFragmentToSmiles(reactants, atomsToUse=group) for group in coupled)
    water_smiles = f"[OH2:{water_map}]"
    summary = (
        "The net map assigns the ketone oxygen to the vinyl ether. Aqueous hydrolysis normally supplies "
        "the carbonyl oxygen from water." if inherited else
        "The net map proposes workup water as the ketone oxygen source."
    )
    return VinylEtherWorkup(
        "ether_oxygen_in_net_map" if inherited else "workup_water_in_net_map",
        summary + " Assess coupling and hydrolysis separately. Target-specific atom origin is unmeasured.",
        f"{coupling_left}>>{intermediate}", f"{intermediate}.{water_smiles}>>{Chem.MolToSmiles(product)}",
    )
