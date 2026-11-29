"""Identify mapped alkane C–H donors in formal ester-to-ketone substitutions."""

from functools import lru_cache

from rdkit import Chem

from .reaction_smiles import split_reaction_fields
from .smarts_cache import compile_smarts


ACYL_DONOR_AUDIT_ID = "alkane_acyl_donor.v1"
_ESTER = "[CX3](=[OX1])(-[#6])-[OX2]-[#6]"
_KETONE = "[CX3](=[OX1])(-[#6])-[#6]"


@lru_cache(maxsize=4096)
def alkane_acyl_donors(mapped_reaction: str) -> frozenset[str]:
    """Return alkane structures with the carbon that replaces ester oxygen marked.

    Require a neutral, saturated, acyclic hydrocarbon donating a C–H site on
    a distinct component. The acyl carbon, carbonyl oxygen and retained carbon
    substituent must have matching atom maps on both sides. Organometallics,
    carbanions and activated carbon donors fall outside this narrow audit.
    """
    fields = split_reaction_fields(mapped_reaction)
    if len(fields) != 3:
        return frozenset()
    reactants = Chem.MolFromSmiles(fields[0])
    if reactants is None:
        return frozenset()
    donor_sites = {}
    for component in Chem.GetMolFrags(reactants, asMols=True, sanitizeFrags=False):
        atoms = list(component.GetAtoms())
        if not all(
            atom.GetAtomicNum() in (1, 6) and not atom.GetFormalCharge()
            and not atom.GetNumRadicalElectrons() and not atom.IsInRing()
            and (atom.GetAtomicNum() == 1 or atom.GetHybridization() == Chem.HybridizationType.SP3)
            for atom in atoms
        ):
            continue
        for atom in atoms:
            number = atom.GetAtomMapNum()
            atom.SetAtomMapNum(0)
            if number and atom.GetAtomicNum() == 6 and atom.GetTotalNumHs(includeNeighbors=True):
                donor_sites[number] = (component, atom)
    if not donor_sites:
        return frozenset()
    esters = {
        tuple(reactants.GetAtomWithIdx(i).GetAtomMapNum() for i in match[:3])
        for match in reactants.GetSubstructMatches(compile_smarts(_ESTER, validate=True))
    }
    if not esters:
        return frozenset()
    product = Chem.MolFromSmiles(fields[2])
    if product is None:
        return frozenset()
    donors = set()
    for match in product.GetSubstructMatches(compile_smarts(_KETONE, validate=True)):
        carbonyl, oxygen, first, second = (product.GetAtomWithIdx(i).GetAtomMapNum() for i in match)
        if not all((carbonyl, oxygen, first, second)):
            continue
        for retained, incoming in ((first, second), (second, first)):
            if (carbonyl, oxygen, retained) in esters and incoming in donor_sites:
                component, atom = donor_sites[incoming]
                atom.SetAtomMapNum(1)
                donors.add(Chem.MolToSmiles(component))
                atom.SetAtomMapNum(0)
    return frozenset(donors)
