"""Isomeric graph identities for individual materials in molecular SMILES and CXSMILES."""

from collections.abc import Iterable
from functools import reduce
import re

from rdkit import Chem

from .rdkit_utils import parse_smiles

_RELATIVE_GROUP = re.compile(r"(?:\||,)(?:&\d+|o\d+):(\d+(?:,\d+)*)")


def concrete_material_side(smiles: str) -> bool:
    """Require a complete SMILES side, disallowing names, dummy atoms and empty components.

    Only stereo groups are accepted as CX extensions for exact material matching.
    The ordinary RDKit parser can otherwise silently accept a trailing molecule name.
    """
    if not isinstance(smiles, str) or not smiles.isascii() or not smiles.isprintable():
        return False
    plain, sep, extension = smiles.partition("|")
    if sep and not re.fullmatch(r"(?:a|o\d+|&\d+):\d+(?:,(?:(?:a|o\d+|&\d+):)?\d+)*\|", extension):
        return False
    raw = plain.rstrip() if sep else plain
    if not raw or any(c.isspace() or c in "*~" for c in raw) or not all(raw.split(".")):
        return False
    mol = parse_smiles(smiles)
    return bool(mol and not mol.HasProp("_Name") and all(a.GetAtomicNum() for a in mol.GetAtoms()))


def _material_smiles(mol: Chem.Mol) -> str:
    """Keep enhanced stereo groups, while excluding coordinates and display metadata."""
    if any(group.GetGroupType() != Chem.StereoGroupType.STEREO_ABSOLUTE for group in mol.GetStereoGroups()):
        return Chem.MolToCXSmiles(mol, Chem.SmilesWriteParams(), Chem.CXSmilesFields.CX_ENHANCEDSTEREO)
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)


def canonical_molecule_components(smiles: str, *, sort: bool = True) -> tuple[str, ...] | None:
    """Identify map-free components without converting a racemate into one enantiomer.

    CXSMILES atom numbers refer to the whole submitted side. A stereo group that
    relates different disconnected materials cannot be represented on separate cards.
    """
    value = smiles.strip() if isinstance(smiles, str) else ""
    if not value or ("|" in value and (value.count("|") != 2 or not value.endswith("|"))):
        return None
    mol = Chem.MolFromSmiles(value)
    if mol is None:
        return None
    if "|" in value:
        # RDKit can silently discard a group member with an invalid atom index.
        declared = sorted(indices.count(",") + 1 for indices in _RELATIVE_GROUP.findall(value))
        observed = sorted(len(group.GetAtoms()) + len(group.GetBonds()) for group in mol.GetStereoGroups()
                          if group.GetGroupType() != Chem.StereoGroupType.STEREO_ABSOLUTE)
        if declared != observed:
            return None
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    membership: list[int] = []
    fragments = Chem.GetMolFrags(mol, asMols=True, frags=membership)
    for group in mol.GetStereoGroups():
        if group.GetGroupType() == Chem.StereoGroupType.STEREO_ABSOLUTE:
            continue
        members = {membership[atom.GetIdx()] for atom in group.GetAtoms()}
        members.update(membership[bond.GetBeginAtomIdx()] for bond in group.GetBonds())
        if len(members) > 1:
            return None
    parts = tuple(_material_smiles(fragment) for fragment in fragments)
    return tuple(sorted(parts)) if sort else parts


def join_molecule_components(smiles: Iterable[str]) -> str:
    """Serialize separately specified components with correct whole-side CX atom indices."""
    values = tuple(smiles)
    if len(values) < 2 or not any("|" in value for value in values):
        return ".".join(values)
    molecules = [Chem.MolFromSmiles(value) for value in values]
    if any(mol is None for mol in molecules):
        raise ValueError("Cannot combine invalid molecular structures")
    return _material_smiles(reduce(Chem.CombineMols, molecules))


def canonical_material_side(smiles: str) -> str | None:
    """Return a complete canonical reaction side for exact evidence attribution."""
    parts = canonical_molecule_components(smiles)
    return join_molecule_components(parts) if parts else None
