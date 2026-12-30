"""Graph-anchored partners and exact reconstruction of screened aryl C–N joins."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold


@dataclass(frozen=True, order=True)
class Site:
    """Canonical precursor with a marker on the specific reacting atom."""

    smiles: str
    marked: str


@lru_cache(maxsize=50000)
def molecule(smiles: str) -> Chem.Mol:
    """Cache unmapped structures. Callers must copy before editing."""
    mol = Chem.MolFromSmiles(smiles)
    if not mol or not mol.GetNumAtoms():
        raise ValueError("Invalid molecule")
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    return mol


def site(mol: Chem.Mol, index: int) -> Site:
    """Preserve stereo and collapse symmetry-equivalent choices."""
    marked = Chem.Mol(mol)
    marked.GetAtomWithIdx(index).SetAtomMapNum(1)
    return Site(Chem.MolToSmiles(mol), Chem.MolToSmiles(marked))


def _make_product(a: Chem.Mol, b: Chem.Mol, carbon: int, leaving: int, nitrogen: int) -> str:
    product = Chem.RWMol(Chem.CombineMols(a, b))
    idx = a.GetNumAtoms() + nitrogen
    n = product.GetAtomWithIdx(idx)
    if n.GetNumExplicitHs():
        n.SetNumExplicitHs(n.GetNumExplicitHs() - 1)
    product.AddBond(carbon, idx, Chem.BondType.SINGLE)
    product.RemoveAtom(leaving)
    if Chem.SanitizeMol(product, catchErrors=True):
        return ""
    Chem.AssignStereochemistry(product, cleanIt=True, force=True)
    return Chem.MolToSmiles(product)


@lru_cache(maxsize=16000)
def reconstruct(aryl: str, amine: str, target: str) -> tuple[Site, Site] | None:
    """Require one site pair consistent with the assay target. No outcome inference."""
    a, b, p = map(molecule, (aryl, amine, target))
    if any(len(Chem.GetMolFrags(m)) != 1 for m in (a, b, p)):
        return None
    expected = Chem.MolToSmiles(p)
    candidates = set()
    for hal in a.GetAtoms():
        if hal.GetAtomicNum() not in (9, 17, 35, 53) or hal.GetDegree() != 1:
            continue
        carbon = hal.GetNeighbors()[0]
        if carbon.GetAtomicNum() != 6 or not carbon.GetIsAromatic():
            continue
        for n in b.GetAtoms():
            if n.GetAtomicNum() != 7 or n.GetFormalCharge() or not n.GetTotalNumHs():
                continue
            if _make_product(a, b, carbon.GetIdx(), hal.GetIdx(), n.GetIdx()) == expected:
                candidates.add((site(a, carbon.GetIdx()), site(b, n.GetIdx())))
    return next(iter(candidates)) if len(candidates) == 1 else None


@lru_cache(maxsize=20000)
def environment(marked: str) -> dict[str, int]:
    """Inspectable per-site features including short paths, ring context and crowding."""
    mol = Chem.MolFromSmiles(marked)
    centers = [a for a in mol.GetAtoms() if a.GetAtomMapNum()]
    if len(centers) != 1:
        raise ValueError("Expected one site marker")
    center = centers[0]
    idx = center.GetIdx()
    out = {
        "site_H": center.GetTotalNumHs(),
        "in_ring": int(center.IsInRing()),
        "aromatic": int(center.GetIsAromatic()),
        "size": mol.GetNumHeavyAtoms(),
    }
    rings = [r for r in mol.GetRingInfo().AtomRings() if idx in r]
    out["ring_size"] = min(map(len, rings), default=0)
    out["ring_N"] = sum(
        mol.GetAtomWithIdx(i).GetAtomicNum() == 7 for i in set().union(*rings) - {idx}
    )
    for a in center.GetNeighbors():
        name = a.GetSymbol()
        if a.GetIsAromatic():
            name += "_ar"
        key = "adjacent_" + name
        out[key] = out.get(key, 0) + 1
        if a.GetAtomicNum() == 6 and a.GetDegree() >= 3:
            out["branched_neighbor"] = out.get("branched_neighbor", 0) + 1
    distances = Chem.GetDistanceMatrix(mol)[idx]
    for a in mol.GetAtoms():
        d = int(distances[a.GetIdx()])
        if d == 0:
            continue
        name = a.GetSymbol() + ("_ar" if a.GetIsAromatic() else "")
        key = (f"d{d}_" if d <= 3 else "remote_") + name
        out[key] = out.get(key, 0) + 1
    return out


def scaffold(smiles: str) -> str:
    """Hold all acyclic molecules together."""
    return MurckoScaffold.MurckoScaffoldSmiles(mol=molecule(smiles)) or "acyclic"


@lru_cache(maxsize=2048)
def _reacting(site: Site) -> tuple[Chem.Mol, int]:
    mol = Chem.MolFromSmiles(site.marked)
    (idx,) = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomMapNum() == 1]
    mol.GetAtomWithIdx(idx).SetAtomMapNum(0)
    if Chem.MolToSmiles(mol) != site.smiles:
        raise ValueError("Mismatched site and structure")
    return mol, idx


@lru_cache(maxsize=10000)
def screened_product(aryl: Site, amine: Site) -> tuple[str, str, str]:
    """Recover the screened target from the verified sites, independent of yield."""
    a, carbon = _reacting(aryl)
    b, nitrogen = _reacting(amine)
    atom = a.GetAtomWithIdx(carbon)
    if (
        atom.GetAtomicNum() != 6
        or not atom.GetIsAromatic()
        or b.GetAtomWithIdx(nitrogen).GetAtomicNum() != 7
    ):
        raise ValueError("Invalid C–N reaction center")
    (hal,) = [
        h
        for h in atom.GetNeighbors()
        if h.GetSymbol() in ("I", "Br", "Cl", "F") and h.GetDegree() == 1
    ]
    target = _make_product(a, b, carbon, hal.GetIdx(), nitrogen)
    if not target:
        raise ValueError("Invalid assay graph")
    family = Chem.MolToSmiles(molecule(target), isomericSmiles=False)
    return target, family, hal.GetSymbol()
