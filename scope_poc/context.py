"""Environment compatibility at a particular reactive atom in a proposed join."""

from __future__ import annotations

from functools import lru_cache

from rdkit import Chem, DataStructs
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator

from reactive_taxonomy.descriptors.alkyl import build_alkyl_context
from reactive_taxonomy.descriptors.aromatic_substituents import (
    aromatic_substituent_contributions,
)

from .graph import environment


@lru_cache(maxsize=40000)
def structure(marked: str) -> str:
    """Recover a material identity without the internal reacting-site mark."""
    m = Chem.MolFromSmiles(marked)
    for a in m.GetAtoms():
        a.SetAtomMapNum(0)
    return Chem.MolToSmiles(m)


@lru_cache(maxsize=40000)
def features(marked: str) -> tuple[str, ...]:
    """Bind the neighbour shell, activation and positional evidence to the same site."""
    m = Chem.MolFromSmiles(marked)
    (a,) = [a for a in m.GetAtoms() if a.GetAtomMapNum() == 1]
    i = a.GetIdx()
    a.SetAtomMapNum(0)
    info = environment(marked)
    labels = [
        a.GetSymbol(),
        f"charge={a.GetFormalCharge()}",
        str(a.GetHybridization()),
        f"H={a.GetTotalNumHs()}",
        f"ring_size={info['ring_size']}",
        f"ring_N={info['ring_N']}",
        f"branched_neighbors={info.get('branched_neighbor', 0)}",
    ]
    if a.GetIsAromatic():
        labels.append("aromatic")
        for t in aromatic_substituent_contributions(m, i):
            labels.append(f"{t.positional_relation}:{t.source_id}")
    if a.GetAtomicNum() == 6 and a.GetHybridization() == Chem.HybridizationType.SP3:
        alkyl, _, _ = build_alkyl_context(m, i)
        labels.append(alkyl.carbon_substitution)
        if alkyl.beta_hydrogen_count:
            labels.append("beta-H")
        labels.extend(k for k in ("benzylic", "allylic", "propargylic") if getattr(alkyl, k))
    for b in a.GetBonds():
        n = b.GetOtherAtom(a)
        pi = sorted(
            str(x.GetBondType()) + "." + x.GetOtherAtom(n).GetSymbol()
            for x in n.GetBonds()
            if x.GetIdx() != b.GetIdx() and x.GetBondTypeAsDouble() >= 2
        )
        labels.append(
            f"{b.GetBondType()}:{n.GetSymbol()}/{n.GetHybridization()}/"
            + ("ar" if n.GetIsAromatic() else ",".join(pi))
        )
    return tuple(sorted(labels))


@lru_cache(maxsize=40000)
def _fp(marked: str) -> object:
    m = Chem.MolFromSmiles(structure(marked))
    return GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True).GetFingerprint(m)


def similarity(a: str, b: str) -> float:
    """Break ties among examples only. This never establishes chemical support."""
    return DataStructs.TanimotoSimilarity(_fp(a), _fp(b))
