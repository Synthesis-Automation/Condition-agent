"""Compare separate substrate-only hypotheses at aromatic C-Br bonds."""

from __future__ import annotations

import math
from dataclasses import dataclass, replace

from rdkit import Chem
from rdkit.Chem import rdPartialCharges

from .engine import Calculation, _molecule

PROTOCOL = "aryl-bromide-pilot/1"
# Field, direction, numerical tie tolerance. No learned weights or consensus.
HYPOTHESES = (
    ("gasteiger", 1, 1e-6),
    ("xtb_charge", 1, 0.001),
    ("f_plus", 1, 0.001),
    ("wbo", -1, 0.001),
    ("ortho_count", -1, 0),
)


@dataclass(frozen=True)
class Site:
    """Carbon and bromine are RDKit indices, not ring locants."""

    carbon: int
    bromine: int
    symmetry_class: int
    ortho_count: int
    gasteiger: float | None
    xtb_charge: float | None = None
    f_plus: float | None = None
    wbo: float | None = None
    angstrom: float | None = None


def aryl_bromides(smiles: str) -> tuple[Site, ...]:
    """Enumerate aromatic C-Br bonds and RDKit controls without requiring xTB."""
    mol = _molecule(smiles)
    ranks = Chem.CanonicalRankAtoms(mol, breakTies=False, includeAtomMaps=False)
    rdPartialCharges.ComputeGasteigerCharges(mol)
    result = []
    for br in mol.GetAtoms():
        if br.GetAtomicNum() != 35 or br.GetDegree() != 1 or br.GetFormalCharge():
            continue
        ipso = br.GetNeighbors()[0]
        if ipso.GetAtomicNum() != 6 or not ipso.GetIsAromatic():
            continue
        carbon = ipso.GetIdx()
        # Count ring neighbours that branch to a third heavy atom, including fusions.
        count = sum(
            sum(a.GetAtomicNum() > 1 for a in n.GetNeighbors()) >= 3
            for n in ipso.GetNeighbors()
            if n.GetIdx() != br.GetIdx()
        )
        q = ipso.GetDoubleProp("_GasteigerCharge")
        result.append(
            Site(carbon, br.GetIdx(), ranks[carbon], count, q if math.isfinite(q) else None)
        )
    return tuple(sorted(result, key=lambda s: s.carbon))


def compare(calc: Calculation) -> tuple[Site, ...]:
    """Join controls with electronic evidence using the original atom indices."""
    result = []
    for site in aryl_bromides(calc.smiles):
        atom = calc.atoms[site.carbon]
        bond = calc.bond(site.carbon, site.bromine)
        result.append(
            replace(
                site,
                xtb_charge=atom.charge,
                f_plus=atom.f_plus,
                wbo=bond.wbo,
                angstrom=bond.angstrom,
            )
        )
    return tuple(result)


def picks(sites: tuple[Site, ...]) -> dict[str, int | None]:
    """Independent carbon indices. None means unavailable, symmetric or tied."""
    choices: dict[str, int | None] = {}
    for field, direction, tolerance in HYPOTHESES:
        choices[field] = None
        if len(sites) < 2 or any(getattr(s, field) is None for s in sites):
            continue
        ordered = sorted(sites, key=lambda s: direction * getattr(s, field), reverse=True)
        first, second = ordered[:2]
        if sum(s.symmetry_class == first.symmetry_class for s in sites) > 1:
            continue
        if abs(getattr(first, field) - getattr(second, field)) > tolerance + 1e-12:
            choices[field] = first.carbon
    return choices
