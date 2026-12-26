"""Exact graph evidence for an ionic composition, without counterion searches."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from math import gcd

from rdkit import Chem, rdBase

from .api import get_registry

ION_GROUP_VERSION = "binary_ions.v1"


@dataclass(frozen=True)
class IonGroup:
    """One graph hypothesis, never an assignment of an individual ion."""

    reason: str
    smiles: str = ""
    substance_id: str | None = None
    name: str = ""


@lru_cache(maxsize=65536)
def fragment_graph(value: str) -> tuple[str, int] | None:
    """Parse one complete disconnected fragment without stripping charge or stereo."""
    if not value or "." in value or any(char.isspace() for char in value):
        return None
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(value)
    if mol is None or any(atom.GetAtomicNum() == 0 for atom in mol.GetAtoms()):
        return None
    return Chem.MolToSmiles(mol, isomericSmiles=True), Chem.GetFormalCharge(mol)


def _composition(ions: tuple[str, ...], *, binary: bool) -> IonGroup:
    """Require one minimal, balanced formula using every supplied ion."""
    parts = Counter()
    charge = 0
    for value in ions:
        graph = fragment_graph(value)
        if not graph or not graph[1]:
            return IonGroup("invalid_fragment")
        parts[graph[0]] += 1
        charge += graph[1]
    if binary and len(parts) > 2:
        return IonGroup("multiple_ion_species")
    if len(parts) < 2 or charge:
        return IonGroup("unbalanced")
    if gcd(*parts.values()) != 1:
        return IonGroup("repeated_formula")
    return IonGroup("balanced", ".".join(sorted(parts.elements())))


@lru_cache(maxsize=16384)
def binary_composition(ions: tuple[str, ...]) -> IonGroup:
    """Require a single cation and anion species in their minimal balanced ratio."""
    return _composition(ions, binary=True)


def _resolve(group: IonGroup) -> IonGroup:
    if not group.smiles:
        return group
    result = get_registry().resolve_identifier(group.smiles, identifier_type="smiles")
    if not result.substance:
        reason = "ambiguous_graph" if result.candidates else "unregistered_graph"
        return IonGroup(reason, group.smiles)
    target = result.substance
    return IonGroup(
        "unique_graph", group.smiles, target.substance_id, target.canonical_name
    )


@lru_cache(maxsize=16384)
def binary_salt_candidate(ions: tuple[str, ...]) -> IonGroup:
    """Return a unique registry graph match without inferring a reagent role."""
    return _resolve(binary_composition(ions))


@lru_cache(maxsize=16384)
def intact_ionic_candidate(fragments: tuple[str, ...]) -> IonGroup:
    """Check a complete ionic slot, including salts with several ion species.

    The caller must establish the slot boundary. Never strip neutrals, divide
    formula units, choose subsets or infer coefficients from charge.
    """
    return _resolve(_composition(fragments, binary=False))
