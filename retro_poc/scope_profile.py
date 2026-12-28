"""Observation-level scope of a mapped reaction. No mechanistic inference."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from rdkit import Chem

from reactive_taxonomy.descriptors.alkyl import build_alkyl_context
from reactive_taxonomy.descriptors.aromatic_substituents import aromatic_substituent_contributions

PROFILE_VERSION = "site_scope.v1"


@dataclass(frozen=True)
class Profile:
    """An unordered set of edits with atom-specific before/after evidence."""

    contributors: int
    center: tuple[str, ...]
    local: tuple[str, ...]
    positions: tuple[str, ...]

    def key(self, depth: str) -> tuple:
        """Back off in explicit stages without mixing examples across endpoints."""
        if depth == "topology":
            return (self.contributors,)
        if depth == "center":
            return (self.contributors, self.center)
        if depth == "local":
            return (self.contributors, self.local)
        if depth == "positions":
            return (self.contributors, self.positions)
        raise ValueError(f"Unknown scope {depth}")


def _atoms(mol: Chem.Mol) -> dict[int, Chem.Atom]:
    result = {}
    for atom in mol.GetAtoms():
        number = atom.GetAtomMapNum()
        if number:
            if number in result:
                raise ValueError("Duplicate atom map")
            result[number] = atom
    return result


def _bonds(mol: Chem.Mol, common: set[int]) -> dict[tuple[int, int], str]:
    result = {}
    for bond in mol.GetBonds():
        a = bond.GetBeginAtom().GetAtomMapNum()
        b = bond.GetEndAtom().GetAtomMapNum()
        if a in common and b in common:
            result[min(a, b), max(a, b)] = str(bond.GetBondType())
    return result


def _identity(atom: Chem.Atom) -> str:
    return (f"{atom.GetSymbol()}/{atom.GetFormalCharge()}/{atom.GetHybridization()}"
            f"/ar{int(atom.GetIsAromatic())}/H{atom.GetTotalNumHs()}")


def _neighbor(bond: Chem.Bond, center: Chem.Atom, common: set[int]) -> str:
    atom = bond.GetOtherAtom(center)
    label = atom.GetSymbol()
    if atom.GetIsAromatic():
        label += ".aromatic"
    elif atom.GetAtomicNum() == 6:
        # Keep the far endpoint of unsaturation e.g. CH3-C(=O), CH3-C=C.
        pi = sorted(str(b.GetBondType()) + "." + b.GetOtherAtom(atom).GetSymbol()
                    for b in atom.GetBonds() if b.GetIdx() != bond.GetIdx()
                    and b.GetBondTypeAsDouble() >= 2)
        if pi:
            label += "." + ".".join(pi)
    return f"{bond.GetBondType()}:{label}" + ("" if atom.GetAtomMapNum() in common else ".lost")


def _endpoint(before: Chem.Atom, after: Chem.Atom, common: set[int]) -> tuple[str, str, str]:
    """Bind all contextual features to the particular atom of the particular edit."""
    center = _identity(before) + ">" + _identity(after)
    mol, idx = before.GetOwningMol(), before.GetIdx()
    details = sorted(_neighbor(b, before, common) for b in before.GetBonds())
    if before.IsInRing():
        details.append("ring")
    if before.GetAtomicNum() == 6 and before.GetHybridization() == Chem.HybridizationType.SP3:
        alkyl, _, _ = build_alkyl_context(mol, idx)
        details.append(alkyl.carbon_substitution)
        if alkyl.benzylic:
            details.append("benzylic")
        if alkyl.beta_hydrogen_count:
            details.append("beta-H")
    local = center + "[" + ",".join(details) + "]"
    relations = set()
    if before.GetIsAromatic():
        for item in aromatic_substituent_contributions(mol, idx):
            relations.add((item.source_id, item.positional_relation, tuple(item.atom_indices)))
    positions = ",".join(sorted(f"{key}.{pos}" for key, pos, _ in relations))
    return center, local, local + "{" + positions + "}"


def profile(mapped: str) -> Profile | None:
    """Read only common mapped atoms. Invalid or unlocalized edits remain unresolved."""
    if mapped.count(">>") != 1:
        return None
    left, right = (Chem.MolFromSmiles(smiles) for smiles in mapped.split(">>"))
    if left is None or right is None:
        return None
    try:
        before, after = _atoms(left), _atoms(right)
    except ValueError:
        return None
    common = set(before).intersection(after)
    if (not common or len(common) != right.GetNumAtoms()
            or any(before[k].GetAtomicNum() != after[k].GetAtomicNum() for k in common)):
        return None
    count = sum(any(left.GetAtomWithIdx(i).GetAtomMapNum() in common for i in fragment)
                for fragment in Chem.GetMolFrags(left))
    first, last = _bonds(left, common), _bonds(right, common)
    edits = [(first.get(pair, "-") + ">" + last.get(pair, "-"), pair)
             for pair in first.keys() | last.keys() if first.get(pair) != last.get(pair)]
    # Include changed hydrogens, charge and lost handles on conserved centers even
    # when the only explicit bond edit removes a precursor-only fragment.
    active = {k for _, pair in edits for k in pair}
    for k in common - active:
        if (_identity(before[k]) != _identity(after[k])
                or any(n.GetAtomMapNum() not in common for n in before[k].GetNeighbors())):
            edits.append(("atom", (k,)))
    if not edits:
        return None
    endpoints = {k: _endpoint(before[k], after[k], common) for _, pair in edits for k in pair}
    keys = [tuple(sorted(edit + "|" + "|".join(sorted(endpoints[k][i] for k in pair))
                         for edit, pair in edits)) for i in range(3)]
    return Profile(count, *keys)


def outcome_status(row: dict[str, Any]) -> str:
    """Distinguish a reported nonzero yield from missing and contradictory assays."""
    values = {outcome["value"] > 0 for outcome in row.get("outcomes", ())
              if outcome["outcome_type"] in {"reported_product_yield_pct", "reported_yield_pct"}
              and isinstance(outcome.get("value"), (float, int))}
    if len(values) > 1:
        return "conflicting"
    return "positive" if True in values else "nonpositive" if values else "unmeasured"
