"""Check proposed patent-route salts against intact slots in the USPTO CSV."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

from rdkit import Chem

from condition_registry.ionic_groups import binary_composition
from reactive_taxonomy.chemistry.reaction_smiles import split_reaction_fields


_SLOTS = ("catalyst1", "solvent1", "solvent2", "reagent1", "reagent2")
_ABSENT = frozenset({"", "none", "null", "n/a", "na", "nan"})
_NONE = ("none", "")
_Fragments = tuple[tuple[str, int], ...]
_Groups = tuple[tuple[str, ...], ...]


def _unmapped(text: str) -> Chem.Mol | None:
    """Keep explicit H, isotope, charge and stereochemistry. Never parse a name."""
    if not text or "*" in text or "[#0" in text or any(c.isspace() for c in text):
        return None
    params = Chem.SmilesParserParams()
    params.removeHs = False
    params.allowCXSMILES = False
    params.parseName = False
    mol = Chem.MolFromSmiles(text, params)
    if mol is None or not mol.GetNumAtoms():
        return None
    if ":" in text:
        for atom in mol.GetAtoms():
            atom.ClearProp("molAtomMapNumber")
    return mol


@lru_cache(maxsize=16384)
def _fragments(text: str) -> _Fragments:
    """Canonical agent multiset, preserving repeated ions and neutral molecules."""
    mol = _unmapped(text)
    if mol is None:
        return ()
    return tuple(
        sorted(
            (Chem.MolToSmiles(part), Chem.GetFormalCharge(part))
            for part in Chem.GetMolFrags(mol, asMols=True)
        )
    )


@lru_cache(maxsize=4096)
def _side(text: str) -> str:
    mol = _unmapped(text)
    return Chem.MolToSmiles(mol) if mol is not None else ""


def _ions(agents: _Fragments) -> tuple[str, ...]:
    return tuple(smiles for smiles, charge in agents if charge)


@lru_cache(maxsize=16384)
def canonical_ions(fragments: tuple[str, ...]) -> tuple[str, ...]:
    """Canonical charged inventory under the same map policy as source matching."""
    parts = [_fragments(value) for value in fragments]
    if not parts or any(len(part) != 1 for part in parts):
        raise ValueError("Invalid source partition fragment")
    return tuple(sorted(part[0][0] for part in parts if part[0][1]))


def _claims_agree(row: dict, slots: dict[str, str]) -> bool:
    """Every original slot must be reproduced once in its own typed component."""
    components = (row.get("conditions") or {}).get("components") or ()
    if len(components) != len(slots):
        return False
    seen = set()
    for component in components:
        slot = component.get("source_slot")
        claims = component.get("identifiers") or ()
        if slot not in slots or slot in seen or len(claims) != 1:
            return False
        seen.add(slot)
        claim = claims[0]
        if (
            claim.get("identifier_type") != "smiles"
            or claim.get("source_field") != slot
            or claim.get("value") != slots[slot]
        ):
            return False
    return True


def _patent(source: dict) -> str:
    value = (source.get("source_groups") or {}).get("patent_id")
    return value.strip() if isinstance(value, str) else ""


@dataclass(frozen=True, slots=True)
class _Witness:
    ref: str
    reactants: str
    products: str
    intact: bool
    groups: _Groups = ()


class SaltWitnesses:
    """Index original USPTO partitions without deciding chemical or supplier IDs."""

    def __init__(self) -> None:
        self._index: dict[tuple[str, _Fragments], list[_Witness]] = {}

    def observe(self, row: dict) -> None:
        """Index an expanded-condition original, deferring reaction-side parsing."""
        source = row.get("source") or {}
        if (
            source.get("adapter_id") != "uspto_condition_csv.v1"
            or row.get("ingestion_status") != "accepted"
        ):
            return
        patent = _patent(source)
        raw = row.get("raw_fields") or {}
        ref = row.get("observation_id")
        if not patent or not ref or raw.get("source") != patent:
            return
        slots = {}
        for field in _SLOTS:
            text = raw.get(field, "")
            if not isinstance(text, str):
                return
            if text.strip().casefold() not in _ABSENT:
                slots[field] = text.strip()
        if not any("+" in value or "-" in value for value in slots.values()):
            return
        groups = [_fragments(value) for value in slots.values()]
        if not all(groups):
            return
        agents = tuple(sorted(part for group in groups for part in group))
        ions = _ions(agents)
        mixed = len(set(ions)) > 2
        if not mixed and not binary_composition(ions).smiles:
            return
        sides = split_reaction_fields(raw.get("canonical_rxn") or "")
        if len(sides) != 3 or not sides[0] or not sides[2]:
            return
        intact = _claims_agree(row, slots)
        if sides[1] and _fragments(sides[1]) != agents:
            intact = False
        partition = ()
        if mixed:
            # Keep entire charged slots, including co-reported neutral fragments.
            # No inferred pairing, balancing or substitution of an omitted ion.
            partition = tuple(
                sorted(tuple(s for s, _ in group) for group in groups if _ions(group))
            )
        else:
            intact = intact and any(tuple(s for s, _ in g) == ions for g in groups)
        entry = _Witness(ref, sides[0], sides[2], intact, partition)
        self._index.setdefault((patent, agents), []).append(entry)

    def _matches(
        self, row: dict, ions: tuple[str, ...], *, mixed: bool
    ) -> list[_Witness]:
        source = row.get("source") or {}
        if source.get("adapter_id") != "higher_level_route_source.v1":
            return []
        patent = _patent(source)
        raw = row.get("raw_fields") or {}
        sides = split_reaction_fields(raw.get("reaction_smiles") or "")
        if not patent or len(sides) != 3 or not all(sides) or not ions:
            return []
        agents = _fragments(sides[1])
        choices = self._index.get((patent, agents))
        if not choices or mixed != bool(choices[0].groups):
            return []
        proposed = [_fragments(text) for text in ions]
        if any(len(part) != 1 or not part[0][1] for part in proposed):
            return []
        if tuple(sorted(part[0][0] for part in proposed)) != _ions(agents):
            return []
        reactants = _side(sides[0])
        products = _side(sides[2])
        if not reactants or not products:
            return []
        return [
            item
            for item in choices
            if _side(item.reactants) == reactants and _side(item.products) == products
        ]

    def match(self, row: dict, ions: tuple[str, ...]) -> tuple[str, str]:
        """Require unanimous intact slots for the same patent, reaction and agents."""
        matches = self._matches(row, ions, mixed=False)
        if not matches:
            return _NONE
        # Stable references even when originals are streamed in a different order.
        first = min(matches, key=lambda item: (item.intact, item.ref))
        return ("corroborated" if first.intact else "conflict", first.ref)

    def partition(self, row: dict, ions: tuple[str, ...]) -> tuple[str, str, _Groups]:
        """Retrieve unanimous charged slots for more than two distinct ion species."""
        matches = self._matches(row, ions, mixed=True)
        if not matches:
            return "none", "", ()
        first = min(matches, key=lambda item: (item.intact, item.ref))
        if not first.intact or any(item.groups != first.groups for item in matches):
            return "conflict", first.ref, ()
        return "matched", first.ref, first.groups
