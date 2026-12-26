"""Deterministic identifier normalization without legacy dependencies."""

from __future__ import annotations

import re
import unicodedata
from typing import Optional

from rdkit import Chem, rdBase

from .models import CONDITION_NAME_IDENTIFIER_TYPES

_CAS_RE = re.compile(r"^(\d{2,7})-(\d{2})-(\d)$")

_IDENTIFIER_NORMALIZATION_PROFILES = {
    "canonical_name": "chemical_name_v2",
    "common_name": "chemical_name_v2",
    "systematic_name": "chemical_name_v2",
    "abbreviation": "abbreviation_v2",
    "trade_name": "trade_name_v2",
    "legacy_name": "chemical_name_v2",
    "smiles": "canonical_smiles_v1",
    "cas": "cas_v1",
    "inchi_key": "inchi_key_v1",
    "database_id": "database_id_v1",
}

_NAME_TYPOGRAPHY = str.maketrans({
    **dict(zip("₀₁₂₃₄₅₆₇₈₉", "0123456789")),
    **dict.fromkeys("‐‑‒–−", "-"),
    **dict.fromkeys("′’ʼ", "'"),
    "″": "''",
    "‴": "'''",
})
_NAME_WORD = re.compile(r"[^\W\d_]+")
_ELEMENT_SYMBOLS = frozenset(
    Chem.GetPeriodicTable().GetElementSymbol(number) for number in range(1, 119)
)
_SYMBOL = re.compile(r"[A-Z][a-z]?")
_SPELLING_SEPARATOR = re.compile(r"(?<=[^\W\d_])[- ](?=[^\W\d_])")


def _name_text(value: str) -> str:
    """Unify typography without stripping charge, stereo or solvate markers."""
    text = unicodedata.normalize("NFC", str(value or "")).translate(_NAME_TYPOGRAPHY)
    text = " ".join(text.split())
    text = re.sub(r" ?[·⋅] ?", ".", text)
    # Brackets and commas already delimit words, e.g. Copper(II) acetate.
    return re.sub(r"(?<=[)\],]) | (?=[(\[])", "", text)


def _fold_name_word(match: re.Match[str]) -> str:
    """Preserve individual locants and possible element sequences (Co vs CO)."""
    word = match.group()
    if len(word) == 1:
        return word
    if word[0].isupper():
        symbols = _SYMBOL.findall(word)
        if "".join(symbols) == word and all(s in _ELEMENT_SYMBOLS for s in symbols):
            return word
    return word.casefold()


def normalize_chemical_name(value: str) -> str:
    """Produce the exact registry key, retaining chemical and formulation marks."""
    return _NAME_WORD.sub(_fold_name_word, _name_text(value))


def name_suggestion_key(value: str) -> str:
    """Join interior spelling separators for review only, never for resolution."""
    text = _SPELLING_SEPARATOR.sub("", _name_text(value))
    return _NAME_WORD.sub(_fold_name_word, text)


def normalize_cas(value: str) -> Optional[str]:
    text = str(value or "").strip()
    match = _CAS_RE.fullmatch(text)
    if match is None:
        return None
    digits = match.group(1) + match.group(2)
    checksum = sum(position * int(digit) for position, digit in enumerate(reversed(digits), start=1))
    return text if checksum % 10 == int(match.group(3)) else None


def normalize_smiles(value: str) -> Optional[str]:
    """Return canonical isomeric SMILES for an exact structure identifier."""
    text = str(value or "").strip()
    # RDKit otherwise accepts a valid prefix and treats later text as a title.
    if not text or re.search(r"\s", text):
        return None
    with rdBase.BlockLogs():
        molecule = Chem.MolFromSmiles(text)
    if molecule is None:
        return None
    return Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)


def normalize_identifier(value: str, identifier_type: str) -> Optional[str]:
    """Normalize one typed condition identifier for deterministic indexing."""
    if identifier_type == "cas":
        return normalize_cas(value)
    if identifier_type in CONDITION_NAME_IDENTIFIER_TYPES:
        return normalize_chemical_name(value)
    if identifier_type == "smiles":
        return normalize_smiles(value)
    if identifier_type == "inchi_key":
        text = re.sub(r"\s+", "", str(value or "")).upper()
        return text or None
    if identifier_type == "database_id":
        text = " ".join(str(value or "").casefold().split())
        return text or None
    return None


def identifier_normalization_profile(identifier_type: str) -> Optional[str]:
    """Return the versioned normalization profile for an identifier type."""
    return _IDENTIFIER_NORMALIZATION_PROFILES.get(identifier_type)


__all__ = [
    "normalize_cas",
    "normalize_chemical_name",
    "normalize_identifier",
    "name_suggestion_key",
    "normalize_smiles",
    "identifier_normalization_profile",
]
