"""Offline material identification by exact graph or a sourced identifier.

The local stock list and registry are identity evidence only. A matching
record says nothing about current availability or suitability for a reaction.
"""

from __future__ import annotations

from collections import defaultdict
from contextlib import closing
from dataclasses import asdict, dataclass
import json
from pathlib import Path
import re
import sqlite3
from typing import Any, Literal, Mapping

from rdkit import Chem, rdBase

from condition_registry import get_registry
from condition_registry.normalization import normalize_cas
from reactive_taxonomy.chemistry.molecule_components import concrete_material_side
from reactive_taxonomy.chemistry.rdkit_utils import parse_smiles

from .molecule_index import CanonicalMoleculeIndex
from .stock_check import stock_identity


_SCHEMA = "material_identity.v1"
MATERIAL_KINDS = ("auto", "smiles", "name", "cas", "substance_id")
_CAS = re.compile(r"[0-9]{2,7}-[0-9]{2}-[0-9]")


def _structure(text: str) -> tuple[str | None, str | None]:
    # RDKit alone accepts a valid prefix followed by an arbitrary molecule name.
    if not concrete_material_side(text):
        return None, "invalid_structure"
    with rdBase.BlockLogs():
        identity, issue = stock_identity(text)
    return (identity.canonical_smiles if identity else None), issue


def _name_key(text: str) -> str:
    return " ".join(text.casefold().split())


@dataclass(frozen=True)
class MaterialCandidate:
    """One source claim, with separate registry and local record identifiers."""

    source: str
    smiles: str | None
    cas: str | None = None
    name: str | None = None
    substance_id: str | None = None
    material_id: str | None = None


@dataclass(frozen=True)
class MaterialIdentity:
    """A unique exact form or a reviewable set of incomplete or competing claims."""

    query: str
    kind: str
    status: Literal["resolved", "ambiguous", "unresolved", "invalid"]
    smiles: str | None = None
    cas: str | None = None
    name: str | None = None
    substance_id: str | None = None
    candidates: tuple[MaterialCandidate, ...] = ()
    warnings: tuple[str, ...] = ()
    schema_version: str = _SCHEMA

    @property
    def mol(self) -> Chem.Mol | None:
        """Return a fresh molecule when the exact form is known."""
        return parse_smiles(self.smiles) if self.smiles else None

    def to_dict(self) -> dict[str, Any]:
        """Serialize provenance and identifiers without any RDKit objects."""
        return asdict(self)

    @classmethod
    def from_dict(cls, payload: Mapping[str, Any]) -> MaterialIdentity:
        """Restore a recorded identity without re-querying changing local sources."""
        if payload.get("schema_version") != _SCHEMA:
            raise ValueError("Incompatible material identity version")
        data = dict(payload)
        data["candidates"] = tuple(MaterialCandidate(**c) for c in data["candidates"])
        data["warnings"] = tuple(data["warnings"])
        item = cls(**data)
        if (
            item.kind not in MATERIAL_KINDS
            or item.status not in {"resolved", "ambiguous", "unresolved", "invalid"}
            or (item.status == "resolved") != (item.smiles is not None)
            or (item.smiles is not None and _structure(item.smiles)[0] != item.smiles)
        ):
            raise ValueError("Invalid material identity")
        return item


def _local_records(path: Path) -> dict[tuple[str, str], list[MaterialCandidate]]:
    """Build reverse lookups once for the small combined level-one index."""
    records = defaultdict(list)
    with CanonicalMoleculeIndex(path) as index:
        if "material_id" not in index.provenance_columns():
            raise ValueError("Expected the local stocking-list index")
    with closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)) as db:
        rows = db.execute(
            "SELECT canonical_smiles, metadata_json FROM provenance ORDER BY source_row"
        )
        for smiles, metadata in rows:
            row = json.loads(metadata)
            if not isinstance(row, dict) or not all(isinstance(v, str) for v in row.values()):
                raise ValueError("Invalid local stock metadata")
            source = row.get("source_kind") or "local"
            aliases = json.loads(row.get("aliases_json") or "[]")
            if source not in ("local", "registry") or not isinstance(aliases, list) or not all(
                isinstance(alias, str) for alias in aliases
            ):
                raise ValueError("Invalid local stock provenance")
            name = row.get("name") if row.get("name_status") != "needs_review" else None
            candidate = MaterialCandidate(
                source, smiles, row.get("cas") or None, name or None,
                row.get("substance_id") or None, row.get("material_id") or None,
            )
            records["smiles", smiles].append(candidate)
            if candidate.cas:
                records["cas", candidate.cas].append(candidate)
            if candidate.substance_id:
                records["substance_id", candidate.substance_id].append(candidate)
            if row.get("name_issue") == "shared_by_distinct_structures":
                aliases.append(row.get("original_name", ""))
            for label in (name, *aliases):
                if label:
                    records["name", _name_key(label)].append(candidate)
    return records


class MaterialResolver:
    """Resolve many inputs against one read-only stock snapshot and the registry."""

    def __init__(self, local_index: Path) -> None:
        self._warnings: tuple[str, ...] = ()
        self._local: dict[tuple[str, str], list[MaterialCandidate]] = {}
        try:
            self._local = _local_records(Path(local_index))
        except FileNotFoundError:
            self._warnings = ("LOCAL_INDEX_MISSING",)
        except (OSError, sqlite3.Error, ValueError, TypeError):
            self._warnings = ("LOCAL_INDEX_INVALID",)
        self._registry = get_registry()

    def _lookup(self, value: str, kind: str) -> list[MaterialCandidate]:
        key = _name_key(value) if kind == "name" else value
        claims = list(self._local.get((kind, key), ()))
        match = self._registry.resolve_identifier(value, identifier_type=kind)
        for sid in match.candidates or ((match.substance.substance_id,) if match.substance else ()):
            substance = self._registry.resolve_id(sid).substance
            if substance is None or substance.status != "active":
                continue
            if kind == "name" and not any(
                _name_key(label) == key for label in (substance.canonical_name, *substance.aliases)
            ):
                # Registry punctuation folding can otherwise collapse a charge or stereo label.
                continue
            smiles = _structure(substance.smiles)[0] if substance.smiles else None
            if kind == "smiles" and smiles != value:
                continue
            claims.append(MaterialCandidate(
                "condition_registry", smiles, substance.cas, substance.canonical_name, sid
            ))
        return claims

    def resolve(self, query: str, *, kind: str = "auto") -> MaterialIdentity:
        """Resolve exact identifiers, preserving conflicts between names and structures."""
        if kind not in MATERIAL_KINDS:
            raise ValueError(f"Unknown material identifier kind {kind!r}")
        if not isinstance(query, str):
            raise TypeError("Material query must be a string")
        value = query.strip()
        if not value:
            return MaterialIdentity(query, kind, "invalid", warnings=("EMPTY_QUERY",))
        warnings = list(self._warnings)
        if kind == "auto":
            if _CAS.fullmatch(value):
                kind = "cas"
            elif (value.startswith("cas:") or ("substance_id", value) in self._local
                  or self._registry.resolve_id(value).substance):
                kind = "substance_id"
        if kind == "cas" and not normalize_cas(value):
            return MaterialIdentity(query, kind, "invalid", warnings=("INVALID_CAS",))
        claims = []
        if kind in {"auto", "smiles"}:
            smiles, issue = _structure(value)
            if smiles:
                claims.append(MaterialCandidate("query", smiles))
                claims.extend(self._lookup(smiles, "smiles"))
            elif kind == "smiles" or issue == "enhanced_stereo_not_indexed":
                return MaterialIdentity(query, "smiles", "invalid", warnings=(issue.upper(),))
            if kind == "auto":
                names = self._lookup(value, "name")
                claims.extend(names)
                if not smiles or not names:
                    kind = "smiles" if smiles else "name"
        else:
            claims.extend(self._lookup(value, kind))
        if kind in {"name", "substance_id"}:
            # Cross-check claimed CAS numbers, including a registry entry lacking a graph.
            for cas in sorted({c.cas for c in claims if c.cas and normalize_cas(c.cas)}):
                claims.extend(self._lookup(cas, "cas"))
        candidates = tuple(dict.fromkeys(claims))
        forms = {c.smiles for c in candidates if c.smiles}
        ids = {c.substance_id for c in candidates if c.substance_id}
        numbers = {c.cas for c in candidates if c.cas and normalize_cas(c.cas)}
        if any(c.cas and c.cas not in numbers for c in candidates):
            warnings.append("INVALID_SOURCE_CAS")
        if any(_structure(s)[0] != s for s in forms):
            return MaterialIdentity(
                query, kind, "unresolved", candidates=candidates,
                warnings=(*warnings, "INVALID_SOURCE_STRUCTURE"),
            )
        # A name alone cannot assign a bare registry declaration the graph of
        # a different claim. Only a shared, checked CAS corroborates that link.
        with_graph = {c.cas for c in candidates if c.smiles and c.cas in numbers}
        unlinked = any(not c.smiles and c.cas not in with_graph for c in candidates)
        conflict = len(numbers) > 1 or len(ids) > 1
        if len(forms) > 1 or (conflict and kind != "smiles") or (forms and unlinked):
            return MaterialIdentity(
                query, kind, "ambiguous", candidates=candidates,
                warnings=(*warnings, "AMBIGUOUS_MATERIAL_IDENTITY"),
            )
        if not forms:
            warnings.append("STRUCTURE_UNAVAILABLE" if candidates else "IDENTIFIER_NOT_FOUND")
        if conflict:
            warnings.append("AMBIGUOUS_STRUCTURE_IDENTIFIERS")
        preferred = [c.name for c in candidates if c.source == "condition_registry" and c.name]
        names = set(preferred or [c.name for c in candidates if c.name])
        return MaterialIdentity(
            query, kind, "resolved" if forms else "unresolved",
            next(iter(forms), None),
            next(iter(numbers)) if len(numbers) == 1 else None,
            next(iter(names)) if len(names) == 1 and not conflict else None,
            next(iter(ids)) if len(ids) == 1 and not conflict else None,
            candidates, tuple(warnings),
        )
