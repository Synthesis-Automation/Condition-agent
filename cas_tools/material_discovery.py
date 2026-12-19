"""Bounded structure discovery in a read-only local stocking list and its registry."""

from __future__ import annotations

from collections.abc import Callable, Iterator
from contextlib import closing
from dataclasses import asdict, dataclass, replace
import heapq
import json
from pathlib import Path
import sqlite3
from typing import Any

from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize

from reactive_taxonomy.chemistry.molecule_components import concrete_material_side
from reactive_taxonomy.chemistry.smarts_cache import compile_smarts

from .molecule_index import MOLECULE_INDEX_SCHEMA_VERSION
from .stock_check import stock_identity


_SCAN_LIMIT = 50_000
_COUNTERIONS = frozenset({
    "[Li+]", "[Na+]", "[K+]", "[Rb+]", "[Cs+]", "[Mg+2]", "[Ca+2]",
    "[F-]", "[Cl-]", "[Br-]", "[I-]",
})
_SCOPE = (
    "Local and included registry records only. No supplier search, live availability "
    "check or assessment of interchangeability."
)
_METHODS = {
    "forms": (
        "Single organic parent after protonation-only neutralization and optional removal "
        "of charge-balancing simple inorganic ions. Isomeric identity required. Exact form excluded."
    ),
    "analogues": (
        "Morgan radius 2, 2048 bits, chirality enabled, Tanimoto descending. Exact form excluded."
    ),
    "substructure": "Chirality-aware SMARTS. First match in canonical SMILES atom order.",
}


@dataclass(frozen=True)
class MaterialHit:
    """One source record for a candidate, retaining its exact indexed form."""

    canonical_smiles: str
    source_kind: str
    source_row: str
    material_id: str | None
    substance_id: str | None
    name: str | None
    original_name: str | None
    name_status: str | None
    specification: str | None
    cas: str | None
    similarity: float | None
    atom_indices: tuple[int, ...]


@dataclass(frozen=True)
class MaterialSearch:
    """A bounded page of source records. Counts refer to records, including duplicates."""

    mode: str
    query: str
    canonical_smiles: str | None
    limit: int
    min_similarity: float
    method: str
    status: str
    scan_limit: int
    hits: tuple[MaterialHit, ...] = ()
    warnings: tuple[str, ...] = ()
    scanned_count: int = 0
    matched_count: int = 0
    truncated: bool = False
    scope: str = _SCOPE
    schema_version: str = "material_discovery.v1"

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-serializable search receipt."""
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> MaterialSearch:
        """Restore tuples and typed matches after a JSON round trip."""
        if data.get("schema_version") != "material_discovery.v1":
            raise ValueError("Unsupported material discovery schema")
        hits = tuple(MaterialHit(**{**hit, "atom_indices": tuple(hit["atom_indices"])})
                     for hit in data["hits"])
        return cls(**{**data, "hits": hits, "warnings": tuple(data["warnings"])})


def _form_key(mol: Chem.Mol, uncharger: rdMolStandardize.Uncharger) -> str | None:
    """Keep one organic core and at most one kind of balancing inorganic ion."""
    parts = Chem.GetMolFrags(mol, asMols=True)
    if len(parts) > 1:
        if Chem.GetFormalCharge(mol) != 0:
            return None
        ions = [Chem.MolToSmiles(part) for part in parts if part.GetNumAtoms() == 1]
        if len(ions) != len(parts) - 1 or len(set(ions)) != 1 or ions[0] not in _COUNTERIONS:
            return None
        mol = next(part for part in parts if part.GetNumAtoms() > 1)
    if not any(atom.GetAtomicNum() == 6 for atom in mol.GetAtoms()):
        return None
    # Do not let neutralization erase a specified configuration at a charged center.
    if any(atom.GetFormalCharge() and atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
           for atom in mol.GetAtoms()):
        return None
    return Chem.MolToSmiles(uncharger.uncharge(mol), canonical=True, isomericSmiles=True)


_Match = tuple[float | None, tuple[int, ...]]
_Matcher = Callable[[Chem.Mol], _Match | None]


def _matcher(mode: str, query: str, threshold: float) -> _Matcher | None:
    if mode == "substructure":
        pattern = compile_smarts(query, validate=True)

        def substructure(mol: Chem.Mol) -> _Match | None:
            indices = mol.GetSubstructMatch(pattern, useChirality=True)
            return (None, indices) if indices else None

        return substructure

    target = Chem.MolFromSmiles(query)
    if mode == "forms":
        uncharger = rdMolStandardize.Uncharger(protonationOnly=True)
        key = _form_key(target, uncharger)
        if key is None:
            return None
        return lambda mol: (None, ()) if _form_key(mol, uncharger) == key else None

    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
    fingerprint = generator.GetFingerprint(target)

    def analogue(mol: Chem.Mol) -> _Match | None:
        score = DataStructs.TanimotoSimilarity(fingerprint, generator.GetFingerprint(mol))
        return (score, ()) if score >= threshold else None

    return analogue


def _rank(hit: MaterialHit) -> tuple[float, str, str, str]:
    return (-(hit.similarity or 0.0), hit.canonical_smiles, hit.source_kind, hit.source_row)


def _search_index(db: sqlite3.Connection, search: MaterialSearch, match: _Matcher) -> MaterialSearch:
    """Validate the local schema before streaming a bounded, canonical-order prefix."""
    metadata = {key: json.loads(value) for key, value in db.execute(
        "SELECT key,value FROM metadata WHERE key IN ('schema_version','provenance_columns')"
    )}
    columns = metadata.get("provenance_columns") or []
    if metadata.get("schema_version") != MOLECULE_INDEX_SCHEMA_VERSION or "material_id" not in columns:
        raise ValueError("Expected a local stocking list index")
    legacy = "source_kind" not in columns
    warnings = {"registry_not_indexed"} if legacy else set()
    scanned = matched = 0

    def candidates() -> Iterator[MaterialHit]:
        nonlocal scanned, matched
        previous, result = None, None
        rows = db.execute(
            "SELECT canonical_smiles,source_row,metadata_json FROM provenance "
            "ORDER BY canonical_smiles,source_row LIMIT ?", (search.scan_limit + 1,),
        )
        for smiles, number, raw in rows:
            if scanned == search.scan_limit:
                warnings.add("scan_limit_reached")
                break
            scanned += 1
            if smiles == search.canonical_smiles:
                continue
            if smiles != previous:
                previous = smiles
                mol = Chem.MolFromSmiles(smiles)
                if not mol or "*" in smiles:
                    warnings.add("invalid_indexed_structure_skipped")
                    result = None
                else:
                    result = match(mol)
            if result is None:
                continue
            row = json.loads(raw)
            if not isinstance(row, dict):
                raise ValueError("Invalid provenance")
            source = "local" if legacy else row.get("source_kind")
            if source not in ("local", "registry"):
                warnings.add("unknown_source_skipped")
                continue
            matched += 1
            yield MaterialHit(
                canonical_smiles=smiles, source_kind=source,
                source_row=str(row.get("source_row") or number),
                material_id=row.get("material_id") or None, substance_id=row.get("substance_id") or None,
                name=row.get("name") or None, original_name=row.get("original_name") or None,
                name_status=row.get("name_status") or None, specification=row.get("specification") or None,
                cas=row.get("cas") or None, similarity=result[0], atom_indices=result[1],
            )

    hits = tuple(heapq.nsmallest(search.limit, candidates(), key=_rank))
    return replace(search, hits=hits, warnings=tuple(sorted(warnings)), scanned_count=scanned,
                   matched_count=matched, truncated=matched > search.limit or "scan_limit_reached" in warnings)


def discover_materials(
    local_index: Path, query: str, *, mode: str, limit: int = 10, min_similarity: float = 0.5,
) -> MaterialSearch:
    """Find related records in the local index. Only analogue mode applies the threshold."""
    if not isinstance(mode, str) or mode not in _METHODS:
        raise ValueError("mode must be forms, analogues or substructure")
    if type(limit) is not int or not 1 <= limit <= 100:
        raise ValueError("limit must be between 1 and 100")
    if type(min_similarity) not in (int, float) or not 0 <= min_similarity <= 1:
        raise ValueError("min_similarity must be between 0 and 1")
    if not isinstance(query, str) or not query.strip():
        raise ValueError("Supply a nonempty query")
    query = query.strip()
    canonical = None
    if mode == "substructure":
        if any(c.isspace() for c in query):
            raise ValueError("Supply a single SMARTS pattern")
    else:
        if not concrete_material_side(query):
            raise ValueError("Supply concrete material SMILES")
        identity, issue = stock_identity(query)
        if identity is None:
            raise ValueError(issue or "Invalid material SMILES")
        canonical = identity.canonical_smiles
    search = MaterialSearch(
        mode, query, canonical, limit, float(min_similarity), _METHODS[mode], "searched", _SCAN_LIMIT,
    )
    match = _matcher(mode, canonical or query, min_similarity)
    if match is None:
        return replace(search, status="unsupported_query", warnings=("unsupported_form_or_mixture",))
    path = Path(local_index)
    if not path.is_file():
        return replace(search, status="missing", warnings=("local_index_missing",))
    try:
        with closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)) as db:
            return _search_index(db, search, match)
    except (OSError, sqlite3.Error, ValueError, TypeError):
        return replace(search, status="unavailable", warnings=("local_index_unavailable",))
