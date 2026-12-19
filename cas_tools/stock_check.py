"""Shared, exact starting-material availability checks over local data."""

from __future__ import annotations

import os
import sqlite3
from contextlib import ExitStack
from dataclasses import asdict, dataclass, replace
from functools import lru_cache
from pathlib import Path
from typing import Any, Literal

from reactive_taxonomy.chemistry.molecule_components import canonical_material_side

from .molecule_index import CanonicalMoleculeIndex, MoleculeIdentity, molecule_identity
from .stock_portfolio import StockPortfolio, open_stock_lookup


SourceName = Literal["local", "supplier", "literature", "registry"]
SourceStatus = Literal["matched", "no_match", "missing", "error", "not_checked"]
REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_STOCKING_CSV = REPOSITORY_ROOT / "cas_tools" / "data" / "stocking_list.csv"


@dataclass(frozen=True)
class StockSources:
    """Index locations shared by the web app, CLI and scientific workspace."""

    local: Path
    supplier: Path
    literature: Path

    @classmethod
    def configured(cls) -> StockSources:
        """Resolve local index overrides with repository-relative defaults."""
        return cls(
            local=Path(os.environ.get("RETROSYNTHESIS_LOCAL_STOCK_INDEX")
                       or DEFAULT_STOCKING_CSV.with_suffix(".sqlite")),
            supplier=Path(os.environ.get("RETROSYNTHESIS_STOCK_PORTFOLIO")
                          or DEFAULT_STOCKING_CSV.with_name("stock_portfolio.sqlite")),
            literature=Path(os.environ.get("CORE_RETROSYNTHESIS_LITERATURE_INDEX")
                            or REPOSITORY_ROOT / "results" / "literature_molecule_index.sqlite"),
        )

    def with_index_override(self, path: str | Path) -> StockSources:
        """Replace one configured source using the supplied index's schema."""
        selected = Path(path).expanduser().resolve()
        with open_stock_lookup(selected) as index:
            if isinstance(index, StockPortfolio):
                return replace(self, supplier=selected)
            if "material_id" in index.provenance_columns():
                return replace(self, local=selected)
        return replace(self, literature=selected)


@dataclass(frozen=True)
class StockSourceCheck:
    """Evidence and query outcome for one configured source."""

    source: SourceName
    index_name: str
    status: SourceStatus
    occurrence_count: int = 0
    records: tuple[dict[str, str], ...] = ()
    error: str | None = None

    @property
    def truncated(self) -> bool:
        """Whether the index reports more occurrences than the attached records."""
        return self.occurrence_count > len(self.records)


@dataclass(frozen=True)
class StockCheck:
    """Availability of one exact form, with source evidence and coverage."""

    canonical_smiles: str | None
    status: Literal["readily_available", "maybe_available", "unknown", "invalid_structure"]
    level: Literal[1, 2] | None
    supplier_in_stock: bool
    sources: tuple[StockSourceCheck, ...]
    reason: str | None = None
    schema_version: str = "stock_check.v2"

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> StockCheck:
        """Restore the four independent evidence channels of a saved exact check."""
        if data.get("schema_version") != "stock_check.v2":
            raise ValueError("Unsupported stock check schema")
        sources = tuple(StockSourceCheck(**{**row, "records": tuple(row["records"])})
                        for row in data["sources"])
        if len(sources) != 4 or {s.source for s in sources} != {"local", "registry", "supplier", "literature"}:
            raise ValueError("Expected one stock result for each evidence source")
        return cls(**{**data, "sources": sources})

    @property
    def local(self) -> StockSourceCheck:
        """Exact entries in the local list, without a quantity claim."""
        return next(item for item in self.sources if item.source == "local")

    @property
    def commercial(self) -> StockSourceCheck:
        """Curated common-commercial entries used as planning assumptions."""
        return next(item for item in self.sources if item.source == "registry")

    @property
    def suppliers(self) -> StockSourceCheck:
        """Exact catalog records with snapshot evidence when reported."""
        return next(item for item in self.sources if item.source == "supplier")

    @property
    def literature(self) -> StockSourceCheck:
        """Indexed mentions of the exact form."""
        return next(item for item in self.sources if item.source == "literature")

    def terminal_evidence(
        self, *, allow_common_commercial: bool = True, allow_supplier_purchase: bool = False,
    ) -> str | None:
        """Return the planning stop basis permitted by the requested policy."""
        matched = {item.source for item in self.sources if item.status == "matched"}
        if "local" in matched:
            return "local_stock_list"
        if allow_common_commercial and "registry" in matched:
            return "common_commercial_registry"
        if allow_supplier_purchase and self.supplier_in_stock:
            return "supplier_purchase_required"
        return None

    def to_dict(self) -> dict[str, Any]:
        """Serialize the assessment and every source outcome."""
        return asdict(self)


@lru_cache(maxsize=100_000)
def stock_identity(smiles: str) -> tuple[MoleculeIdentity | None, str | None]:
    """Normalize exact forms representable by the current stock indexes."""
    if not smiles.strip():
        return None, "invalid_structure"
    if "|" in smiles:
        canonical = canonical_material_side(smiles)
        if canonical is None:
            return None, "invalid_structure"
        if "|" in canonical:
            return None, "enhanced_stereo_not_indexed"
        smiles = canonical
    identity = molecule_identity(smiles)
    if identity is None or not identity.canonical_smiles or "*" in identity.canonical_smiles:
        return None, "invalid_structure"
    return identity, None


def _level_one_columns(index: CanonicalMoleculeIndex) -> tuple[str, ...]:
    columns = index.provenance_columns()
    if "material_id" not in columns:
        raise ValueError("Expected an index built from the local stocking list")
    return columns


def check_level1_stock_access(path: Path) -> dict[str, Any]:
    """Exercise a read-only exact lookup in this process without asserting supply."""
    result = {"schema_version": "level1_stock_access.v1", "path": str(path.resolve()),
              "scope": "index_read_access", "registry_included": None}
    try:
        with CanonicalMoleculeIndex(path) as index:
            columns = _level_one_columns(index)
            index.lookup("O", exact_smiles_only=True, provenance_limit=1)
    except FileNotFoundError as exc:
        return {**result, "status": "missing", "error": str(exc)}
    except (OSError, sqlite3.Error, ValueError) as exc:
        return {**result, "status": "unavailable", "error": str(exc)}
    return {**result, "status": "readable", "registry_included": "source_kind" in columns}


class StockChecker:
    """Open each index once per lookup session and reuse exact-match results."""

    def __init__(self, sources: StockSources) -> None:
        self._specs: tuple[tuple[SourceName, Path, type[CanonicalMoleculeIndex] | type[StockPortfolio]], ...] = (
            ("local", sources.local, CanonicalMoleculeIndex),
            ("supplier", sources.supplier, StockPortfolio),
            ("literature", sources.literature, CanonicalMoleculeIndex),
        )
        self._stack = ExitStack()
        self._indexes: dict[SourceName, CanonicalMoleculeIndex | StockPortfolio | StockSourceCheck] = {}
        self._cache: dict[str, StockCheck] = {}
        self._has_registry = False

    def __enter__(self) -> StockChecker:
        for name, path, index_type in self._specs:
            try:
                index = self._stack.enter_context(index_type(path))
                if name == "local" and isinstance(index, CanonicalMoleculeIndex):
                    self._has_registry = "source_kind" in _level_one_columns(index)
                if (name == "literature" and isinstance(index, CanonicalMoleculeIndex)
                        and "material_id" in index.provenance_columns()):
                    raise ValueError("A local stock index cannot provide literature evidence")
                self._indexes[name] = index
            except FileNotFoundError:
                self._indexes[name] = StockSourceCheck(name, path.name, "missing")
            except (OSError, sqlite3.Error, ValueError) as exc:
                self._indexes[name] = StockSourceCheck(name, path.name, "error", error=str(exc))
        return self

    def __exit__(self, *exc: object) -> None:
        self._stack.close()
        self._indexes.clear()
        self._cache.clear()

    def unchecked(self, reason: str) -> StockCheck:
        """Keep all sources explicitly unchecked when no exact identity is available."""
        return StockCheck(
            None, "invalid_structure" if reason == "invalid_structure" else "unknown",
            None, False,
            (*tuple(StockSourceCheck(name, path.name, "not_checked") for name, path, _ in self._specs),
             StockSourceCheck("registry", self._specs[0][1].name, "not_checked")),
            reason,
        )

    def check(self, smiles: str) -> StockCheck:
        """Check all sources by exact identity and keep their separate outcomes."""
        if not self._indexes:
            raise RuntimeError("Use StockChecker as a context manager")
        identity, reason = stock_identity(smiles)
        if identity is None:
            return self.unchecked(reason or "invalid_structure")
        canonical = identity.canonical_smiles
        if canonical in self._cache:
            return self._cache[canonical]
        combined, supplier, literature = (
            self._check_source(name, path, identity) for name, path, _ in self._specs
        )
        if combined.status in {"missing", "error"}:
            local, registry = combined, replace(combined, source="registry")
        elif not self._has_registry:
            local = combined
            registry = StockSourceCheck("registry", combined.index_name, "not_checked",
                                        error="Rebuild the Level 1 index to include the registry")
        else:
            local = self._level_one_source(combined, "local")
            registry = self._level_one_source(combined, "registry")
        checks = (local, supplier, literature, registry)
        supplier_in_stock = any(
            record.get("availability_status") == "in_stock"
            and record.get("stock_evidence") in {"supplier_in_stock", "physically_available"}
            for record in supplier.records
        )
        if local.status == "matched" or registry.status == "matched":
            result = StockCheck(canonical, "readily_available", 1, supplier_in_stock, checks)
        elif supplier.status == "matched" or literature.status == "matched":
            result = StockCheck(canonical, "maybe_available", 2, supplier_in_stock, checks)
        else:
            result = StockCheck(canonical, "unknown", None, False, checks)
        self._cache[canonical] = result
        return result

    @staticmethod
    def _level_one_source(combined: StockSourceCheck, source: SourceName) -> StockSourceCheck:
        records = tuple(row for row in combined.records if row.get("source_kind") == source)
        return StockSourceCheck(source, combined.index_name, "matched" if records else "no_match",
                                len(records), records)

    def _check_source(
        self, name: SourceName, path: Path, identity: MoleculeIdentity,
    ) -> StockSourceCheck:
        index = self._indexes[name]
        if isinstance(index, StockSourceCheck):
            return index
        try:
            if isinstance(index, StockPortfolio):
                match = index.lookup(identity, prefer_in_stock=True)
            else:
                match = index.lookup(
                    identity, exact_smiles_only=True,
                    provenance_limit=None if name == "local" else 5,
                )
        except (OSError, sqlite3.Error, ValueError) as exc:
            return StockSourceCheck(name, path.name, "error", error=str(exc))
        if match is None:
            return StockSourceCheck(name, path.name, "no_match")
        return StockSourceCheck(
            name, path.name, "matched", match.occurrence_count, match.source_records,
        )


def check_stock(smiles: str, *, sources: StockSources | None = None) -> StockCheck:
    """Look up one structure against the configured starting-material sources."""
    with StockChecker(sources or StockSources.configured()) as checker:
        return checker.check(smiles)
