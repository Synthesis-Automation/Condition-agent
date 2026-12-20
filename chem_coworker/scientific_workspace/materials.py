"""Recorded, composable material lookups for condition and route investigations."""

from __future__ import annotations

from collections.abc import Iterable, Iterator, Sequence
from dataclasses import dataclass, field, fields
from itertools import islice
from typing import TYPE_CHECKING, Any

from rdkit import Chem

from cas_tools.material_discovery import MaterialHit, MaterialSearch
from cas_tools.material_resolution import MaterialIdentity
from cas_tools.stock_check import StockCheck, StockSourceCheck
from condition_recommender.reported_experiments import ReportedComponent

from .material_routes import RouteMaterials, _stock_flags, _stock_notes, check_route
from .views.tables import get_row, render_table

if TYPE_CHECKING:
    from .precedents import Observation
    from .workspace import ScientificWorkspace


@dataclass(frozen=True, kw_only=True)
class ResolvedMaterial(MaterialIdentity):
    """Check .status before using .mol. Inspect .candidates and .warnings for ambiguity."""

    artifact_ref: str
    indexes: dict[str, str] = field(repr=False)
    unpinned_indexes: tuple[str, ...]

    def __repr__(self) -> str:
        query = self.query if len(self.query) <= 80 else self.query[:79] + "…"
        smiles = self.smiles if not self.smiles or len(self.smiles) <= 120 else "<see .smiles>"
        return (f"ResolvedMaterial(query={query!r}, status={self.status!r}, "
                f"smiles={smiles!r}, candidates={len(self.candidates)}, "
                f"warnings={len(self.warnings)}, unpinned_indexes={len(self.unpinned_indexes)})")


MaterialInput = str | Chem.Mol | ResolvedMaterial


@dataclass(frozen=True, kw_only=True)
class MaterialMatches(MaterialSearch):
    """Local or registry matches. Use .preview() then .get(1) for the first saved record.

    Counts include repeated structures. A match alone cannot establish interchangeability.
    """

    artifact_ref: str
    indexes: dict[str, str] = field(repr=False)
    unpinned_indexes: tuple[str, ...]

    def __iter__(self) -> Iterator[MaterialHit]:
        return iter(self.hits)

    def __len__(self) -> int:
        return len(self.hits)

    def __repr__(self) -> str:
        return self.preview(limit=3)

    def get(self, row_id: int) -> MaterialHit:
        """Return the exact saved local or registry entry by one-based row ID."""
        return get_row(self.hits, row_id)

    def preview(
        self, *, columns: Sequence[str] | None = None, limit: int = 10, offset: int = 0,
    ) -> str:
        """Show structural matches, preserving duplicate records and scan bounds."""
        rows = [dict(vars(hit), id=i, flags=hit.name_status) for i, hit in enumerate(self, 1)]
        notes = _stock_notes(self.unpinned_indexes)
        notes.append(f"{self.matched_count} matches in {self.scanned_count} scanned. No interchangeability claim.")
        if self.truncated:
            notes.append("Search truncated.")
        if self.warnings:
            notes.append(f"{len(self.warnings)} warning(s)")
        return render_table(
            rows, title=f"{self.mode} ({self.status})", columns=columns, limit=limit, offset=offset,
            default=("name", "canonical_smiles", "source_kind", "similarity"),
            available=("id", *(f.name for f in fields(MaterialHit)), "flags"), notes=notes,
        )


@dataclass(frozen=True, kw_only=True)
class SupplierMatches(StockSourceCheck):
    """Dated supplier records for one exact form. Current availability is unverified.

    Use .preview() and .get(1) for the first listing. Check .truncated for omitted records.
    """

    artifact_ref: str
    identity: MaterialIdentity
    supplier_in_stock: bool
    unpinned_indexes: tuple[str, ...]

    def __repr__(self) -> str:
        return self.preview(limit=3)

    def get(self, row_id: int) -> dict[str, str]:
        """Return the saved supplier snapshot entry by one-based row ID."""
        return get_row(self.records, row_id)

    def preview(
        self, *, columns: Sequence[str] | None = None, limit: int = 10, offset: int = 0,
    ) -> str:
        """Distinguish catalog listings and snapshot dates from current availability."""
        rows = [dict(record, id=i, flags=record.get("source_role"))
                for i, record in enumerate(self.records, 1)]
        notes = _stock_notes(self.unpinned_indexes)
        notes.append(f"Identity {self.identity.status}, {len(self.identity.warnings)} warning(s)")
        if self.truncated:
            notes.append(f"Records truncated from {self.occurrence_count}")
        return render_table(
            rows, title=f"Supplier snapshots ({self.status})", columns=columns, limit=limit, offset=offset,
            default=("supplier", "supplier_record_id", "snapshot_date", "availability_status"),
            available=("id", "supplier", "source_collection", "snapshot_date", "availability_status",
                       "stock_evidence", "terminal_eligible", "region", "source_url", "terms_url",
                       "supplier_record_id", "source_role", "flags"), notes=notes,
        )


@dataclass(frozen=True, kw_only=True)
class MaterialCheck(StockCheck):
    """Offline evidence for one exact form. Check .identity.status before interpreting .status.

    Inspect .local, .commercial, .suppliers and .literature separately. A local list
    match carries no quantity claim. Supplier stock flags refer to saved snapshots.
    """

    artifact_ref: str
    identity: MaterialIdentity
    component: ReportedComponent | None
    unpinned_indexes: tuple[str, ...]

    def __repr__(self) -> str:
        return _preview_checks((self,), "Material", _stock_notes(self.unpinned_indexes))


def _preview_checks(
    checks: Sequence[MaterialCheck], title: str, notes: Sequence[str], *,
    columns: Sequence[str] | None = None, limit: int = 10, offset: int = 0,
) -> str:
    rows = []
    for i, check in enumerate(checks, 1):
        identity = check.identity
        component = check.component
        flags = _stock_flags(check)
        if identity.status != "resolved":
            flags.insert(0, identity.status)
        if identity.warnings:
            flags.insert(0, f"{len(identity.warnings)} identity warning(s)")
        rows.append({
            "id": i, "query": identity.query, "identity": identity.status, "name": identity.name,
            "smiles": identity.smiles, "cas": identity.cas, "status": check.status, "flags": flags,
            "source_name": component.name if component else None,
            "source_role": component.source_role if component else None,
            "stage_index": component.stage_index if component else None,
            **{s.source: s.status for s in check.sources},
        })
    return render_table(
        rows, title=title, columns=columns, limit=limit, offset=offset,
        default=("query", "identity", "local", "registry", "supplier", "literature"),
        available=("id", "query", "identity", "name", "smiles", "cas", "status", "source_name",
                   "source_role", "stage_index", "local", "registry", "supplier", "literature", "flags"),
        notes=notes,
    )


@dataclass(frozen=True)
class MaterialBatch:
    """Ordered checks, including repeated and unresolved inputs.

    Use .preview() for source coverage. Row ID 1 maps to .get(1) or [0].
    For a recipe, .get(1).component retains the reported ingredient.
    """

    artifact_ref: str
    status: str
    scope: str
    checks: tuple[MaterialCheck, ...] = field(repr=False)
    unpinned_indexes: tuple[str, ...]
    warnings: tuple[str, ...]
    source_ref: str | None
    observation_id: str | None
    recipe_id: str | None
    source_transfer_blocked: bool | None
    declared_absences: tuple[str, ...]

    def __iter__(self) -> Iterator[MaterialCheck]:
        return iter(self.checks)

    def __len__(self) -> int:
        return len(self.checks)

    def __getitem__(self, index: int) -> MaterialCheck:
        return self.checks[index]

    def __repr__(self) -> str:
        return self.preview(limit=3)

    def get(self, row_id: int) -> MaterialCheck:
        """Return the saved occurrence by one-based row ID. Brackets remain zero-based."""
        return get_row(self.checks, row_id)

    def preview(
        self, *, columns: Sequence[str] | None = None, limit: int = 10, offset: int = 0,
    ) -> str:
        """Show each requested occurrence without opening any stock indexes."""
        notes = _stock_notes(self.unpinned_indexes)
        if self.source_transfer_blocked:
            notes.append("Source transfer blocked.")
        if self.declared_absences:
            notes.append(f"Declared absent {', '.join(self.declared_absences)}")
        if self.warnings:
            notes.append(f"{len(self.warnings)} warning(s)")
        return _preview_checks(self.checks, f"Materials ({self.status})", notes,
                               columns=columns, limit=limit, offset=offset)

    @classmethod
    def from_result(cls, result: dict[str, Any]) -> MaterialBatch:
        """Restore the saved evidence, without reopening any compound index."""
        ref = result["artifact_ref"]
        unpinned = result["unpinned_indexes"]
        checks = tuple(MaterialCheck(
            **vars(StockCheck.from_dict(row["stock"])), artifact_ref=ref,
            identity=MaterialIdentity.from_dict(row["identity"]),
            component=ReportedComponent.from_dict(row["component"]) if "component" in row else None,
            unpinned_indexes=unpinned,
        ) for row in result["checks"])
        return cls(ref, result["status"], result["scope"], checks, unpinned,
                   tuple(result.get("warnings", ())), result.get("source_ref"),
                   result.get("observation_id"), result.get("recipe_id"),
                   result.get("source_transfer_blocked"), tuple(result.get("declared_absences", ())))


def _query(value: MaterialInput, kind: str) -> dict[str, str]:
    if isinstance(value, str):
        return {"query": value, "kind": kind}
    if kind not in {"auto", "smiles"}:
        raise ValueError("Typed material inputs require kind='auto' or 'smiles'")
    if isinstance(value, ResolvedMaterial):
        if not value.smiles:
            raise ValueError("Resolve identifier ambiguity before using this identity as a structure")
        return {"query": value.smiles, "kind": "smiles"}
    if not isinstance(value, Chem.Mol):
        raise TypeError("Expected text, an RDKit molecule or a resolved material")
    if any(atom.HasQuery() for atom in value.GetAtoms()) or any(bond.HasQuery() for bond in value.GetBonds()):
        raise ValueError("Use search_substructure for molecular queries")
    # Keep enhanced stereo groups so unsupported forms cannot become a single stereoisomer.
    smiles = Chem.MolToCXSmiles(value, Chem.SmilesWriteParams(), Chem.CXSmilesFields.CX_ENHANCEDSTEREO)
    return {"query": smiles, "kind": "smiles"}


def _refs(values: Iterable[MaterialInput]) -> tuple[str, ...]:
    return tuple(dict.fromkeys(v.artifact_ref for v in values if isinstance(v, ResolvedMaterial)))


@dataclass(frozen=True)
class MaterialLibrary:
    """Check exact forms against offline indexes and inspect the evidence by source.

    Start with batch = w.materials().check_many(["CO", "CCO"], kind="smiles").
    Print batch.preview() and inspect batch.get(1).local. For reported ingredients,
    pass a saved Observation to check_recipe(). Current inventory is unverified.
    """

    workspace: ScientificWorkspace = field(repr=False)

    def _run(
        self, name: str, arguments: dict[str, Any], refs: tuple[str, ...] = (),
    ) -> dict[str, Any]:
        event = self.workspace.run(name, arguments, evidence_refs=refs)
        saved = self.workspace.store.read_artifact(event.artifact_ref)
        if saved["execution_status"] != "completed":
            message = saved.get("error", {}).get("message", saved["execution_status"])
            raise ValueError(f"{name} failed ({event.artifact_ref}): {message}")
        result = saved["result"]
        return {**result, "artifact_ref": event.artifact_ref,
                "unpinned_indexes": tuple(result["unpinned_indexes"])}

    def resolve(self, query: str | Chem.Mol, *, kind: str = "auto") -> ResolvedMaterial:
        """Resolve an RDKit molecule or text. Set kind to smiles, cas, name or substance_id
        when known. Auto detection can flag text such as CO as ambiguous.
        """
        return ResolvedMaterial.from_dict(self._run("resolve_material", _query(query, kind)))

    def check_stock(self, query: MaterialInput, *, kind: str = "auto") -> MaterialCheck:
        """Inspect local, commercial, suppliers and literature evidence for one exact form."""
        return self.check_many([query], kind=kind)[0]

    def check_many(self, queries: Iterable[MaterialInput], *, kind: str = "auto") -> MaterialBatch:
        """Check up to 500 inputs in order. Use kind="smiles" for a list of structures."""
        if isinstance(queries, (str, bytes)):
            raise TypeError("Supply a collection of inputs or use check_stock for a single item")
        values = tuple(islice(queries, 501))
        args = {"queries": [_query(q, kind) for q in values]}
        return MaterialBatch.from_result(self._run("check_materials", args, _refs(values)))

    def find_suppliers(self, query: MaterialInput, *, kind: str = "auto") -> SupplierMatches:
        """Return the exact supplier snapshot with total count and bounded records."""
        check = self.check_stock(query, kind=kind)
        return SupplierMatches(**vars(check.suppliers), artifact_ref=check.artifact_ref,
                               identity=check.identity, supplier_in_stock=check.supplier_in_stock,
                               unpinned_indexes=check.unpinned_indexes)

    def check_recipe(self, observation: Observation) -> MaterialBatch:
        """Read a saved observation's reported ingredients, keeping stages and repetitions."""
        return MaterialBatch.from_result(self._run("check_recipe_materials", {
            "source_ref": observation.artifact_ref, "observation_id": observation.observation_id,
        }))

    def check_route(
        self, source_ref: str, *, leaf_queries: list[dict[str, Any]] | None = None,
        source_refs: list[str] | None = None,
    ) -> RouteMaterials:
        """Inspect assessed route leaves with the recorded exclusions and planning policy."""
        return check_route(self.workspace, source_ref, leaf_queries=leaf_queries, source_refs=source_refs)

    def _search(
        self, query: MaterialInput, mode: str, limit: int, min_similarity: float = 0.5,
    ) -> MaterialMatches:
        result = self._run("search_materials", {
            "query": _query(query, "smiles")["query"], "mode": mode,
            "limit": limit, "min_similarity": min_similarity,
        }, _refs((query,)))
        return MaterialMatches.from_dict(result)

    def find_forms(self, query: MaterialInput, *, limit: int = 10) -> MaterialMatches:
        """Explore alternative local or registry forms of a SMILES, molecule or resolved identity."""
        return self._search(query, "forms", limit)

    def find_analogues(
        self, query: MaterialInput, *, limit: int = 10, min_similarity: float = 0.5,
    ) -> MaterialMatches:
        """Find similar local or registry structures for a SMILES, molecule or resolved identity."""
        return self._search(query, "analogues", limit, min_similarity)

    def search_substructure(self, smarts: str, *, limit: int = 10) -> MaterialMatches:
        """Find local and registry SMARTS matches. Hit atom_indices use canonical_smiles order."""
        return self._search(smarts, "substructure", limit)
