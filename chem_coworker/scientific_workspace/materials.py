"""Recorded, composable material lookups for condition and route investigations."""

from __future__ import annotations

from collections.abc import Iterable, Iterator
from dataclasses import dataclass, field
from itertools import islice
from typing import TYPE_CHECKING, Any

from rdkit import Chem

from cas_tools.material_discovery import MaterialHit, MaterialSearch
from cas_tools.material_resolution import MaterialIdentity
from cas_tools.stock_check import StockCheck, StockSourceCheck
from condition_recommender.reported_experiments import ReportedComponent

from .material_routes import RouteMaterials, check_route

if TYPE_CHECKING:
    from .precedents import Observation
    from .workspace import ScientificWorkspace


@dataclass(frozen=True, kw_only=True)
class ResolvedMaterial(MaterialIdentity):
    """Offline identity, possibly unresolved, with a replayable evidence reference."""

    artifact_ref: str
    indexes: dict[str, str] = field(repr=False)
    unpinned_indexes: tuple[str, ...]


MaterialInput = str | Chem.Mol | ResolvedMaterial


@dataclass(frozen=True, kw_only=True)
class MaterialMatches(MaterialSearch):
    """A bounded structural search. Counts refer to records, including repeated structures."""

    artifact_ref: str
    indexes: dict[str, str] = field(repr=False)
    unpinned_indexes: tuple[str, ...]

    def __iter__(self) -> Iterator[MaterialHit]:
        return iter(self.hits)

    def __len__(self) -> int:
        return len(self.hits)


@dataclass(frozen=True, kw_only=True)
class SupplierMatches(StockSourceCheck):
    """Supplier snapshot evidence for one exact identity, including source coverage."""

    artifact_ref: str
    identity: MaterialIdentity
    supplier_in_stock: bool
    unpinned_indexes: tuple[str, ...]


@dataclass(frozen=True, kw_only=True)
class MaterialCheck(StockCheck):
    """One exact check, linked to the source component when checking a reported recipe."""

    artifact_ref: str
    identity: MaterialIdentity
    component: ReportedComponent | None
    unpinned_indexes: tuple[str, ...]


@dataclass(frozen=True)
class MaterialBatch:
    """Ordered occurrence-level checks from one receipt, including unresolved inputs."""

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
    """A read-only view over material identities, recorded evidence and local discovery."""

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
        """Resolve a SMILES, CAS, name, registry substance ID or RDKit molecule offline."""
        return ResolvedMaterial.from_dict(self._run("resolve_material", _query(query, kind)))

    def check_stock(self, query: MaterialInput, *, kind: str = "auto") -> MaterialCheck:
        """Inspect local, commercial, suppliers and literature evidence for one exact form."""
        return self.check_many([query], kind=kind)[0]

    def check_many(self, queries: Iterable[MaterialInput], *, kind: str = "auto") -> MaterialBatch:
        """Check up to 500 occurrences in order, opening each stock index once."""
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
        """Find local and registry structures with a concrete SMARTS match witness."""
        return self._search(smarts, "substructure", limit)
