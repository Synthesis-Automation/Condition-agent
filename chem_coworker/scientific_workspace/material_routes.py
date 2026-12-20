"""Typed views of recorded starting-material checks for one assessed route."""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any

from cas_tools.stock_check import StockCheck

from .views.tables import get_row, render_table

if TYPE_CHECKING:
    from .workspace import ScientificWorkspace


def _stock_notes(unpinned: Sequence[str] = ()) -> list[str]:
    notes = ["Offline evidence only. Current stock is unverified."]
    if unpinned:
        notes.append(f"Unpinned indexes={', '.join(unpinned)}")
    return notes


def _stock_flags(stock: StockCheck) -> list[str]:
    flags = [stock.reason] if stock.reason else []
    for source in stock.sources:
        if source.status not in {"matched", "no_match"}:
            flags.append(f"{source.source} {source.status}")
        if source.truncated:
            flags.append(f"{source.source} truncated")
    return flags


@dataclass(frozen=True)
class RouteMaterial:
    """One leaf. Check .stop_reason for route exclusions even when .stock.local matched."""

    smiles: str
    status: str
    stop_expansion: bool
    stop_reason: str
    stock: StockCheck = field(repr=False)
    assessment: dict[str, Any] = field(repr=False)
    assessment_ref: str | None
    source_search_status: str
    captured_source_search: dict[str, Any] | None = field(repr=False)

    @classmethod
    def from_leaf(cls, leaf: dict[str, Any]) -> RouteMaterial:
        """Restore the saved decision, including any route-specific exclusions."""
        assessment = leaf["starting_material_assessment"]
        return cls(
            smiles=leaf["smiles"], status=assessment["status"],
            stop_expansion=assessment["stop_expansion"], stop_reason=assessment["stop_reason"],
            stock=StockCheck.from_dict(assessment["stock_check"]), assessment=assessment,
            assessment_ref=leaf["assessment_ref"], source_search_status=leaf["source_search_status"],
            captured_source_search=leaf["captured_source_search"],
        )


@dataclass(frozen=True)
class RouteMaterials:
    """Distinct starting materials from one assessed route.

    Use .preview() for planning decisions and .get(1).stock for the first leaf's
    offline evidence. A decision to stop expansion does not verify current stock.
    """

    artifact_ref: str
    source_ref: str
    leaves: tuple[RouteMaterial, ...]
    limitations: tuple[str, ...]
    scope: str
    evidence_refs: tuple[str, ...]

    @classmethod
    def from_result(cls, ref: str, result: dict[str, Any]) -> RouteMaterials:
        """Restore the saved route material decisions without checking stock again."""
        return cls(
            artifact_ref=ref, source_ref=result["source_ref"],
            leaves=tuple(RouteMaterial.from_leaf(leaf) for leaf in result["leaves"]),
            limitations=tuple(result["limitations"]), scope=result["scope"],
            evidence_refs=tuple(result["evidence_refs"]),
        )

    def __iter__(self) -> Iterator[RouteMaterial]:
        return iter(self.leaves)

    def __len__(self) -> int:
        return len(self.leaves)

    def __repr__(self) -> str:
        return self.preview(limit=3)

    def get(self, row_id: int) -> RouteMaterial:
        """Return a saved route leaf by its one-based row ID."""
        return get_row(self.leaves, row_id)

    def preview(
        self, *, columns: Sequence[str] | None = None, limit: int = 10, offset: int = 0,
    ) -> str:
        """Show recorded route decisions and limitations without repeating any checks."""
        rows = [{
            "id": i, "smiles": leaf.smiles, "status": leaf.status, "stock": leaf.stock.status,
            "stop_expansion": leaf.stop_expansion, "stop_reason": leaf.stop_reason,
            "source_search_status": leaf.source_search_status, "assessment_ref": leaf.assessment_ref,
            "flags": [*([leaf.status] if not leaf.stop_expansion else []), *_stock_flags(leaf.stock)],
        } for i, leaf in enumerate(self, 1)]
        notes = _stock_notes()
        if self.limitations:
            notes.append(f"{len(self.limitations)} limitation(s) in .limitations")
        return render_table(
            rows, title="Route materials", columns=columns, limit=limit, offset=offset,
            default=("smiles", "status", "stop_expansion", "stop_reason"),
            available=("id", "smiles", "status", "stock", "stop_expansion", "stop_reason",
                       "source_search_status", "assessment_ref", "flags"), notes=notes,
        )


def check_route(
    workspace: ScientificWorkspace, source_ref: str, *,
    leaf_queries: list[dict[str, Any]] | None = None, source_refs: list[str] | None = None,
) -> RouteMaterials:
    """Inspect an assessed proposal or revision, optionally searching captured source text.

    Use the returned artifact_ref in compare_route_proposals input_refs. Each
    assessment_ref identifies a prior individual check only when one was reused.
    """
    event = workspace.run("inspect_route_inputs", {
        "source_ref": source_ref, "leaf_queries": leaf_queries, "source_refs": source_refs,
    })
    saved = workspace.store.read_artifact(event.artifact_ref)
    if saved["execution_status"] != "completed":
        message = saved.get("error", {}).get("message", saved["execution_status"])
        raise ValueError(f"inspect_route_inputs failed ({event.artifact_ref}): {message}")
    return RouteMaterials.from_result(event.artifact_ref, saved["result"])
