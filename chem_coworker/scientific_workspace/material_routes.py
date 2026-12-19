"""Typed views of recorded starting-material checks for one assessed route."""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any

from cas_tools.stock_check import StockCheck

if TYPE_CHECKING:
    from .workspace import ScientificWorkspace


@dataclass(frozen=True)
class RouteMaterial:
    """A route leaf with its stock evidence, planning decision and optional text search."""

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
    """The input inspection receipt and all distinct starting materials for its route."""

    artifact_ref: str
    source_ref: str
    leaves: tuple[RouteMaterial, ...]
    limitations: tuple[str, ...]
    scope: str
    evidence_refs: tuple[str, ...]

    def __iter__(self) -> Iterator[RouteMaterial]:
        return iter(self.leaves)

    def __len__(self) -> int:
        return len(self.leaves)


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
    result = saved["result"]
    return RouteMaterials(
        artifact_ref=event.artifact_ref, source_ref=result["source_ref"],
        leaves=tuple(RouteMaterial.from_leaf(leaf) for leaf in result["leaves"]),
        limitations=tuple(result["limitations"]), scope=result["scope"],
        evidence_refs=tuple(result["evidence_refs"]),
    )
