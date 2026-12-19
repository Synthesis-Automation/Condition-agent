"""Adapt exact material checks to a baseline and saved source observations."""

from __future__ import annotations

from dataclasses import asdict
from typing import TYPE_CHECKING, Any

from cas_tools.material_checks import MaterialRequest, check_materials
from cas_tools.material_resolution import MATERIAL_KINDS
from cas_tools.stock_check import StockSources
from condition_recommender.reported_experiments import ReportedComponent

from .step_selection import _call

if TYPE_CHECKING:
    from ..core.store import InvestigationStore


def index_context(
    store: InvestigationStore, sources: StockSources, *, local_only: bool = False,
) -> dict[str, Any]:
    """Distinguish baseline files from environment defaults in each saved lookup."""
    artifacts = store.manifest["baseline"]["artifacts"]
    paths = {"local_stock_index": sources.local}
    if not local_only:
        paths.update(stock_portfolio=sources.supplier, literature_molecule_index=sources.literature)
    return {
        "indexes": {key: str(path.resolve()) for key, path in paths.items()},
        "unpinned_indexes": tuple(key for key in paths if key not in artifacts),
    }


def material_batch(
    store: InvestigationStore, sources: StockSources, queries: list[str | dict[str, str]],
    kind: str = "auto",
) -> dict[str, Any]:
    """Parse a bounded list of strings or explicit query/kind pairs."""
    if not isinstance(queries, list) or not 1 <= len(queries) <= 500:
        raise ValueError("Supply 1..500 material queries")
    requests = []
    for value in queries:
        if isinstance(value, str):
            value = {"query": value}
        if (not isinstance(value, dict) or set(value) - {"query", "kind"}
                or not isinstance(value.get("query"), str)):
            raise ValueError("Expected a query string or a pair of query and kind")
        selected = value.get("kind", kind)
        if selected not in MATERIAL_KINDS:
            raise ValueError(f"Unknown material identifier kind {selected!r}")
        requests.append(MaterialRequest(value["query"], selected))
    return _batch(store, sources, requests)


def _batch(
    store: InvestigationStore, sources: StockSources, requests: list[MaterialRequest],
) -> dict[str, Any]:
    checks = check_materials(sources, requests) if requests else ()
    return {
        "schema_version": "material_checks.v1", "status": "checked",
        "scope": "exact_form_evidence", "availability_verified": False,
        "checks": [asdict(item) for item in checks], "returned_count": len(checks),
        **index_context(store, sources),
    }


def recipe_materials(
    store: InvestigationStore, sources: StockSources, source_ref: str, observation_id: str,
) -> dict[str, Any]:
    """Read the recorded source components, preserving order, stage and repeated occurrences."""
    saved = _call(store, source_ref, {"read_precedent_observations", "review_condition_leads"})
    records = [r for r in saved["result"]["records"] if r["observation_id"] == observation_id]
    if len(records) != 1:
        raise ValueError("Expected exactly one matching observation in source_ref")
    row = records[0]
    report = row.get("reported")
    components = tuple(ReportedComponent.from_dict(c) for c in (report or {}).get("components", ()))
    requests = [MaterialRequest(c.raw_identifier, c.identifier_type, c.source_identifiers)
                for c in components]
    result = _batch(store, sources, requests)
    for check, component in zip(result["checks"], components, strict=True):
        check["component"] = asdict(component)
    return {
        **result, "status": "no_report" if report is None else "checked" if components else "no_components",
        "scope": "reported_condition_components", "source_ref": source_ref,
        "observation_id": observation_id, "recipe_id": row["recipe_id"],
        "source_transfer_blocked": row["source_transfer_blocked"], "warnings": row["warnings"],
        "declared_absences": (report or {}).get("declared_absences", ()),
    }
