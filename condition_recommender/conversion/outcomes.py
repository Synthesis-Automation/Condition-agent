"""Shared measurement contract for reported single-step yields."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from math import isclose, isfinite
from typing import Any, Literal

from reactive_taxonomy.chemistry.molecule_components import canonical_material_side
from reactive_taxonomy.chemistry.reaction_smiles import split_reaction_fields
from reactive_taxonomy.fragment_search import indexed_product

from ..ingestion.measurement_text import YIELD_SEGMENT

# Historical adapters that can emit several product-specific assays for one observation.
# Compact indexes from before v10.6 must retrieve these assays before transferring a yield.
LEGACY_MULTIPLE_ASSAY_DATASETS = frozenset({"literature_reaction_dataset", "cbyd"})

STEP_YIELD_TYPES = frozenset({
    "reported_yield_pct", "reported_product_yield_pct", "uv_area_yield_pct",
})


def has_step_yield_scope(outcome: Mapping[str, Any]) -> bool:
    """Recognize supported measurement types and honor explicit source scope."""
    metadata = outcome.get("metadata") or {}
    return (
        outcome.get("outcome_type") in STEP_YIELD_TYPES
        and metadata.get("primary_eligible", True) is True
        and metadata.get("scope") in {None, "", "step", "single_step", "product"}
    )


@dataclass(frozen=True)
class TargetYield:
    """One target-specific interpretation of all reported single-step assays."""

    status: Literal["measured", "trace", "unusable", "unreported"]
    value_pct: float | None = None
    outcome_types: tuple[str, ...] = ()
    measurement_bases: tuple[str, ...] = ()
    warnings: tuple[str, ...] = ()

    @property
    def outcome_status(self) -> str:
        """Return the admission status corresponding to this assay interpretation."""
        return {
            "measured": "usable", "unreported": "missing",
            "trace": "reported_trace", "unusable": "invalid",
        }[self.status]


def project_target_yield(reaction_smiles: str, outcomes: Iterable[Mapping[str, Any]], *,
                         preserve_enhanced_stereo: bool = False) -> TargetYield:
    """Select consistent target assays, preserving contradictory and off-target evidence."""
    assays = tuple(item for item in outcomes if has_step_yield_scope(item))
    if not assays:
        return TargetYield("unreported")
    fields = split_reaction_fields(reaction_smiles)
    if len(fields) != 3 or not fields[-1]:
        return TargetYield("unreported", warnings=("MEASUREMENT_TARGET_UNRESOLVED",))
    def product_identity(smiles: str) -> str | None:
        try:
            return canonical_material_side(smiles) if preserve_enhanced_stereo else indexed_product(smiles)[0]
        except (TypeError, ValueError):
            return None

    target = product_identity(fields[-1])
    if not target:
        return TargetYield("unreported", warnings=("MEASUREMENT_TARGET_UNRESOLVED",))
    values: set[float] = set()
    outcome_types: set[str] = set()
    bases: set[str] = set()
    trace = invalid = False
    warnings: set[str] = set()
    product_fields = ("product_smiles", "target_smiles", "product_position", "product_cas")
    attributed = any(
        any((item.get("metadata") or {}).get(key) is not None for key in product_fields)
        for item in assays
    )
    for item in assays:
        metadata = item.get("metadata") or {}
        if attributed and not any(metadata.get(key) is not None for key in product_fields):
            warnings.add("UNATTRIBUTED_YIELD_WITH_PRODUCT_SPECIFIC_ASSAYS")
            continue
        product = metadata.get("product_smiles") or metadata.get("target_smiles")
        if product:
            if product_identity(product) != target:
                warnings.add("NONMATCHING_MEASUREMENT_PRODUCT")
                continue
        elif ("." in target or metadata.get("product_position") not in (None, 1, "1")
              or (metadata.get("product_cas") and metadata.get("product_position") is None)):
            warnings.add("MEASUREMENT_TARGET_UNRESOLVED")
            continue
        outcome_types.add(str(item["outcome_type"]))
        basis = str(metadata.get("measurement_basis") or "").strip()
        if item["outcome_type"] == "uv_area_yield_pct" and not basis:
            basis = "UV area"
        raw_value = item.get("raw_value")
        reported = "" if raw_value is None else str(raw_value).strip().casefold()
        labeled = YIELD_SEGMENT.fullmatch(reported)
        labels = set()
        if labeled:
            labels = {name.casefold() for name in (labeled["prefix"], labeled["suffix"]) if name}
        if basis and basis != "source_unspecified":
            if labels and labels != {basis.casefold()}:
                invalid = True
            bases.add(basis)
        else:
            bases.update(labels or {"source_unspecified"})
            if len(labels) > 1:
                invalid = True
        if str(item.get("unit") or "").casefold() not in ("percent", "%", "pct"):
            invalid = True
            continue
        number = item.get("value")
        if reported in ("trace", "traces"):
            trace = True
            if number is not None:
                invalid = True
        elif number is not None:
            if type(number) not in (float, int) or not isfinite(number) or not 0 <= number <= 100:
                invalid = True
            else:
                if reported:
                    try:
                        # Published text and a parsed float32 may differ in trailing digits.
                        text_value = labeled["value"] if labeled else reported.removesuffix("%")
                        if not isclose(float(text_value), number, rel_tol=1e-6):
                            invalid = True
                    except ValueError:
                        invalid = True
                values.add(number)
        elif reported:
            invalid = True
    if invalid or len(values) > 1 or (values and trace):
        status = "unusable"
        warnings.add("TARGET_YIELD_AMBIGUOUS_OR_UNUSABLE")
    elif trace:
        status = "trace"
    elif values:
        status = "measured"
    else:
        status = "unreported"
    return TargetYield(
        status, next(iter(values)) if status == "measured" else None,
        tuple(sorted(outcome_types)), tuple(sorted(bases)), tuple(sorted(warnings)),
    )


def retained_target_yield(record: Mapping[str, Any]) -> TargetYield | None:
    """Reproject original assays only when they belong to this canonical observation."""
    source = record.get("source") or {}
    if source.get("source_transfer_blocked"):
        return TargetYield("unusable", warnings=("SOURCE_EVIDENCE_REQUIRES_REVIEW",))
    original = (source.get("raw_fields") or {}).get("source_observation") or {}
    if "outcomes" not in original:
        return None
    reaction_smiles = str(record.get("reaction_smiles") or "")
    source_smiles = (original.get("reaction") or {}).get("reaction_smiles")
    if (source_smiles and source_smiles != reaction_smiles) or (
        original.get("observation_id") and original["observation_id"] != record.get("observation_id")
    ):
        raise ValueError("Source measurements disagree with canonical observation identity")
    return project_target_yield(reaction_smiles, original["outcomes"] or ())
