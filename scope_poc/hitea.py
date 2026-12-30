"""Source-local observations for the HiTEA UV-area screen, without yield inference."""

from __future__ import annotations

import gzip
from collections.abc import Iterator
from dataclasses import dataclass
from functools import lru_cache
from math import isfinite
from pathlib import Path
from typing import Any, Literal

import orjson

from condition_recommender.conversion.identities import canonical_reaction_identity
from reactive_taxonomy.reaction_core.keys import digest

SOURCE = Path(
    "datasets/intermediate_datasets/single_step/HiTEA/"
    "8_SEPT_APPROVED_full_dataset.csv.observations.jsonl.gz"
)
Status = Literal["numeric", "missing", "invalid"]


@dataclass(frozen=True)
class HiTeaReading:
    """One well with the intended target and UV response. Mapping is source-supplied."""

    reaction: str
    recipe: str
    recipe_description: str
    screen: str
    observation_id: str
    source_id: str
    source_row_number: int
    value: float | None
    mapped: str
    status: Status
    review_reason: str = ""


@lru_cache(maxsize=4096)
def _canonical(mapped: str) -> str:
    identity = canonical_reaction_identity(mapped)
    return identity.canonical_reaction_smiles if identity else ""


def _reading(outcomes: list[dict]) -> tuple[float | None, Status]:
    matches = [o for o in outcomes if o["outcome_type"] == "uv_area_yield_pct"]
    if not matches:
        return None, "missing"
    if len(matches) != 1 or matches[0].get("unit") != "percent":
        return None, "invalid"
    value = matches[0].get("value")
    if value is None:
        return None, "invalid" if matches[0].get("raw_value") else "missing"
    if type(value) not in (int, float) or not isfinite(value) or not 0 <= value <= 100:
        return None, "invalid"
    return float(value), "numeric"


def _amount(item: dict) -> str:
    amount = item.get("amount") or {}
    value = amount.get("value")
    if value is None:
        value = amount.get("raw_value")
    if value is None or value == "":
        return ""
    unit = amount.get("unit", "")
    return f" {value} {'eq' if unit == 'equivalent' else unit}".rstrip()


def _recipe(row: dict[str, Any]) -> tuple[str, str]:
    """Retain declared groups, amounts and stage conditions in a source-local identity."""
    cond = row["conditions"]
    components = sorted(cond["components"], key=lambda c: c["component_key"])
    groups = sorted(cond["component_groups"], key=lambda g: g["group_key"])
    stages = sorted(cond["stages"], key=lambda s: s["stage_index"])
    raw = row.get("raw_fields", {})
    # Explicit amounts may survive in the source even if the corresponding ID is missing.
    formulation = {
        k: v
        for k, v in raw.items()
        if v
        and (
            k.lower().startswith(("reactant_", "reagent_", "catalyst_", "solvent_"))
            or k in ("Reaction_T", "Reaction_Time_hrs", "Product_UV_Analysis_Wavelength_nm")
        )
    }
    payload = dict(
        components=components,
        groups=groups,
        stages=stages,
        source_formulation=formulation,
        absences=cond.get("declared_absences", []),
    )
    if not components:
        # A missing formulation must not create spurious replicate groups.
        payload["unknown_formulation"] = row["observation_id"]
    labels = {}
    for c in components:
        ids = {i["identifier_type"]: i["value"] for i in c["identifiers"]}
        name = ids.get("name") or ids.get("mfcd") or ids.get("smiles") or "unidentified"
        labels[c["component_key"]] = name + _amount(c)
    parts = []
    for group in groups:
        members = [
            labels.pop(c["component_key"])
            for c in components
            if c.get("group_key") == group["group_key"]
        ]
        name = group.get("display_name") or " + ".join(members) or "unidentified"
        parts.append(name + _amount(group))
    parts.extend(labels.values())
    if not components:
        parts.append("Components unreported")
    for stage in stages:
        for field, unit in (("temperature_c", "°C"), ("time_h", "h")):
            if stage.get(field) is not None:
                parts.append(f"{stage[field]:g} {unit}")
    if wavelength := raw.get("Product_UV_Analysis_Wavelength_nm"):
        parts.append(f"UV {wavelength} nm")
    return digest("HiTEA.recipe.v2", payload), " · ".join(parts)


def _check_fields(reaction: str, raw: dict[str, Any]) -> str:
    """Compare the supplied reaction with the independently deposited structure fields."""
    if not reaction:
        return "missing_or_invalid_reaction"
    left, _, target = reaction.split(">")
    if target in left.split("."):
        return "target_already_in_inputs"
    inputs = ".".join(
        raw[k]
        for k in ("Reactant_1_SMILES", "reactant_2_SMILES", "reactant_3_SMILES")
        if raw.get(k)
    )
    if not inputs or not raw.get("PRODUCT_STRUCTURE"):
        return "missing_structure_fields"
    if _canonical(inputs + ">>" + target) != reaction:
        return "reactant_fields_disagree"
    if _canonical(inputs + ">>" + raw["PRODUCT_STRUCTURE"]) != reaction:
        return "product_field_disagrees"
    return ""


def iter_hitea(path: Path = SOURCE) -> Iterator[HiTeaReading]:
    """Read canonical HiTEA rows. Empty reactions are ineligible for exact matching."""
    with gzip.open(path, "rb") as stream:
        for line in stream:
            row = orjson.loads(line)
            source = row["source"]
            if source["corpus_id"] != "hitea":
                raise ValueError("Expected HiTEA observations")
            mapped = row["reaction"].get("reaction_smiles") or ""
            reaction = _canonical(mapped)
            recipe, description = _recipe(row)
            value, status = _reading(row["outcomes"])
            yield HiTeaReading(
                reaction=reaction,
                recipe=recipe,
                recipe_description=description,
                screen=source["source_groups"]["screen_id"],
                observation_id=row["observation_id"],
                source_id=source["source_record_id"],
                source_row_number=source["source_row_number"],
                value=value,
                mapped=mapped,
                status=status if reaction else "invalid",
                review_reason=_check_fields(reaction, row.get("raw_fields", {})),
            )
