"""Bind reported route fields to recorded experiments at publication time."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

from reactive_taxonomy.chemistry.molecule_components import join_molecule_components
from reactive_taxonomy.chemistry.reaction_smiles import split_reaction_fields

from ..adapters.source_fields import SourceFieldPassage, field_passage
from ..adapters.literature_reactions import prepared_literature_reaction
from .step_precedents import _structure_key

if TYPE_CHECKING:
    from ..core.store import InvestigationStore
    from .answer_contracts import AnswerSource, AnswerStep


@dataclass(frozen=True)
class _FieldEvidence:
    scope: tuple[str, str]
    passage: SourceFieldPassage | None = None
    conditions: tuple[str, ...] = ()
    yields: tuple[str, ...] = ()

    def supports(self, field: str, text: str) -> bool:
        if self.passage:
            return self.passage.supports(field, text)
        return text in (self.conditions if field == "conditions" else self.yields)


def _indexed_evidence(records: list[dict[str, Any]], locator: str, key: tuple[str, str]) -> _FieldEvidence | None:
    """Select one exact deposited observation and stage, preserving the target of a yield."""
    from condition_recommender.conversion.outcomes import project_target_yield

    identity, _, stage_id = locator.rpartition("/stage/")
    matches = [row for row in records if row.get("observation_id") == identity]
    if not stage_id or len(matches) != 1:
        return None
    row = matches[0]
    raw = (row.get("source", {}).get("raw_fields", {}).get("source_observation") or {})
    reaction = raw.get("reaction", {}).get("reaction_smiles") or ""
    parts = split_reaction_fields(reaction)
    if len(parts) != 3 or _structure_key(parts[0], parts[2]) != key:
        return None
    conditions = raw.get("conditions") or {}
    stages = conditions.get("stages") or ()
    eligible = [stage for stage in stages if str(stage.get("stage_index")) == stage_id]
    if len(eligible) != 1:
        return None
    stage = eligible[0]
    fields = [stage.get("source_text"), stage.get("atmosphere")]
    for field, unit in (("temperature_c", "°C"), ("time_h", "h"),
                        ("pressure_bar", "bar"), ("concentration_m", "M")):
        value = stage.get(field)
        if type(value) in (float, int):
            fields.append(f"{value:g} {unit}")
    for component in conditions.get("components") or ():
        if component.get("component_key") in (stage.get("component_keys") or ()):
            fields.extend(item["value"] for item in component.get("identifiers", ()) if item.get("value"))
    yields = ()
    if len(stages) == 1 and conditions.get("declared_stage_count") in (None, 1):
        outcome = project_target_yield(reaction, raw.get("outcomes") or ())
        if outcome.status == "measured":
            yields = (f"{outcome.value_pct:g}%",)
        elif outcome.status == "trace":
            yields = ("trace",)
    return _FieldEvidence((identity, stage_id), conditions=tuple(x for x in fields if x), yields=yields)


def bind_reported_fields(
    store: InvestigationStore, step: AnswerStep, precursors: str, target: str,
    sources: dict[str, AnswerSource], kinds: dict[str, str], *, select_sources: bool = False,
) -> None:
    """Check field text and full molecular sides against one reported experiment/stage.

    A scoped excerpt records a reader's assignment of a passage to structures.
    A prepared reaction additionally names the field and checks both source sides.
    Neither operation establishes that the published chemistry is independently verified.
    """
    fields = [(claim, "conditions") for claim in [*step.conditions, *step.reagents]]
    if step.yield_info:
        fields.append((step.yield_info, "yield_info"))
    fields = [(claim, name) for claim, name in fields if claim.basis == "reported"]
    if not fields:
        return
    key = _structure_key(precursors, target)
    evidence = {}
    for source_id in {identity for claim, _ in fields for identity in claim.source_ids}:
        source = sources[source_id]
        ref = source.artifact_ref
        payload = store.read_artifact(ref)
        kind = kinds.get(ref)
        if kind == "literature_excerpt" and source.kind == "external_source":
            scope = payload.get("experiment_scope") or {}
            if (key and scope.get("schema_version") == "source_excerpt_scope.v1"
                    and (scope.get("precursors"), scope.get("product")) == key
                    and source.locator == payload.get("reported_locator")):
                passage, root = field_passage(store, ref)
                evidence[source_id] = _FieldEvidence((root, source.locator), passage=passage)
        elif (kind == "call" and source.kind == "local_artifact"
              and payload.get("operation") == "prepare_literature_reaction"
              and payload.get("execution_status") == "completed"):
            block = prepared_literature_reaction(store, ref)
            sides = [join_molecule_components(item["smiles"] for item in block[side])
                     for side in ("reactants", "products")]
            passage_ref = payload["result"]["source_ref"]
            if (key and _structure_key(*sides) == key and kinds.get(passage_ref) == "literature_excerpt"
                    and store.read_artifact(passage_ref).get("reported_locator") == block["locator"]
                    and all(item["graph_status"] == "graph_checked_assignment_unverified"
                            for side in ("reactants", "products") for item in block[side])):
                passage, root = field_passage(store, passage_ref)
                conditions = tuple(claim["text"] for claim in block["conditions"]
                                   if passage.supports("conditions", claim["text"]))
                reported_yield = block.get("yield_info")
                yields = ((reported_yield["text"],) if reported_yield
                          and passage.supports("yield_info", reported_yield["text"]) else ())
                evidence[source_id] = _FieldEvidence((root, block["locator"]), conditions=conditions, yields=yields)
        elif (key and kind == "call" and source.kind == "local_artifact"
              and payload.get("operation") == "get_observations" and payload.get("execution_status") == "completed"):
            indexed = _indexed_evidence(payload["result"].get("records", []), source.locator, key)
            if indexed:
                evidence[source_id] = indexed
    common_scopes = None
    for claim, name in fields:
        matched = [identity for identity in claim.source_ids
                   if identity in evidence and evidence[identity].supports(name, claim.text)]
        if not matched or (not select_sources and set(matched) != set(claim.source_ids)):
            raise ValueError(
                f"Reported {name} on step {step.id} must quote its exact experiment/stage. "
                "Cite record_source_excerpt(..., reaction_smiles=..., locator=...) or a matching "
                "prepare_literature_reaction call made on that experiment's excerpt, or get_observations "
                "with source fields and an observation_id/stage/index locator. "
                "Keep a target adaptation proposed and omit an unreported value."
            )
        scopes = {evidence[source_id].scope for source_id in matched}
        common_scopes = scopes if common_scopes is None else common_scopes & scopes
        if select_sources:
            claim.source_ids = matched
    if not common_scopes:
        raise ValueError(f"Reported conditions and yield on step {step.id} come from different experiments/stages")
