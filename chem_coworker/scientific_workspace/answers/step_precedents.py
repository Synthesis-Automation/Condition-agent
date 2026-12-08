"""Validate exact step attribution and require available supporting evidence."""

from __future__ import annotations

import json
from typing import TYPE_CHECKING, Any

from reactive_taxonomy.chemistry.molecule_components import canonical_material_side, join_molecule_components

if TYPE_CHECKING:
    from ..core.store import InvestigationStore

from ..adapters.step_selection import (
    SCHEMA_VERSION,
    SOURCE_OPERATIONS,
    _assessed_step_ids,
    _call,
    _selection,
)


def load_step_precedent_evidence(
    store: InvestigationStore, reference: str, precursor_smiles: str, target_smiles: str,
) -> dict[str, Any]:
    """Resolve a recorded inspection and reject citations belonging to another step."""
    record = _call(store, reference, {"inspect_step_precedents"})["result"]
    if record.get("schema_version") != SCHEMA_VERSION:
        raise ValueError("Unsupported step precedent evidence schema")
    selection = record["selection"]
    for actual, expected in ((precursor_smiles, selection["precursor_smiles"]),
                             (target_smiles, selection["target_smiles"])):
        canonical = canonical_material_side(actual)
        if not canonical or canonical != canonical_material_side(expected):
            raise ValueError("Precedent inspection does not match this answer step's structures and stereochemistry")
    return record

def _structure_key(precursors: str, target: str) -> tuple[str, str] | None:
    left, right = canonical_material_side(precursors), canonical_material_side(target)
    return (left, right) if left and right else None

def _saved_support(store: InvestigationStore) -> dict[tuple[str, str], list[dict[str, Any]]]:
    """Index verified saved selections by both sides, retaining stereo and provenance.

    This reads call artifacts only. It does not retrieve from a live corpus, rerun
    chemistry, or infer that an agent reviewed a retrieved match.
    """
    support: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for event in reversed(store.events()):
        if event.kind != "call":
            continue
        try:
            payload = store.read_artifact(event.artifact_ref)
            operation = payload.get("operation")
            if payload.get("execution_status") != "completed":
                continue
            result = payload.get("result", {})
            selections = []
            if operation == "inspect_step_precedents" and result.get("schema_version") == SCHEMA_VERSION:
                selections.append((result["selection"], {}, {}, result))
            elif operation == "disconnect_target":
                for strategy in result.get("strategies", []):
                    for selected in [strategy.get("representative"), *strategy.get("alternate_realizations", [])]:
                        if selected:
                            selections.append((selected, {}, {
                                "realization_id": selected["realization_id"],
                                "strategy_id": strategy.get("strategy_id"),
                                "precursor_smiles": selected["precursor_smiles"],
                            }, None))
            elif operation in SOURCE_OPERATIONS:
                for step_id in _assessed_step_ids(payload):
                    selected, assessment = _selection(payload, step_id, None)
                    selector = {} if step_id is None else {"step_id": step_id}
                    selections.append((selected, assessment, selector, None))
            for selected, assessment, selector, inspection in selections:
                key = _structure_key(selected["precursor_smiles"], selected["target_smiles"])
                if key:
                    support.setdefault(key, []).append({
                        "source_ref": event.artifact_ref, "selector": selector,
                        "assessment": assessment, "inspection": inspection,
                        "available": bool((inspection or {}).get("precedents") or assessment.get("precedent_matches")
                                          or selected.get("precedent_reaction_ids")),
                    })
        except (OSError, ValueError, KeyError, TypeError):
            # Unrelated malformed/corrupt calls cannot become inferred support.
            # Explicitly cited artifacts are validated separately and fail closed.
            continue
    return support

class MissingStepPrecedents(ValueError):
    """Keep repair arguments available to preflight and human-readable at publication."""

    def __init__(self, actions: list[dict[str, Any]]) -> None:
        self.actions = actions
        messages = []
        for item in actions:
            if "inspection_ref" in item:
                action = f"attach existing inspection {item['inspection_ref']} in precedent_refs"
            else:
                action = (f"run inspect_step_precedents with {json.dumps(item['arguments'])}, "
                          "review it, and attach its artifact_ref in precedent_refs")
            messages.append(f"{item['step_id']}: {action}")
        super().__init__("Available supporting reactions must accompany the final presented steps. " + "; ".join(messages))


def require_available_step_precedents(store: InvestigationStore, answer: dict[str, Any]) -> None:
    """Reject publication that silently omits available evidence for a final step."""
    if not answer.get("steps"):
        return
    support = _saved_support(store)
    molecules = {item["id"]: item["smiles"] for item in answer["molecules"]}
    missing = []
    for step in answer["steps"]:
        precursors = join_molecule_components(molecules[key] for key in step["reactant_ids"])
        target = join_molecule_components(molecules[key] for key in step["product_ids"])
        candidates = [item for item in support.get(_structure_key(precursors, target), []) if item["available"]]
        if not candidates:
            continue
        if any(load_step_precedent_evidence(store, reference, precursors, target).get("precedents")
               for reference in step.get("precedent_refs", [])):
            continue
        existing = next((item for item in candidates if item["inspection"]), None)
        if existing:
            missing.append({"step_id": step["id"], "inspection_ref": existing["source_ref"]})
        else:
            candidate = candidates[0]
            arguments = {"source_ref": candidate["source_ref"], **candidate["selector"], "limit": 3}
            missing.append({"step_id": step["id"], "operation": "inspect_step_precedents", "arguments": arguments})
    if missing:
        raise MissingStepPrecedents(missing)
