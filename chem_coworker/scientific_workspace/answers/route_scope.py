"""Associate saved route evidence with the reactions and starting materials actually shown."""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

from reactive_taxonomy.chemistry.molecule_components import canonical_molecule_components

if TYPE_CHECKING:
    from ..core.store import InvestigationStore
    from .answer_contracts import ScientificAnswer


Side = tuple[str, ...]


@dataclass(frozen=True)
class RouteScope:
    """Directed reaction graphs and the distinct materials taken as route inputs."""

    reactions: tuple[tuple[Side, Side], ...]
    starting_materials: Side


def _side(structures: Iterable[str]) -> Side:
    components = []
    for smiles in structures:
        parsed = canonical_molecule_components(smiles) if smiles else None
        if not parsed:
            raise ValueError("Route scope requires valid structures on both sides of every step")
        components.extend(parsed)
    return tuple(sorted(components))


def _published_sides(answer: ScientificAnswer) -> dict[str, tuple[Side, Side]]:
    molecules = {item.id: item.smiles for item in answer.molecules}
    return {step.id: (_side(molecules[i] for i in step.reactant_ids),
                      _side(molecules[i] for i in step.product_ids)) for step in answer.steps}


def published_scopes(answer: ScientificAnswer) -> dict[str, RouteScope]:
    """Preserve repeated steps, chemical form, stereo and the declared dependencies."""
    stages = {step.id: step for step in answer.steps}
    sides = _published_sides(answer)
    scopes = {}
    for route in answer.routes:
        leaves: set[str] = set()
        for identity in route.step_ids:
            supplied = {s for parent in stages[identity].after_step_ids for s in sides[parent][1]}
            leaves.update(set(sides[identity][0]) - supplied)
        scopes[route.id] = RouteScope(tuple(sorted(sides[i] for i in route.step_ids)), tuple(sorted(leaves)))
    return scopes


def published_targets(answer: ScientificAnswer) -> Side:
    """Canonical targets declared in the handoff, independent of SMILES spelling."""
    return _side(item.smiles for item in answer.molecules if item.id in answer.target_molecule_ids)


def assessed_scope(result: Mapping[str, Any]) -> RouteScope | None:
    """A route with missing graph identities cannot supply exact scope evidence."""
    assessment = result.get("assessment") or {}
    rows = assessment.get("step_assessments", ())
    if not rows or "leaf_smiles" not in assessment:
        return None
    pairs = []
    for row in rows:
        step = row["assessment"]
        left, right = step.get("canonical_precursor_smiles"), step.get("canonical_target_smiles")
        if not left or not right:
            return None
        pairs.append((_side([left]), _side([right])))
    return RouteScope(tuple(sorted(pairs)), tuple(sorted(set(_side(assessment["leaf_smiles"])))))


def _published_alternatives(
    store: InvestigationStore, answer: ScientificAnswer, result: dict[str, Any],
) -> list[dict[str, Any]]:
    """Bind the saved evidence to the published order by complete directed graphs.

    Two assessments with identical route scopes or repeated identical steps
    cannot be assigned uniquely. Never break such ties by their display order.
    """
    from ..adapters.route_comparison import comparison_evidence

    scopes = published_scopes(answer)
    if len(set(scopes.values())) != len(scopes):
        return []
    records = {ref: store.read_artifact(ref)["result"] for ref in result["source_refs"]}
    by_scope = {assessed_scope(record): ref for ref, record in records.items()}
    alternatives = {row["source_ref"]: row for row in result["alternatives"]}
    shared = {bond["bond_id"] for bond in result["shared_constructions"]}
    sides = _published_sides(answer)
    displayed = []
    for route in answer.routes:
        ref = by_scope[scopes[route.id]]
        record, alt = records[ref], alternatives[ref]
        numbers = {sides[key]: i for i, key in enumerate(route.step_ids, 1)}
        if len(numbers) != len(route.step_ids):
            return []
        positions = {}
        for item in record["assessment"]["step_assessments"]:
            step = item["assessment"]
            pair = _side([step["canonical_precursor_smiles"]]), _side([step["canonical_target_smiles"]])
            positions[item["external_step_id"]] = numbers[pair]
        if len(positions) != len(numbers):
            return []
        # Older comparisons already point to the exact saved step audits.
        evidence = alt.get("step_evidence") or comparison_evidence(record, alt)
        bonds = [{"step": positions[b["step_id"]], "shared": b["bond_id"] in shared,
                  "pairs": b["equivalent_target_atom_pairs"], "basis": b["projection_basis"]}
                 for b in alt.get("key_constructions", [])]
        displayed.append({
            "id": route.id, "source_ref": ref, "status": alt["status"], "bonds": bonds,
            "coverage": alt.get("construction_coverage", "indeterminate"),
            "input_review": alt.get("input_review"), "materials": alt.get("material_constraints", {}),
            "evidence_status": evidence["status"],
            "summary": {k: sorted(positions[key] for key in v) if k.endswith("_step_ids") else v
                        for k, v in evidence["summary"].items()},
            "steps": {positions[row["step_id"]]: row for row in evidence["steps"]},
        })
    return displayed


def cited_comparison_summary(store: InvestigationStore, saved: dict[str, Any]) -> dict[str, Any] | None:
    """Project the cited comparison for the exact published routes, including historical turns."""
    from .answer_contracts import ScientificAnswer
    from core_retrosynthesis.route_constructions import shared_construction_coverage

    if len(saved.get("routes", [])) < 2:
        return None
    refs = set(saved.get("evidence_refs", []))
    for event in reversed(store.events(verify_artifacts=False)):
        if event.kind != "call" or event.artifact_ref not in refs:
            continue
        try:
            call = store.read_artifact(event.artifact_ref)
            if call.get("operation") != "compare_route_proposals":
                continue
            answer = ScientificAnswer.model_validate({k: saved[k] for k in ScientificAnswer.model_fields if k in saved})
            check_route_evidence(store, answer, call, event.artifact_ref)
            result = call["result"]
            if "shared_constructions" not in result:
                continue
            bonds = result["shared_constructions"]
            coverage = result.get("shared_construction_coverage") or shared_construction_coverage(result["alternatives"], bonds)
            return {"coverage": coverage, "shared_bond_count": len(bonds) if coverage != "indeterminate" else None,
                    "artifact_ref": event.artifact_ref, "target_smiles": result["target_smiles"],
                    "shared_exact_count": len(result.get("shared_exact_steps", [])),
                    "alternatives": _published_alternatives(store, answer, result)}
        except (ValueError, KeyError, TypeError, OSError):
            continue
    return None


def check_route_evidence(
    store: InvestigationStore, answer: ScientificAnswer, record: Mapping[str, Any], reference: str,
) -> None:
    """Require the exact published scope when citing a comparison or starting-material review."""
    operation = record.get("operation")
    if record.get("execution_status") != "completed":
        raise ValueError("Route evidence requires a completed call")
    wanted = published_scopes(answer)
    result = record["result"]
    if operation == "inspect_route_inputs":
        checked = assessed_scope(store.read_artifact(result["source_ref"])["result"])
        citations = {source.id for source in answer.sources if source.artifact_ref == reference}
        attached = set()
        for step in answer.steps:
            claims = [step, *step.conditions, *step.reagents, step.rationale, step.yield_info]
            if any(claim and citations.intersection(claim.source_ids) for claim in claims):
                attached.add(step.id)
        if (checked not in wanted.values() or any(
            attached.intersection(route.step_ids) and wanted[route.id] != checked for route in answer.routes
        )):
            raise ValueError("Starting-material review must cover a published route's exact steps and starting materials")
        return
    if operation != "compare_route_proposals":
        raise ValueError("comparison_ref must identify a completed compare_route_proposals call")
    compared = [assessed_scope(store.read_artifact(ref)["result"]) for ref in result["source_refs"]]
    targets = published_targets(answer)
    if (targets and _side([result["target_smiles"]]) != targets) or Counter(compared) != Counter(wanted.values()):
        raise ValueError("Route comparison must cover the published steps and starting materials. "
                         "Revise the changed route and compare the final alternatives.")
