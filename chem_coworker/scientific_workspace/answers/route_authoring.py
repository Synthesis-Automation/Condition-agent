"""Compile compact route input into the canonical answer view without running science."""

from __future__ import annotations

from typing import Any, Literal, Mapping

from pydantic import Field

from reactive_taxonomy.chemistry.reaction_smiles import split_reaction_fields
from reactive_taxonomy.chemistry.molecule_components import canonical_molecule_components, join_molecule_components

from ..adapters.literature import load_source_passage
from ..core.store import InvestigationStore
from .answer_contracts import AnalogueObservation, AnswerObject, ScientificAnswer
from .answer_finalization import _complete_empty_fields
from .reported_fields import bind_reported_fields
from .step_precedents import _saved_support, _structure_key


class RouteSupport(AnswerObject):
    """An inspected saved source; URLs and titles come from the evidence store."""

    ref: str = Field(pattern=r"^sha256:[0-9a-f]{64}$")
    locator: str = Field(min_length=1, max_length=1000)
    note: str = Field(default="", max_length=2000)
    analogue: AnalogueObservation | None = None

    def step_note(self, source_title: str) -> str:
        """Keep the substrate, conditions and outcome together in the published step."""
        if self.analogue is None:
            return f"{self.locator}: {self.note}" if self.note else ""
        experiment = self.analogue.substrate
        if self.analogue.conditions:
            experiment += f" ({self.analogue.conditions})"
        location = self.locator if source_title == self.locator else f"{source_title}, {self.locator}"
        notes = " ".join(dict.fromkeys(text for text in (self.analogue.transfer_gap, self.note) if text))
        return f"Source analogue · {experiment} — {self.analogue.outcome} [{location}] {notes}".rstrip()


class RouteStepInput(AnswerObject):
    """One proposed or reported reaction, with optional conditions and support."""

    reaction_smiles: str = Field(min_length=1, max_length=12000)
    title: str = Field(default="", max_length=300)
    basis: Literal["proposed", "reported"] = "proposed"
    conditions: str = Field(default="", max_length=4000)
    conditions_basis: Literal["proposed", "reported", "unknown"] = "proposed"
    yield_info: str | None = Field(default=None, min_length=1, max_length=4000)
    yield_basis: Literal["proposed", "reported", "unknown"] = "proposed"
    reagents: list[str] = Field(default_factory=list, max_length=30)
    support: list[RouteSupport] = Field(default_factory=list, max_length=30)
    limitations: list[str] = Field(default_factory=list, max_length=30)
    after_steps: list[int] | None = Field(default=None, max_length=20)
    operation_count: int = Field(default=1, ge=1)


class RouteInput(AnswerObject):
    """Steps in synthetic order; one-based dependency overrides stay route-local."""

    title: str = Field(default="", max_length=300)
    steps: list[RouteStepInput] = Field(min_length=1, max_length=30)
    limitations: list[str] = Field(default_factory=list, max_length=30)
    final_isolation_operations: int | None = Field(default=None, ge=0)


class RouteAnswerInput(AnswerObject):
    """Versioned authoring input; stored answers still use scientific_answer.v2."""

    schema_version: Literal["route_answer_input.v1"] = "route_answer_input.v1"
    target_smiles: str = Field(min_length=1, max_length=4000)
    routes: list[RouteInput] = Field(min_length=1, max_length=10)
    comparison_ref: str | None = Field(default=None, pattern=r"^sha256:[0-9a-f]{64}$")
    operation_limit: int | None = Field(default=None, ge=1)
    summary: str = Field(default="Proposed routes and precedent support.", min_length=1)
    limitations: list[str] = Field(default_factory=list, max_length=30)


def _components(smiles: str) -> list[str]:
    """Delegate graph identity, stereo and map normalization to the taxonomy."""
    if not smiles.strip() or any(not part.strip() for part in smiles.split(".")):
        raise ValueError("Supply nonempty molecular components on both reaction sides")
    canonical = canonical_molecule_components(smiles)
    if not canonical:
        raise ValueError(f"Invalid route SMILES: {smiles[:120]}")
    return list(canonical)


def route_answer(store: InvestigationStore, proposal: Mapping[str, Any]) -> dict[str, Any]:
    """Assemble IDs, dependencies and citations; never infer conditions or feasibility.

    Supplied sources and existing exact-step inspections for all steps are
    attached. Inspection references retain the canonical finalizer's checks.
    Missing required inspections still fail publication. No retrieval, assessment, source reconstruction or
    self-review is performed. Canonicalization identifies display molecules only.
    """
    request = RouteAnswerInput.model_validate(dict(proposal))
    draft = _complete_empty_fields({"answer_markdown": request.summary,
                                    "uncertainties": request.limitations})
    molecule_ids: dict[str, str] = {}
    source_ids: dict[tuple[str, str], str] = {}
    kinds = {event.artifact_ref: event.kind for event in store.events()}
    saved_support = _saved_support(store)

    def molecule(smiles: str, *, target: bool = False) -> str:
        if smiles not in molecule_ids:
            identity = f"m{len(molecule_ids) + 1}"
            molecule_ids[smiles] = identity
            draft["molecules"].append({"id": identity, "name": "Target" if target else identity,
                                       "smiles": smiles, "basis": "input" if target else "proposed"})
        return molecule_ids[smiles]

    def source(support: RouteSupport) -> tuple[str, str | None, str]:
        key = (support.ref, support.locator)
        operation = None
        kind = kinds.get(support.ref)
        if kind in {"literature_source", "literature_excerpt"}:
            saved, _, _ = load_source_passage(store, support.ref)
            citation = {"kind": "external_source", "url": saved.get("final_url") or saved["source_url"],
                        "title": saved.get("title") or support.locator}
        elif kind == "call":
            saved = store.read_artifact(support.ref)
            if saved.get("execution_status") != "completed":
                raise ValueError("Route support requires a completed recorded call")
            operation = saved["operation"]
            citation = {"kind": "local_artifact", "url": None, "title": operation.replace("_", " ")}
        else:
            raise ValueError("Route support requires captured literature or a recorded scientific call")
        if key not in source_ids:
            identity = f"source{len(source_ids) + 1}"
            source_ids[key] = identity
            draft["sources"].append({"id": identity, **citation, "artifact_ref": support.ref,
                                     "locator": support.locator})
        return source_ids[key], operation, citation["title"]

    draft["target_molecule_ids"] = [molecule(part, target=True) for part in _components(request.target_smiles)]
    for route_number, route in enumerate(request.routes, 1):
        route_id = f"r{route_number}"
        step_ids = []
        producers: dict[str, list[int]] = {}
        for step_number, step in enumerate(route.steps, 1):
            parts = split_reaction_fields(step.reaction_smiles)
            if len(parts) != 3 or parts[1]:
                raise ValueError("Use reactants>>products; put reagents and conditions in their separate fields")
            left, right = _components(parts[0]), _components(parts[2])
            reactants = [molecule(part) for part in left]
            products = [molecule(part) for part in right]
            if step.after_steps is None:
                if any(len(producers.get(part, [])) > 1 for part in left):
                    raise ValueError("Ambiguous intermediate producer; specify one-based after_steps for this route")
                parents = sorted({number for part in left for number in producers.get(part, [])})
            else:
                parents = step.after_steps
                if len(set(parents)) != len(parents) or any(number < 1 or number >= step_number for number in parents):
                    raise ValueError("after_steps must name distinct earlier one-based steps in this route")
            identity = f"{route_id}_s{step_number}"
            citations, notes = [], list(step.limitations)
            direct_sources = []
            analogue_experiments = []
            links: dict[str, list[str]] = {key: [] for key in (
                "precedent_refs", "condition_precedent_refs", "recipe_assessment_refs",
            )}
            link_fields = {"inspect_step_precedents": "precedent_refs",
                           "inspect_condition_precedents": "condition_precedent_refs",
                           "assess_proposed_recipe": "recipe_assessment_refs"}
            for support in step.support:
                citation_id, operation, source_title = source(support)
                if citation_id not in citations:
                    citations.append(citation_id)
                if support.analogue is None and citation_id not in direct_sources:
                    direct_sources.append(citation_id)
                if support.analogue is not None and operation is None:
                    # Preserve each condition-specific outcome even when several
                    # experiments on one page share the same source ID.
                    analogue_experiments.append({
                        **support.analogue.model_dump(), "source_id": citation_id, "locator": support.locator,
                        "transfer_gap": support.analogue.transfer_gap or support.note,
                    })
                if note := support.step_note(source_title):
                    notes.append(note)
                field = link_fields.get(operation)
                if field and support.ref not in links[field]:
                    links[field].append(support.ref)
            condition_sources = direct_sources if step.conditions_basis == "reported" else list(citations)
            if step.basis == "reported" and not direct_sources:
                raise ValueError("Reported steps require explicitly supplied source evidence")
            if not links["precedent_refs"]:
                # Reuse an already recorded inspection, never an uninspected match
                # or a source for different stereochemistry or chemical form.
                existing = next((item for item in saved_support.get(
                    _structure_key(join_molecule_components(left), join_molecule_components(right)), [],
                ) if item["inspection"] and item["inspection"].get("precedents")), None)
                if existing is not None:
                    reference = existing["source_ref"]
                    citation_id, _, _ = source(RouteSupport(ref=reference, locator="Saved step precedent inspection"))
                    if citation_id not in citations:
                        citations.append(citation_id)
                    links["precedent_refs"].append(reference)
            condition_fields = {"basis": step.conditions_basis, "source_ids": condition_sources}
            draft["steps"].append({
                "id": identity, "title": step.title or f"Step {step_number}",
                "basis": step.basis, "source_ids": citations, "limitations": notes,
                "analogue_experiments": analogue_experiments,
                "reactant_ids": reactants, "product_ids": products,
                "operation_count": step.operation_count,
                "after_step_ids": [f"{route_id}_s{number}" for number in parents],
                "conditions": [{"text": step.conditions, **condition_fields}] if step.conditions else [],
                "yield_info": {"text": step.yield_info, "basis": step.yield_basis,
                               "source_ids": direct_sources if step.yield_basis == "reported" else citations}
                              if step.yield_info is not None else None,
                "reagents": [{"text": text, **condition_fields} for text in step.reagents],
                **links,
            })
            step_ids.append(identity)
            for part in set(right):
                producers.setdefault(part, []).append(step_number)
        draft["routes"].append({"id": route_id, "title": route.title or f"Route {route_number}",
                                 "step_ids": step_ids, "limitations": route.limitations,
                                 "operation_limit": request.operation_limit,
                                 "final_isolation_operations": route.final_isolation_operations})
    answer = ScientificAnswer.model_validate(_complete_empty_fields(draft))
    molecules = {item.id: item.smiles for item in answer.molecules}
    sources = {item.id: item for item in answer.sources}
    for step in answer.steps:
        bind_reported_fields(
            store, step, join_molecule_components(molecules[key] for key in step.reactant_ids),
            join_molecule_components(molecules[key] for key in step.product_ids), sources, kinds,
            select_sources=True,
        )
    if request.comparison_ref:
        from .route_scope import check_route_evidence

        record = store.read_artifact(request.comparison_ref)
        if kinds.get(request.comparison_ref) != "call" or record.get("operation") != "compare_route_proposals":
            raise ValueError("comparison_ref must identify a completed compare_route_proposals call")
        check_route_evidence(store, answer, record, request.comparison_ref)
        answer.evidence_refs.append(request.comparison_ref)
    return answer.model_dump()
