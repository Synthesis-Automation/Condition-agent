"""Recorded application composition for external route investigation and revision."""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Callable
from dataclasses import fields, replace
from sqlite3 import DatabaseError
from typing import TYPE_CHECKING, Any

from pydantic import TypeAdapter
from reactive_taxonomy.chemistry.molecule_components import canonical_material_side, canonical_molecule_components

from core_retrosynthesis.external_proposal_assessment import (
    ExternalRetrosynthesisAssessment,
    ExternalRetrosynthesisProposal,
    assess_external_retrosynthesis_proposal,
    load_external_proposal_admission_policy,
)
from core_retrosynthesis.external_route_admission import (
    ExternalRouteProposal,
    ExternalRouteStepProposal,
    assess_external_route_proposal,
)
from core_retrosynthesis.route_constructions import (
    CONSTRUCTION_REVIEW_VERSION, construction_inventory, shared_construction_coverage,
)
from core_retrosynthesis.route_proposal_revision import (
    assess_declared_route_materials,
    external_route_step_neighbors,
    revise_external_route_proposal,
)

from .step_selection import _call, cited_reconstructions, resolve_saved_candidate
from .route_checkpoints import RouteCheckpoints
from .route_comparison import comparison_evidence, input_summary
from .route_step_review import _corpus, review_steps, weakest_steps
from ..core.store import canonical_bytes

if TYPE_CHECKING:
    from .operations import ScientificOperations


ROUTE_RECORD_OPERATIONS = frozenset({"assess_route_proposal", "revise_route_branch"})


def _strings(values: list[str] | None, name: str) -> list[str]:
    if values is None:
        return []
    if not isinstance(values, list) or not all(isinstance(item, str) and item.strip() for item in values):
        raise ValueError(f"{name} must be a list of nonempty strings")
    return list(values)


def _literature_context(
    operations: ScientificOperations, ref: str, kind: str, value: dict[str, Any], kinds: dict[str, str],
) -> dict[str, Any]:
    """Describe captured provenance without admitting any of its chemical claims."""
    from .literature import EXCERPT_SCHEMA, SOURCE_SCHEMA

    source_ref = ref
    source = value
    if kind == "literature_excerpt":
        if value.get("schema_version") != EXCERPT_SCHEMA:
            raise ValueError("Unsupported literature excerpt schema")
        source_ref = value.get("source_ref")
        if kinds.get(source_ref) != "literature_source":
            raise ValueError("Literature excerpt must link a recorded literature source")
        source = operations.store.read_artifact(source_ref)
    if not isinstance(source, dict) or source.get("schema_version") != SOURCE_SCHEMA:
        raise ValueError("Unsupported literature source schema")
    extraction = source.get("extraction", {})
    text = extraction.get("text", "")
    acquisition = source.get("acquisition")
    retrieved = acquisition == "http_fetch" and source.get("retrieval_status") == "completed"
    supplied = acquisition == "agent_supplied_excerpt" and source.get("retrieval_status") == "not_performed"
    if not (retrieved or supplied) or not isinstance(text, str) or not text.strip():
        raise ValueError(
            "Route literature provenance requires captured source text; failed retrievals or empty "
            "extractions are debugging records. Capture available browser text with capture_source."
        )
    if kind == "literature_excerpt":
        location = value.get("location", {})
        start, end = location.get("start"), location.get("end")
        if (type(start) is not int or type(end) is not int or not 0 <= start < end <= len(text)
                or value.get("text") != text[start:end]
                or value.get("verification") != "exact_match_to_captured_text"):
            raise ValueError("Literature excerpt must match its captured source exactly")
    warnings = [
        "Literature provenance does not verify chemical claims or override structural and route gates.",
        *extraction.get("limitations", []),
    ]
    if supplied:
        warnings.append("Agent-supplied source text has not been independently retrieved or verified.")
    if extraction.get("status") != "completed":
        warnings.append(f"Source text extraction status: {extraction.get('status', 'unknown')}.")
    return {
        "artifact_ref": ref, "kind": kind, "role": "literature_provenance",
        "source_ref": source_ref, "source_url": source.get("source_url"),
        "acquisition": acquisition, "retrieval_status": source.get("retrieval_status"),
        "extraction_status": extraction.get("status"), "claim_support": "not_assessed",
        "warnings": warnings,
    }


def _evidence(operations: ScientificOperations, references: list[str] | None) -> dict[str, Any]:
    refs = list(dict.fromkeys(_strings(references, "evidence_refs")))
    kinds = {event.artifact_ref: event.kind for event in operations.store.events()}
    provenance = []
    for ref in refs:
        value = operations.store.read_artifact(ref)
        kind = kinds.get(ref)
        if kind in {"literature_source", "literature_excerpt"}:
            if not isinstance(value, dict):
                raise ValueError("Literature provenance must be a recorded source object")
            provenance.append(_literature_context(operations, ref, kind, value, kinds))
        elif kind in {"call", "derived_file", "replay", "custom_execution"}:
            provenance.append({"artifact_ref": ref, "kind": kind, "role": "scientific_context"})
        else:
            raise ValueError("Route evidence must reference recorded scientific evidence or captured literature")
    return {
        "evidence_refs": refs, "evidence_provenance": provenance,
        "evidence_warnings": list(dict.fromkeys(
            warning for item in provenance for warning in item.get("warnings", [])
        )),
    }


def _known_fields(value: dict[str, Any], contract: type, extra: tuple[str, ...] = ()) -> None:
    if not isinstance(value, dict) or set(value) - {field.name for field in fields(contract)} - set(extra):
        raise ValueError(f"Unknown fields or invalid object for {contract.__name__}")


def _step(value: dict[str, Any], *, named: bool = False) -> Any:
    _known_fields(value, ExternalRetrosynthesisProposal, ("external_step_id",) if named else ())
    for key in ("target_smiles", "precursor_smiles", *(("external_step_id",) if named else ())):
        if not isinstance(value.get(key), str) or not value[key].strip():
            raise ValueError(f"{key} must be a nonempty string")
    return ExternalRouteStepProposal.from_dict(value) if named else ExternalRetrosynthesisProposal.from_dict(value)


def _proposal(value: dict[str, Any]) -> ExternalRouteProposal:
    _known_fields(value, ExternalRouteProposal)
    if not isinstance(value.get("target_smiles"), str) or not value["target_smiles"].strip():
        raise ValueError("target_smiles must be a nonempty string")
    maximum = load_external_proposal_admission_policy().limits.maximum_route_steps
    if not isinstance(value.get("steps"), list) or len(value["steps"]) > maximum:
        raise ValueError(f"steps must be a list of at most {maximum} physical steps")
    for step in value["steps"]:
        _step(step, named=True)
    return ExternalRouteProposal.from_dict(value)


def _assessment_arguments(operations: ScientificOperations, include_conditions: bool, include_forward: bool) -> dict[str, Any]:
    if type(include_conditions) is not bool or type(include_forward) is not bool:
        raise ValueError("Assessment options must be booleans")
    if include_forward:
        raise ValueError(
            "Assess the route without include_forward first, then use "
            "assess_route_step_forward for one eligible saved step and an explicit question."
        )
    library = operations._external_route_library()
    arguments: dict[str, Any] = {"operator_library": library}
    if include_conditions:
        from core_retrosynthesis import recommend_retrosynthesis_conditions

        recommender = operations._conditions()
        arguments["condition_evaluator"] = lambda reaction: recommend_retrosynthesis_conditions(
            reaction, recommender, condition_top_k=3,
        )
    return arguments


def _recipe(operations: ScientificOperations, proposal: ExternalRetrosynthesisProposal) -> Any:
    # Assess a supplied recipe separately from retrieved analogue conditions.
    if proposal.proposed_conditions is None:
        return None
    return operations.assess_recipe(
        f"{proposal.precursor_smiles}>>{proposal.target_smiles}", dict(proposal.proposed_conditions),
    )


def _review_step(
    operations: ScientificOperations, step_id: str | None, step: ExternalRetrosynthesisProposal,
    evaluate: Callable[[ExternalRetrosynthesisProposal], ExternalRetrosynthesisAssessment],
    mapping_evidence: dict[str, Any] | None,
    reconstructions: dict[tuple[str, str], list[dict[str, str]]],
) -> tuple[ExternalRetrosynthesisAssessment, dict[str, Any]]:
    """Use a source mapping only after the original, unsupplied correspondence is unresolved."""
    assessment = evaluate(step)
    gate = next(gate for gate in assessment.gates if gate.gate_id == "atom_correspondence")
    recovery = None
    candidate_review = None
    if not step.mapped_reaction_smiles and gate.status == "unresolved":
        engine, corpus_status = _corpus(operations)
        if corpus_status.get("status") == "unavailable":
            recovery = corpus_status
        if engine is not None:
            from condition_recommender.exact_reaction_mapping import recover_exact_reaction_mapping

            reaction = f"{step.precursor_smiles}>>{step.target_smiles}"
            try:
                candidate = recover_exact_reaction_mapping(reaction, engine.index, engine.shared_core_index)
            except (ValueError, OSError, DatabaseError) as exc:
                recovery = {"status": "unavailable", "reason": str(exc)}
            else:
                recovery = candidate.to_dict()
                if candidate.status == "recovered":
                    mapped = replace(step, mapped_reaction_smiles=candidate.mapped_reaction_smiles)
                    checked = evaluate(mapped)
                    if checked.normalized_mapped_reaction_smiles:
                        mapping_evidence = {"basis": "exact_source_mapping", **recovery,
                                            "original_assessment_id": assessment.assessment_id,
                                            "original_status": assessment.status, "original_gate": gate.to_dict()}
                        step, assessment = mapped, checked
                    else:
                        recovery = {**recovery, "status": "rejected_by_structural_validation",
                                    "validation_warnings": list(checked.warnings)}
        # A proposed reconstruction can fill a missing correspondence only.
        # Never settle a conflict or a truncated exact-source lookup this way.
        if not mapping_evidence and (recovery is None or recovery["status"] == "not_found"):
            key = canonical_material_side(step.precursor_smiles), canonical_material_side(step.target_smiles)
            candidates = reconstructions.get(key, [])
            if candidates:
                selectors = [{k: v for k, v in item.items() if k != "mapping"} for item in candidates]
                candidate_review = {"status": "ambiguous", "candidates": selectors}
                if len({item["mapping"] for item in candidates}) == 1:
                    mapped = replace(step, mapped_reaction_smiles=candidates[0]["mapping"])
                    checked = evaluate(mapped)
                    passed = {g.gate_id for g in checked.gates if g.status == "pass"}
                    required = {"reaction_side_consistency", "atom_correspondence", "reaction_completeness",
                                "reaction_signature", "stereochemistry"}
                    if checked.normalized_mapped_reaction_smiles and required <= passed:
                        mapping_evidence = {
                            **selectors[0], "basis": "cited_disconnection", "origin": "saved_operator_reconstruction",
                            "observed_reaction": False, "validation": "revalidated_by_proposal_assessor",
                            "original_assessment_id": assessment.assessment_id, "original_gate": gate.to_dict(),
                        }
                        candidate_review["status"] = "recovered"
                        step, assessment = mapped, checked
                    else:
                        candidate_review.update(status="rejected_by_structural_validation",
                                                validation_warnings=list(checked.warnings))
    recipe = _recipe(operations, step)
    review, = review_steps(operations, [(step_id, step, assessment, recipe)])
    compatibility = assessment.compatibility_evidence
    if compatibility and (workup := compatibility.vinyl_ether_workup):
        # Keep both graph checks on the original preparative step. Its recipe and
        # reported yield cannot be assigned to either hypothetical stage.
        stages = []
        for label, mapped in (("Coupling", workup.coupling_reaction_smiles),
                              ("Aqueous hydrolysis", workup.hydrolysis_reaction_smiles)):
            left, right = mapped.split(">>")
            proposed = ExternalRetrosynthesisProposal(target_smiles=right, precursor_smiles=left,
                                                    mapped_reaction_smiles=mapped)
            stages.append((label, proposed, evaluate(proposed), None))
        stage_reviews = review_steps(operations, stages)
        review["stages"] = [
            {**item, "reaction_smiles": proposed.mapped_reaction_smiles, "basis": "proposed",
             "operator_support": next(g.status for g in checked.gates if g.gate_id == "operator_support")}
            for item, (_, proposed, checked, _) in zip(stage_reviews, stages, strict=True)
        ]
    if candidate_review:
        review["cited_reconstruction"] = candidate_review
    if recovery and (not mapping_evidence or candidate_review):
        review["exact_source_mapping"] = recovery
    if mapping_evidence and mapping_evidence.get("basis") == "exact_source_mapping":
        if review["precedent"].get("status") == "assessed":
            review["precedent"]["query_basis"] = "validated_exact_source_mapping"
    elif mapping_evidence and review["precedent"].get("status") == "assessed":
        review["precedent"]["query_basis"] = "validated_operator_reconstruction"
    return assessment, {
        "schema_version": "route_step_investigation.v1", "origin": "agent_proposal",
        "review_status": "unreviewed", "proposal": step.to_dict(),
        "assessment": assessment.to_dict(), "proposed_recipe_assessment": recipe, "step_review": review,
        "mapping_evidence": mapping_evidence, "experimental_feasibility": "not_established",
    }


def assess_step(
    operations: ScientificOperations, proposal: dict[str, Any], include_conditions: bool,
    include_forward: bool, evidence_refs: list[str] | None,
) -> dict[str, Any]:
    """Compose canonical single-step assessment and supplied-recipe checks."""
    proposal, mapping_evidence = resolve_saved_candidate(operations.store, proposal)
    refs = _strings(evidence_refs, "evidence_refs")
    if mapping_evidence:
        refs.append(mapping_evidence["source_ref"])
    evidence = _evidence(operations, refs)
    step = _step(proposal)
    arguments = _assessment_arguments(operations, include_conditions, include_forward)
    _, result = _review_step(
        operations, None, step, lambda value: assess_external_retrosynthesis_proposal(value, **arguments),
        mapping_evidence, {} if step.mapped_reaction_smiles else cited_reconstructions(operations.store, evidence["evidence_refs"]),
    )
    return {**result, **evidence}


def assess_route(
    operations: ScientificOperations, proposal: dict[str, Any], unavailable_starting_materials: list[str] | None,
    include_conditions: bool, include_forward: bool, evidence_refs: list[str] | None,
) -> dict[str, Any]:
    """Retain the submitted hypothesis and full authoritative assessment side by side."""
    submitted_mappings = []
    refs = _strings(evidence_refs, "evidence_refs")
    if isinstance(proposal, dict) and isinstance(proposal.get("steps"), list):
        steps = []
        for value in proposal["steps"]:
            step, mapping = resolve_saved_candidate(operations.store, value)
            steps.append(step)
            submitted_mappings.append(mapping)
            if mapping:
                refs.append(mapping["source_ref"])
        proposal = {**proposal, "steps": steps}
    evidence = _evidence(operations, refs)
    route = _proposal(proposal)
    reconstructions = cited_reconstructions(operations.store, evidence["evidence_refs"])
    unavailable = _strings(unavailable_starting_materials, "unavailable_starting_materials")
    if len(unavailable) > 100:
        raise ValueError("At most 100 unavailable starting materials may be declared")
    arguments = _assessment_arguments(operations, include_conditions, include_forward)
    checkpoints = RouteCheckpoints(operations.store, {
        "step_review_contract": operations.definition("assess_route_step").contract_version,
        "route": route.to_dict(), "submitted_mappings": submitted_mappings,
        "evidence_refs": refs, "unavailable_starting_materials": unavailable,
        "include_conditions": include_conditions, "include_forward": include_forward,
        "baseline": operations.store.manifest["baseline"],
    })
    step_records = []

    def reviewed(
        step: ExternalRouteStepProposal,
        evaluate: Callable[[ExternalRetrosynthesisProposal], ExternalRetrosynthesisAssessment],
    ) -> ExternalRetrosynthesisAssessment:
        ordinal = len(step_records)
        if ordinal in checkpoints.saved:
            reference, result = checkpoints.saved[ordinal]
            checked = TypeAdapter(ExternalRetrosynthesisAssessment).validate_json(
                canonical_bytes(result["assessment"]), strict=True,
            )
            checkpoints.references.append(reference)
        else:
            checked, result = _review_step(operations, step.external_step_id, step.proposal, evaluate,
                                           submitted_mappings[ordinal], reconstructions)
            checkpoints.record(ordinal, result)
        step_records.append(result)
        return checked

    assessment = assess_external_route_proposal(
        route, **arguments, step_reviewer=reviewed,
    )
    recipes = [row["proposed_recipe_assessment"] for row in step_records]
    reviews = [row["step_review"] for row in step_records]
    effective_steps = [{"external_step_id": step.external_step_id, **row["proposal"]}
                       for step, row in zip(route.steps, step_records, strict=True)]
    id_counts = Counter(step.external_step_id for step in route.steps)
    mapping_evidence = {step.external_step_id: row["mapping_evidence"]
                        for step, row in zip(route.steps, step_records, strict=True)
                        if id_counts[step.external_step_id] == 1 and row["mapping_evidence"]}
    route_assessment = assessment.to_dict()
    return {
        "schema_version": "route_investigation.v1", "origin": "agent_proposal",
        "review_status": "unreviewed", "proposal": {**route.to_dict(), "steps": effective_steps},
        "assessment": route_assessment, "route_check_key": checkpoints.key,
        "step_checkpoint_refs": checkpoints.references,
        "construction_review": construction_inventory(route_assessment),
        "mapping_evidence": mapping_evidence,
        "assessment_options": {"include_conditions": include_conditions, "include_forward": include_forward},
        "material_constraints": assess_declared_route_materials(assessment, tuple(unavailable)).to_dict(),
        "proposed_recipe_assessments": dict(zip((s.external_step_id for s in route.steps), recipes, strict=True)),
        "step_reviews": reviews, "weakest_steps": weakest_steps(reviews),
        **evidence, "experimental_feasibility": "not_established",
        "limitations": [
            "An assessed proposal remains a hypothesis, not an observed or experimentally validated route.",
            "Unknown, not_run and out_of_scope checks are not evidence of impossibility or success.",
            "Supplied citations are provenance; their scientific support requires source inspection.",
            "Declared unavailable materials are constraints; actual stock and purchasability are not assessed.",
        ],
    }


def _record(operations: ScientificOperations, source_ref: str) -> dict[str, Any]:
    source = operations.store.read_artifact(source_ref)
    if source.get("operation") not in ROUTE_RECORD_OPERATIONS or source.get("execution_status") != "completed":
        raise ValueError("source_ref must identify a completed route proposal assessment or revision")
    if source["result"].get("schema_version") != "route_investigation.v1":
        raise ValueError("Unsupported route investigation schema")
    return source["result"]


def inspect_step(operations: ScientificOperations, source_ref: str, step_id: str) -> dict[str, Any]:
    """Retrieve one assessed step, neighboring branches, and canonical molecule audits."""
    record = _record(operations, source_ref)
    route = _proposal(record["proposal"])
    neighbors = external_route_step_neighbors(route, step_id)
    step = next(step for step in route.steps if step.external_step_id == step_id)
    assessment = next(item["assessment"] for item in record["assessment"]["step_assessments"] if item["external_step_id"] == step_id)
    molecules = [assessment["canonical_target_smiles"], *(canonical_molecule_components(assessment["canonical_precursor_smiles"] or "") or ())]
    return {
        "schema_version": "route_step_inspection.v1", "source_ref": source_ref,
        **neighbors, "proposal": step.to_dict(), "assessment": assessment,
        "step_review": next((item for item in record.get("step_reviews", []) if item["step_id"] == step_id), None),
        "molecule_audits": {smiles: operations.analyze_molecule(smiles) for smiles in dict.fromkeys(molecules) if smiles},
        "proposed_recipe_assessment": record["proposed_recipe_assessments"].get(step_id),
        "route_topology_gates": record["assessment"]["topology_gates"],
        "material_constraints": record["material_constraints"],
        "evidence_refs": record["evidence_refs"],
        "evidence_provenance": record.get("evidence_provenance", []),
        "evidence_warnings": record.get("evidence_warnings", []),
    }


def revise_branch(
    operations: ScientificOperations, source_ref: str, remove_step_ids: list[str],
    replacement_steps: list[dict[str, Any]], reason: str, evidence_refs: list[str] | None,
    assumptions: list[str] | None, risks: list[str] | None,
) -> dict[str, Any]:
    """Record a new proposed branch and recheck the whole route without mutating history."""
    if not isinstance(reason, str) or not reason.strip():
        raise ValueError("A revision requires an explicit reason")
    maximum = load_external_proposal_admission_policy().limits.maximum_route_steps
    if not isinstance(replacement_steps, list) or len(replacement_steps) > maximum:
        raise ValueError(f"replacement_steps must be a list of at most {maximum} physical steps")
    source = _record(operations, source_ref)
    assumptions = _strings(assumptions, "assumptions")
    risks = _strings(risks, "risks")
    if not risks:
        raise ValueError("Revision requires explicit unresolved risks")
    refs = [source_ref, *source["evidence_refs"], *_strings(evidence_refs, "evidence_refs")]
    mapping_evidence = {key: value for key, value in source.get("mapping_evidence", {}).items()
                        if key not in remove_step_ids}
    replacements = []
    for value in replacement_steps:
        value, mapping = resolve_saved_candidate(operations.store, value)
        replacements.append(_step(value, named=True))
        if mapping:
            mapping_evidence[value["external_step_id"]] = mapping
            refs.append(mapping["source_ref"])
    revision = revise_external_route_proposal(
        _proposal(source["proposal"]), remove_step_ids=tuple(_strings(remove_step_ids, "remove_step_ids")),
        replacement_steps=tuple(replacements),
    )
    record = assess_route(
        operations, revision.proposal.to_dict(), source["material_constraints"]["unavailable_starting_materials"],
        include_conditions=source["assessment_options"]["include_conditions"],
        include_forward=False, evidence_refs=refs,
    )
    change = revision.to_dict()
    del change["proposal"]
    return {
        **record, "source_ref": source_ref, "mapping_evidence": {**record["mapping_evidence"], **mapping_evidence},
        "revision": {**change, "reason": reason, "assumptions": assumptions, "risks": risks,
                     "basis": "proposed", "reassessment_scope": "all_steps_and_route_topology",
                     "improvement_status": "not_automatically_established"},
    }


def _exact_step_overlap(
    refs: list[str], records: list[dict[str, Any]],
) -> tuple[list[dict[str, Any]], dict[str, dict[str, list[str]]]]:
    """Compare assessed directed graph pairs; each occurrence belongs to its saved route."""
    occurrences: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    by_route = {ref: {"route_specific_step_ids": [], "uncomparable_step_ids": []} for ref in refs}
    for ref, record in zip(refs, records):
        steps = record["assessment"]["step_assessments"]
        id_counts = Counter(step["external_step_id"] for step in steps)
        uncomparable = by_route[ref]["uncomparable_step_ids"]
        for step in steps:
            step_id = step["external_step_id"]
            assessment = step["assessment"]
            precursors = assessment["canonical_precursor_smiles"]
            target = assessment["canonical_target_smiles"]
            input_valid = any(gate["gate_id"] == "input_structure" and gate["status"] == "pass"
                              for gate in assessment["gates"])
            if not precursors or not target or not input_valid or id_counts[step_id] != 1:
                if step_id not in uncomparable:
                    uncomparable.append(step_id)
                continue
            occurrences[precursors, target].append({"source_ref": ref, "step_id": step_id})

    shared = []
    for (precursors, target), members in occurrences.items():
        route_refs = {member["source_ref"] for member in members}
        if len(route_refs) > 1:
            shared.append({"precursor_smiles": precursors, "target_smiles": target, "occurrences": members})
        else:
            ref = members[0]["source_ref"]
            by_route[ref]["route_specific_step_ids"].extend(member["step_id"] for member in members)
    return shared, by_route


def compare_routes(
    operations: ScientificOperations, source_refs: list[str], input_refs: list[str] | None = None,
) -> dict[str, Any]:
    """Compare exact steps and supported target-bond constructions, with coverage."""
    refs = _strings(source_refs, "source_refs")
    if not 2 <= len(refs) <= 5 or len(set(refs)) != len(refs):
        raise ValueError("Compare two to five distinct recorded route alternatives")
    records = [_record(operations, ref) for ref in refs]
    inputs = {}
    for ref in _strings(input_refs, "input_refs"):
        review = _call(operations.store, ref, {"inspect_route_inputs"})["result"]
        route_ref = review["source_ref"]
        if route_ref not in refs or route_ref in inputs:
            raise ValueError("Supply at most one input inspection for each exact compared assessment")
        inputs[route_ref] = input_summary(ref, review)
    targets = {record["assessment"]["canonical_target_smiles"] for record in records}
    if None in targets or len(targets) != 1:
        raise ValueError("Compared routes must have the same valid canonical target")
    options = records[0]["assessment_options"]
    constraints = records[0]["material_constraints"]["unavailable_starting_materials"]
    if any(record["assessment_options"] != options or
           record["material_constraints"]["unavailable_starting_materials"] != constraints for record in records):
        raise ValueError("Compare routes assessed with the same options and declared material constraints")
    shared, by_route = _exact_step_overlap(refs, records)
    bonds = {}
    inventories = {}
    for ref, record in zip(refs, records):
        inventory = record.get("construction_review")
        if not inventory or inventory.get("definition_version") != CONSTRUCTION_REVIEW_VERSION:
            inventory = construction_inventory(record["assessment"])
        inventories[ref] = inventory
        for construction in inventory["key_constructions"]:
            step_id = construction["step_id"]
            bond = bonds.setdefault(construction["bond_id"], {
                **{k: construction[k] for k in ("bond_id", "target_atom_indices", "equivalent_target_atom_pairs",
                                                "elements", "bond_type")}, "occurrences": [],
            })
            bond["occurrences"].append({"source_ref": ref, "step_id": step_id,
                                        "projection_basis": construction["projection_basis"],
                                        "locally_matched_step_ids": construction["locally_matched_step_ids"]})
    shared_bonds = [bond for bond in bonds.values() if len({v["source_ref"] for v in bond["occurrences"]}) > 1]
    coverage = shared_construction_coverage(list(inventories.values()), shared_bonds)
    return {
        "schema_version": "route_comparison.v3", "target_smiles": next(iter(targets)),
        "source_refs": refs, "ranking": "not_performed", "experimental_feasibility": "not_established",
        "shared_exact_steps": shared,
        "shared_constructions": shared_bonds, "shared_construction_coverage": coverage,
        "alternatives": [{
            "source_ref": ref, "route_id": record["assessment"]["route_id"],
            **by_route[ref], **inventories[ref],
            "status": record["assessment"]["status"], "step_count": len(record["proposal"]["steps"]),
            "topology_gates": record["assessment"]["topology_gates"],
            "unresolved_step_ids": record["assessment"]["unresolved_step_ids"],
            "weakest_steps": record.get("weakest_steps", {"step_ids": [], "basis": "not_assessed"}),
            "step_evidence": comparison_evidence(record, inventories[ref]),
            "input_review": inputs.get(ref),
            "material_constraints": record["material_constraints"],
            "assessment_options": record["assessment_options"],
            "steps": [{"step_id": item["external_step_id"],
                       **{key: item["assessment"][key] for key in ("status", "strongest_evidence_tier", "gates", "warnings")}}
                      for item in record["assessment"]["step_assessments"]],
            "proposed_recipe_assessments": record["proposed_recipe_assessments"],
            "revision": record.get("revision"), "limitations": record["limitations"],
            "evidence_refs": record["evidence_refs"],
            "evidence_provenance": record.get("evidence_provenance", []),
            "evidence_warnings": record.get("evidence_warnings", []),
        } for ref, record in zip(refs, records)],
    }
