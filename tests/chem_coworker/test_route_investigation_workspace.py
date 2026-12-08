"""Recorded proposed-route assessment, branch revision, recovery and comparison."""

from copy import deepcopy
from pathlib import Path

import pytest

from chem_coworker.scientific_workspace import InvestigationStore, ScientificWorkspace
from chem_coworker.scientific_workspace.core.baseline import (
    artifact_identity,
    code_manifest,
    environment_versions,
)
from chem_coworker.scientific_workspace.core.store import canonical_bytes
from core_retrosynthesis.external_proposal_assessment import (
    ExternalRetrosynthesisProposal,
    assess_external_retrosynthesis_proposal,
)
from core_retrosynthesis.external_route_admission import (
    ExternalRouteProposal,
    assess_external_route_proposal,
)
from core_retrosynthesis.generic_library import build_generic_library, save_generic_library
from tests.core_retrosynthesis_tests.test_external_proposal_admission import (
    _row,
    _route_value,
    FIRST_REACTION,
    SECOND_REACTION,
)


@pytest.fixture(scope="module")
def library():
    return build_generic_library(tuple(_row(reaction, ordinal) for ordinal, reaction in enumerate(
        (FIRST_REACTION, SECOND_REACTION, "CCBr.N>>CCN"), 1,
    )), levels=("L0", "L1", "L2"))


@pytest.fixture
def workspace(tmp_path: Path, library) -> ScientificWorkspace:
    root = Path(__file__).resolve().parents[2]
    path = tmp_path / "operators.json.gz"
    save_generic_library(library, path)
    baseline = {"repository": str(root), "code_files": code_manifest(root), "environment": environment_versions(),
                "artifacts": {"retro_library": artifact_identity(path)}}
    InvestigationStore.create(tmp_path / "investigation", objective="Development route revision", baseline=baseline)
    return ScientificWorkspace(tmp_path / "investigation")


def call(workspace, operation, **arguments):
    event = workspace.run(operation, arguments)
    saved = workspace.store.read_artifact(event.artifact_ref)
    assert saved["execution_status"] == "completed", saved
    return event, saved["result"]


def test_net_vinyl_ether_workup_has_two_separate_checks_on_one_step(workspace):
    from chem_coworker.scientific_workspace.views.step_assessments import answer_step_assessments
    from core_retrosynthesis.chemistry import canonical_smiles
    from tests.core_retrosynthesis_tests.test_vinyl_ether_workup import NET

    left, right = (canonical_smiles(side) for side in NET.split(">>"))
    proposal = {"external_step_id": "ketone", "precursor_smiles": left, "target_smiles": right,
                "mapped_reaction_smiles": NET}
    event, record = call(workspace, "assess_route_proposal", proposal={"target_smiles": right, "steps": [proposal]})
    review, = record["step_reviews"]
    assert review["compatibility"]["checks"]["workup_atom_provenance"]["status"] == "unresolved"
    assert review["precedent"]["status"] == "assessed_by_stage"
    assert [s["step_id"] for s in review["stages"]] == ["Coupling", "Aqueous hydrolysis"]
    assert all(s["basis"] == "proposed" and s["structural_status"] == "structurally_verified" for s in review["stages"])
    for detailed in (True, False):
        summary = workspace.call_summary(event, detailed=detailed)["result_summary"]
        assert len(summary["step_reviews"][0]["stages"]) == 2
    answer = workspace.route_answer({"target_smiles": right, "routes": [{"steps": [{"reaction_smiles": NET}]}]})
    step, = answer["steps"]
    checks = answer_step_assessments(workspace.store, answer)[step["id"]]["structural_assessments"]
    assert checks and all(len(check["step_review"]["stages"]) == 2 for check in checks)


def test_handoff_uses_the_published_branch_for_comparison_and_input_evidence(workspace):
    original = _route_value()
    target = original["target_smiles"]
    alternative = {"external_step_id": "other", "target_smiles": target,
                   "precursor_smiles": "CCN.O=C(Cl)c1ccccc1"}
    full, _ = call(workspace, "assess_route_proposal", proposal=original)
    other, _ = call(workspace, "assess_route_proposal", proposal={"target_smiles": target, "steps": [alternative]})
    old, _ = call(workspace, "compare_route_proposals", source_refs=[full.artifact_ref, other.artifact_ref])
    skeleton = workspace.route_answer({"target_smiles": target, "routes": [
        {"steps": [{"reaction_smiles": SECOND_REACTION}]}]})
    pending = workspace.answer_preflight(skeleton)["pending_inspections"]
    assert pending == [{"step_id": "r1_s1", "operation": "inspect_step_precedents",
                        "arguments": {"source_ref": full.artifact_ref, "step_id": "step-2", "limit": 3}}]
    old_inputs, _ = call(workspace, "inspect_route_inputs", source_ref=full.artifact_ref)
    for route, step in ((full, "step-2"), (other, "other")):
        call(workspace, "inspect_step_precedents", source_ref=route.artifact_ref, step_id=step)

    request = {"target_smiles": target, "routes": [
        {"steps": [{"reaction_smiles": alternative["precursor_smiles"] + ">>" + target}]},
        {"steps": [{"reaction_smiles": SECOND_REACTION}]},
    ]}
    with pytest.raises(ValueError, match="published steps and starting materials"):
        workspace.route_answer({**request, "comparison_ref": old.artifact_ref})
    draft = workspace.route_answer(request)
    gaps = workspace.answer_preflight(draft)
    assert gaps["valid"] and any(w.get("unmatched_route_ids") == ["r2"] for w in gaps["warnings"])
    stale = workspace.answer_preflight({**draft, "evidence_refs": [old_inputs.artifact_ref]})
    assert not stale["valid"] and "Starting-material review" in stale["error"]

    suffix, _ = call(workspace, "revise_route_branch", source_ref=full.artifact_ref,
                     remove_step_ids=["step-1"], replacement_steps=[], reason="Start at ethylamine",
                     risks=["Supply of the new starting material requires verification."])
    matching, _ = call(workspace, "compare_route_proposals", source_refs=[suffix.artifact_ref, other.artifact_ref])
    correct = workspace.route_answer({**request, "comparison_ref": matching.artifact_ref})
    from chem_coworker.scientific_workspace.answers.route_scope import cited_comparison_summary

    assert cited_comparison_summary(workspace.store, correct)["artifact_ref"] == matching.artifact_ref
    assert cited_comparison_summary(workspace.store, {**correct, "evidence_refs": [old.artifact_ref]}) is None
    assert matching.artifact_ref in correct["evidence_refs"]
    reviewed = workspace.answer_preflight(correct)
    assert reviewed["valid"]
    assert reviewed["pending_inspections"] == []
    assert all(w["gap"] != "route_comparison_scope_changed" for w in reviewed["warnings"])
    assert {w["source_ref"] for w in reviewed["warnings"] if w["gap"] == "route_inputs_not_inspected"} == {
        suffix.artifact_ref, other.artifact_ref,
    }
    other_inputs, _ = call(workspace, "inspect_route_inputs", source_ref=other.artifact_ref)
    request["routes"][1]["steps"][0]["support"] = [{"ref": other_inputs.artifact_ref, "locator": "Starting materials"}]
    misplaced = workspace.answer_preflight(workspace.route_answer(request))
    assert not misplaced["valid"] and "Starting-material review" in misplaced["error"]


@pytest.mark.parametrize("proposal", [
    {"target_smiles": "CCN", "precursor_smiles": "CC=O.N"},
    {"target_smiles": "CCN", "precursor_smiles": "N.CC=O"},
    {"target_smiles": "CCN", "precursor_smiles": "CC.CN"},
    {"target_smiles": "invalid", "precursor_smiles": "CCO"},
    {"target_smiles": "CCO", "precursor_smiles": "CC=O.N",
     "mapped_reaction_smiles": "[CH3:1][CH:2]=[O:3].[NH3:4]>>[CH3:1][CH2:2][NH2:4]"},
])
def test_step_adapter_preserves_positive_negative_ambiguous_and_conflicting_evidence(workspace, library, proposal) -> None:
    _, result = call(workspace, "assess_route_step", proposal=proposal)
    direct = assess_external_retrosynthesis_proposal(ExternalRetrosynthesisProposal.from_dict(proposal), library)
    assert canonical_bytes(result["assessment"]) == canonical_bytes(direct.to_dict())
    assert result["experimental_feasibility"] == "not_established"
    assert result["assessment"]["actionable"] is False


def test_route_assessment_and_inspection_preserve_domain_evidence(workspace, library) -> None:
    event, record = call(workspace, "assess_route_proposal", proposal=_route_value())
    direct = assess_external_route_proposal(ExternalRouteProposal.from_dict(_route_value()), library)
    assert canonical_bytes(record["assessment"]) == canonical_bytes(direct.to_dict())
    inspected, view = call(workspace, "inspect_route_step", source_ref=event.artifact_ref, step_id="step-1")
    assert view["downstream_step_ids"] == ["step-2"]
    assert "CCN" in view["molecule_audits"]
    assert view["assessment"]["precedent_matches"]
    assert inspected.evidence_refs == (event.artifact_ref,)


def test_interrupted_route_exposes_verified_steps_and_resumes_after_reopen(workspace, library, monkeypatch):
    from core_retrosynthesis import external_route_admission
    from chem_coworker.scientific_workspace.views.step_assessments import answer_step_assessments

    route = _route_value()
    first, second = route["steps"]
    assess = external_route_admission.assess_external_retrosynthesis_proposal
    seen = []

    def interrupt(proposal, *args, **kwargs):
        seen.append(proposal.target_smiles)
        if len(seen) == 2:
            raise RuntimeError("Simulated interruption after the first physical step")
        return assess(proposal, *args, **kwargs)

    monkeypatch.setattr(external_route_admission, "assess_external_retrosynthesis_proposal", interrupt)
    failed = workspace.run("assess_route_proposal", {"proposal": route})
    assert workspace.store.read_artifact(failed.artifact_ref)["execution_status"] == "error"
    answer = {"molecules": [{"id": f"{n}-{key}", "smiles": step[key]}
                            for n, step in enumerate(route["steps"]) for key in ("precursor_smiles", "target_smiles")],
              "steps": [{"id": step["external_step_id"], "reactant_ids": [f"{n}-precursor_smiles"],
                         "product_ids": [f"{n}-target_smiles"]} for n, step in enumerate(route["steps"])]}
    boundary = workspace.store.append("answer", answer)
    partial = answer_step_assessments(workspace.store, answer, answer_ref=boundary.artifact_ref)
    assert partial[first["external_step_id"]]["status"] == "recorded"
    assert partial[second["external_step_id"]]["status"] == "not_recorded"
    partial_ref = partial[first["external_step_id"]]["structural_assessments"][0]["artifact_ref"]
    resumed = ScientificWorkspace(workspace.store.root)
    final, value = call(resumed, "assess_route_proposal", proposal=route)
    assert seen == [first["target_smiles"], second["target_smiles"], second["target_smiles"]]
    assert partial_ref == value["step_checkpoint_refs"][0]
    reference = assess_external_route_proposal(ExternalRouteProposal.from_dict(route), library)
    assert canonical_bytes(value["assessment"]) == canonical_bytes(reference.to_dict())
    for step in answer_step_assessments(workspace.store, answer).values():
        assert len(step["structural_assessments"]) == 1
        assert step["structural_assessments"][0]["artifact_ref"] == final.artifact_ref
    assert answer_step_assessments(workspace.store, answer, answer_ref=boundary.artifact_ref) == partial
    count = len(seen)
    replay = resumed.store.read_artifact(resumed.replay(final.artifact_ref).artifact_ref)
    assert replay["matches"] and len(seen) == count + 2


def test_branch_revision_rechecks_preserved_downstream_step_and_replays_after_reopen(workspace, monkeypatch) -> None:
    source, before = call(workspace, "assess_route_proposal", proposal=_route_value(), unavailable_starting_materials=["CC=O"])
    source_bytes = canonical_bytes(workspace.store.read_artifact(source.artifact_ref))
    from core_retrosynthesis import external_route_admission

    original = external_route_admission.assess_external_retrosynthesis_proposal
    checked = []

    def spy(proposal, *args, **kwargs):
        checked.append(proposal.target_smiles)
        return original(proposal, *args, **kwargs)

    monkeypatch.setattr(external_route_admission, "assess_external_retrosynthesis_proposal", spy)
    reopened = ScientificWorkspace(workspace.store.root)
    revision, after = call(reopened, "revise_route_branch", source_ref=source.artifact_ref,
                          remove_step_ids=["step-1"], replacement_steps=[{
                              "external_step_id": "step-1", "target_smiles": "CCN", "precursor_smiles": "CCBr.N",
                          }], reason="Declared aldehyde is unavailable; investigate an alternative amine preparation",
                          risks=["Overalkylation and experimental feasibility remain unverified"])
    assert len(checked) == 2 and _route_value()["target_smiles"] in checked
    assert before["material_constraints"]["status"] == "violated"
    assert after["material_constraints"]["status"] == "satisfied_for_declared_constraints"
    assert after["revision"]["preserved_step_ids"] == ["step-2"]
    assert after["revision"]["improvement_status"] == "not_automatically_established"
    assert after["assessment_options"] == before["assessment_options"]
    assert canonical_bytes(workspace.store.read_artifact(source.artifact_ref)) == source_bytes
    assert source.artifact_ref in revision.evidence_refs
    compare, table = call(reopened, "compare_route_proposals", source_refs=[source.artifact_ref, revision.artifact_ref])
    assert len(table["alternatives"]) == 2 and table["ranking"] == "not_performed"
    assert compare.evidence_refs == (source.artifact_ref, revision.artifact_ref)
    assert [row["route_specific_step_ids"] for row in table["alternatives"]] == [["step-1"], ["step-1"]]
    assert table["shared_exact_steps"][0]["occurrences"] == [
        {"source_ref": source.artifact_ref, "step_id": "step-2"},
        {"source_ref": revision.artifact_ref, "step_id": "step-2"},
    ]
    shared_bonds = table["shared_constructions"]
    assert table["shared_construction_coverage"] == "complete"
    assert len(shared_bonds) == 2
    assert {
        tuple((item["source_ref"], item["step_id"]) for item in bond["occurrences"])
        for bond in shared_bonds
    } == {
        ((source.artifact_ref, step_id), (revision.artifact_ref, step_id))
        for step_id in ("step-1", "step-2")
    }
    for alternative in table["alternatives"]:
        assert len(alternative["key_constructions"]) == 2
        assert alternative["unresolved_construction_step_ids"] == []
    brief = reopened.call_summary(compare)["result_summary"]
    assert brief["shared_exact_step_count"] == 1
    assert brief["shared_exact_steps"][0]["occurrences"] == table["shared_exact_steps"][0]["occurrences"]
    detailed = reopened.call_summary(compare, detailed=True)["result_summary"]
    assert detailed["shared_exact_steps"] == table["shared_exact_steps"]
    for summary in (brief, detailed):
        assert [row["route_specific_step_ids"] for row in summary["alternatives"]] == [["step-1"], ["step-1"]]
    replay = ScientificWorkspace(workspace.store.root).replay(revision.artifact_ref)
    assert workspace.store.read_artifact(replay.artifact_ref)["matches"] is True


def test_exact_step_comparison_uses_directed_graph_pairs_across_distinct_routes(workspace) -> None:
    def assess(steps: list[tuple[str, str, str]]) -> str:
        event, _ = call(workspace, "assess_route_proposal", proposal={
            "target_smiles": "CCN", "steps": [
                {"external_step_id": name, "precursor_smiles": precursors, "target_smiles": product}
                for name, precursors, product in steps
            ],
        })
        return event.artifact_ref

    first = assess([
        ("amine", "CCBr.N", "CCN"), ("reverse", "CC", "C=C"),
        ("chiral", "NC(C)=O", "N[C@@H](C)O"), ("isotope", "C=O", "CO"),
        ("twice", "O.O", "OO"), ("invalid", "invalid", "CN"),
    ])
    second = assess([
        ("renamed", "[NH3:8].BrCC", "NCC"), ("reverse", "C=C", "CC"),
        ("chiral", "NC(C)=O", "N[C@H](C)O"), ("isotope", "[13CH2]=O", "CO"),
        ("once", "O", "OO"), ("invalid", "invalid", "CN"),
    ])
    third = assess([
        ("other", "CC=O.N", "CCN"), ("repeat", "CC=O.N", "CCN"),
        ("same-id", "CCBr.N", "CCN"), ("same-id", "CC=O", "CCO"),
    ])
    _, result = call(workspace, "compare_route_proposals", source_refs=[first, second, third])
    assert result["shared_exact_steps"] == [{
        "precursor_smiles": "CCBr.N", "target_smiles": "CCN",
        "occurrences": [{"source_ref": first, "step_id": "amine"}, {"source_ref": second, "step_id": "renamed"}],
    }]
    left, right, other = result["alternatives"]
    assert left["uncomparable_step_ids"] == right["uncomparable_step_ids"] == ["invalid"]
    assert set(left["route_specific_step_ids"]) == {"reverse", "chiral", "isotope", "twice"}
    assert set(right["route_specific_step_ids"]) == {"reverse", "chiral", "isotope", "once"}
    assert other["route_specific_step_ids"] == ["other", "repeat"]
    assert other["uncomparable_step_ids"] == ["same-id"]
    assert left["status"] == right["status"] == "invalid"
    assert result["shared_constructions"] == []
    assert result["shared_construction_coverage"] == "indeterminate"


def test_unsupported_revision_remains_inspectable_and_noop_is_an_error(workspace) -> None:
    source, _ = call(workspace, "assess_route_proposal", proposal=_route_value())
    unknown, record = call(workspace, "revise_route_branch", source_ref=source.artifact_ref,
                          remove_step_ids=["step-1"], replacement_steps=[{
                              "external_step_id": "step-1", "target_smiles": "CCN", "precursor_smiles": "CC.CN",
                          }], reason="Investigate an unsupported alternative", risks=["No validated correspondence"])
    assert record["assessment"]["status"] == "partially_supported"
    assert "step-1" in record["assessment"]["unresolved_step_ids"]
    _, broken = call(workspace, "revise_route_branch", source_ref=unknown.artifact_ref,
                     remove_step_ids=["step-2"], replacement_steps=[], reason="Demonstrate disconnected topology",
                     risks=["Target no longer produced"])
    assert broken["assessment"]["status"] == "invalid"
    assert broken["material_constraints"]["status"] == "unknown"
    error = workspace.run("revise_route_branch", {
        "source_ref": source.artifact_ref, "remove_step_ids": [], "replacement_steps": [],
        "reason": "No change", "risks": ["No change"],
    })
    assert workspace.store.read_artifact(error.artifact_ref)["execution_status"] == "error"


def test_unknown_fields_bad_sources_and_mismatched_comparisons_are_rejected(workspace) -> None:
    value = _route_value()
    altered = deepcopy(value)
    altered["steps"][0]["confidence"] = 1
    for proposal in (altered, {**value, "admission_status": "verified"}):
        error = workspace.run("assess_route_proposal", {"proposal": proposal})
        assert workspace.store.read_artifact(error.artifact_ref)["execution_status"] == "error"
    good, _ = call(workspace, "assess_route_proposal", proposal=value)
    constrained, _ = call(workspace, "assess_route_proposal", proposal=value, unavailable_starting_materials=["CCN"])
    failed = workspace.run("compare_route_proposals", {"source_refs": [good.artifact_ref, constrained.artifact_ref]})
    assert "same options" in workspace.store.read_artifact(failed.artifact_ref)["error"]["message"]
    note = workspace.store.note("hypothesis", "Not scientific execution evidence")
    failed = workspace.run("assess_route_proposal", {"proposal": value, "evidence_refs": [note.artifact_ref]})
    assert workspace.store.read_artifact(failed.artifact_ref)["execution_status"] == "error"


def test_supplied_recipe_is_assessed_separately_and_forward_challenge_is_optional(workspace) -> None:
    _, recipe = call(workspace, "resolve_recipe", components=[{
        "raw_identifier": "ethanol", "source_field": "user", "identifier_type": "name",
    }])
    _, result = call(workspace, "assess_route_step", proposal={
        "target_smiles": "CCN", "precursor_smiles": "CC=O.N", "proposed_conditions": recipe,
    })
    assert result["proposed_recipe_assessment"]["schema_version"] == "reaction_recipe_assessment.v3"
    assert result["assessment"]["forward_assessment"] is None
    assert next(gate for gate in result["assessment"]["gates"] if gate["gate_id"] == "condition_support")["status"] == "unresolved"


def test_material_constraint_cannot_be_silently_removed_during_revision(workspace) -> None:
    source, _ = call(workspace, "assess_route_proposal", proposal=_route_value(), unavailable_starting_materials=["CC=O"])
    error = workspace.run("revise_route_branch", {
        "source_ref": source.artifact_ref, "remove_step_ids": [], "replacement_steps": [],
        "reason": "Attempt to change constraints", "risks": ["Unresolved"], "unavailable_starting_materials": [],
    })
    assert workspace.store.read_artifact(error.artifact_ref)["execution_status"] == "error"


def test_requested_condition_retrieval_requires_recorded_data(workspace) -> None:
    error = workspace.run("assess_route_step", {
        "proposal": {"target_smiles": "CCN", "precursor_smiles": "CC=O.N"}, "include_conditions": True,
    })
    saved = workspace.store.read_artifact(error.artifact_ref)
    assert saved["execution_status"] == "error"
    assert "condition_index" in saved["error"]["message"]


@pytest.mark.parametrize("target", ["CCN", "[He]", "invalid"])
def test_single_step_preserves_engine_evidence_without_stock_or_internal_review(workspace, library, target, monkeypatch) -> None:
    from chem_coworker.contracts import RetrosynthesisRequest
    from chem_coworker.retrosynthesis import RetrosynthesisCoworker
    from chem_coworker.multistep import MultistepRetrosynthesisCoworker

    def forbidden(*args, **kwargs):
        pytest.fail("Single-step workspace must not invoke a multistep planner or hidden reviewer")

    monkeypatch.setattr(MultistepRetrosynthesisCoworker, "plan", forbidden)
    event, result = call(workspace, "disconnect_target", target_smiles=target)
    direct = RetrosynthesisCoworker(
        library=library, library_path=workspace.operations._path("retro_library"),
    ).disconnect(RetrosynthesisRequest(
        target_smiles=target, top_k=3, max_templates_to_apply=40,
        max_candidates_to_validate=10, include_conditions=False,
    ))
    assert canonical_bytes(result) == canonical_bytes(direct.to_dict())
    assert result["request"]["review"]["mode"] == "off"
    assert result["review"] is None
    assert "stock_index" not in workspace.store.manifest["baseline"]["artifacts"]
    if target == "CCN":
        assert result["strategies"]
        summary = workspace.call_summary(event)["result_summary"]
        candidate = summary["strategies"][0]["representative"]
        assert candidate["precursor_smiles"] == result["strategies"][0]["representative"]["precursor_smiles"]
        assert candidate["forward_validation_status"] == "verified_signature"
        assert summary["warnings"] == result["warnings"]
    else:
        assert not result["strategies"]
    replay = ScientificWorkspace(workspace.store.root).replay(event.artifact_ref)
    assert workspace.store.read_artifact(replay.artifact_ref)["matches"] is True


def test_agent_selects_next_intermediate_and_assesses_assembled_route(workspace) -> None:
    from rdkit import Chem

    def canonical(smiles: str) -> str:
        return Chem.MolToSmiles(Chem.MolFromSmiles(smiles))
    target = _route_value()["target_smiles"]
    first, initial = call(workspace, "disconnect_target", target_smiles=target)
    chosen = next(candidate for strategy in initial["strategies"]
                  for candidate in [strategy["representative"], *strategy["alternate_realizations"]]
                  if "CCN" in candidate["precursor_smiles"].split("."))
    # Caller explicitly chooses a leaf; the first call has not expanded it.
    second, expanded = call(workspace, "disconnect_target", target_smiles="CCN")
    amine = next(strategy["representative"] for strategy in expanded["strategies"]
                 if canonical(strategy["representative"]["precursor_smiles"]) == canonical("CC=O.N"))
    event, route = call(workspace, "assess_route_proposal", proposal={
        "target_smiles": target,
        "steps": [
            {"external_step_id": "amide", "target_smiles": chosen["target_smiles"],
             "precursor_smiles": chosen["precursor_smiles"]},
            {"external_step_id": "amine", "target_smiles": amine["target_smiles"],
             "precursor_smiles": amine["precursor_smiles"]},
        ],
    }, evidence_refs=[first.artifact_ref, second.artifact_ref])
    assert len(route["assessment"]["step_assessments"]) == 2
    assert route["assessment"]["status"] == "admitted_review_only"
    assert event.evidence_refs == (first.artifact_ref, second.artifact_ref)


@pytest.mark.parametrize("operation", ["plan_routes", "revise_routes", "prepare_route_proposal"])
def test_workspace_rejects_automatic_route_operations(workspace, operation) -> None:
    assert operation not in {item["name"] for item in workspace.operations.catalog()}
    error = workspace.run(operation, {})
    assert "Unknown scientific operation" in workspace.store.read_artifact(error.artifact_ref)["error"]["message"]


@pytest.mark.parametrize("extra", [{"max_depth": 3}, {"beam_width": 6}, {"review": {"mode": "always"}}, {"top_k": 0}])
def test_single_step_rejects_planner_review_and_invalid_options(workspace, extra) -> None:
    error = workspace.run("disconnect_target", {"target_smiles": "CCN", **extra})
    assert workspace.store.read_artifact(error.artifact_ref)["execution_status"] == "error"


def test_single_step_conditions_are_opt_in_and_require_recorded_data(workspace) -> None:
    error = workspace.run("disconnect_target", {"target_smiles": "CCN", "include_conditions": True})
    assert "condition_index" in workspace.store.read_artifact(error.artifact_ref)["error"]["message"]


def test_prompt_assigns_multistep_decisions_to_agent(workspace) -> None:
    from chem_coworker.scientific_workspace.agent_context.prompts import investigation_prompt

    prompt = investigation_prompt(workspace, "Propose a synthesis")
    assert "Do not invoke the built-in multistep planner, including through custom Python scripts." in prompt
    assert "assess_route_proposal" in prompt
    assert "single-step" in prompt
    assert "Do not read answer-schema.json at startup" in prompt
    assert "decision-critical field" in prompt
    assert "Repeat a search only with a" in " ".join(prompt.split())
    for retired in ("plan_routes", "revise_routes", "prepare_route_proposal", "beam_width"):
        assert retired not in prompt


def test_prompt_compact_route_example_validates_against_real_contract(workspace) -> None:
    import ast

    from chem_coworker.scientific_workspace.answers.answer_contracts import ScientificAnswer
    from chem_coworker.scientific_workspace.agent_context.prompts import investigation_prompt

    prompt = investigation_prompt(workspace, "Propose a synthesis")
    snippet = next(block.split("\n```", 1)[0] for block in prompt.split("```python\n")
                   if block.startswith("draft = w.route_answer("))
    source = workspace.capture_source("Example 1: test illustration only.",
                                      url="https://example.org/paper", locator="Example 1")
    # Evaluate only the trusted documentation's input expression, not its file handoff.
    expression = ast.Expression(ast.parse(snippet).body[0].value.args[0])
    request = eval(compile(expression, "prompt-example", "eval"), {"__builtins__": {}}, {
        "target_smiles": "CC=O", "reactants": "CCO", "product": "CC=O",
        "saved_ref": source.artifact_ref,
    })
    answer = ScientificAnswer.model_validate(workspace.route_answer(request))
    assert not answer.steps[0].conditions
    assert answer.routes[0].step_ids == [answer.steps[0].id]
    assert answer.sources[0].artifact_ref == source.artifact_ref
    assert not answer.steps[0].literature_reactions
