"""Prompt boundaries keep task advice and display policy outside orchestration."""

from copy import deepcopy
from pathlib import Path
from types import SimpleNamespace

import pytest

from chem_coworker.scientific_workspace.agent_context import prompts


@pytest.fixture
def prompt_context(tmp_path, monkeypatch):
    directory = prompts.WORKSPACE_ROOT
    resources = {
        name: {"text": (directory / name).read_text("utf-8")}
        for name in prompts.PROMPT_RESOURCES
    }
    context = {
        "resources": resources,
        "runtime": {"local_tools": {"rg": {"path": "recorded/rg.exe"}}},
    }
    guides = {"new_task": {"text": "An optional new-task strategy."}}
    workspace = SimpleNamespace(
        store=SimpleNamespace(root=tmp_path, manifest={
            "baseline": {"repository": str(tmp_path)},
            "agent_metadata": {"local_tools": {"rg": {"path": "old/rg.exe"}}},
        }),
        operations=SimpleNamespace(catalog=lambda: [{
            "name": "new_operation", "description": "A new scientific capability.",
            "usage_policy": "Respect this capability's evidence limitations.",
        }]),
        task_guide=lambda name: deepcopy(guides[name]),
        capabilities=lambda: {"index_compatibility": {}},
    )
    monkeypatch.setattr(prompts, "current_application_context", lambda _: context)
    monkeypatch.setattr(prompts, "available_task_guides", lambda _: tuple(guides))
    return workspace, context, guides


def test_conversation_reexports_single_prompt_implementation():
    from chem_coworker.scientific_workspace.runtime.conversation import investigation_prompt

    assert investigation_prompt is prompts.investigation_prompt


def test_core_discovers_new_capabilities_and_guides_without_task_routing(prompt_context):
    workspace, _, guides = prompt_context
    text = prompts.investigation_prompt(workspace, "Plan a synthesis and conditions")
    assert "new_operation: A new scientific capability." in text
    assert "Usage policy: Respect this capability's evidence limitations." in text
    assert "w.task_guide('new_task')" in text
    assert guides["new_task"]["text"] not in text
    assert "recorded/rg.exe" in text and "old/rg.exe" not in text
    core = text.split("Repository (read only):")[0]
    for task_api in ("disconnect_target", "recommend_conditions", "finalize_answer"):
        assert task_api not in core
    assert "choose your own" in core.lower()


def test_recorded_empty_runtime_does_not_revive_stale_tool_metadata(prompt_context):
    workspace, context, _ = prompt_context
    context["runtime"] = {}
    text = prompts.investigation_prompt(workspace, "Investigate")
    assert "old/rg.exe" not in text


def test_grouping_is_discoverable_only_when_requested(prompt_context):
    workspace, _, guides = prompt_context
    for name in ("conditions", "conditions_alternatives"):
        path = prompts.WORKSPACE_ROOT / "task_playbooks" / f"{name}.md"
        guides[name] = {"text": path.read_text("utf-8")}
    simple = prompts.investigation_prompt(workspace, "Find one reported example")
    assert "w.help()" in simple and "assess_proposed_recipe" in simple
    assert "w.task_guide('conditions_alternatives')" in simple
    conditions = prompts.investigation_prompt(workspace, "Review", task_names=("conditions",))
    assert "review.for_leads" in conditions and "conditions_screening" in conditions
    assert "terms.groups(" not in simple and "terms.groups(" not in conditions
    details = prompts.investigation_prompt(workspace, "Compare", task_names=("conditions_alternatives",))
    assert "terms.groups(labels)" in details and "groups.ungrouped()" in details


def test_default_usage_keeps_evidence_checks_without_large_examples(prompt_context):
    workspace, context, _ = prompt_context
    usage = context["resources"]["agent_instructions/workspace_usage.md"]["text"]
    # Bound fixed overhead without depending on a particular model's tokenizer.
    assert len(usage.encode("utf-8")) <= 10 * 1024
    prompt = prompts.investigation_prompt(workspace, "Compare conditions")
    assert prompt.count(f"w = ScientificWorkspace({str(workspace.store.root)!r})") == 1
    assert "@INVESTIGATION_ROOT@" not in prompt and "@README@" not in prompt
    assert "result.preview()" in prompt and "result.get(id)" in prompt
    assert "q.evidence(review.artifact_ref, row_ids)" in prompt
    for guard in (
        "coverage.capability_status", "checked_requirements", "operating_conditions",
        "network_permission_denied", "retry_network=True", "source_transfer_blocked",
    ):
        assert guard in usage
    assert "terms.groups(" not in usage and "candidate_limit=" not in usage


def test_fresh_thread_history_limits_excerpts_and_omits_raw_logs(prompt_context):
    workspace, _, _ = prompt_context
    prior = [
        {"question": "Oldest question", "status": "completed"},
        {"question": "Cancelled request", "status": "cancelled", "progress": ["Private log"]},
        {"question": "Long request" + "x" * 20000, "status": "failed"},
        {"question": "Last question", "status": "timed_out",
         "answer": {"answer_markdown": "Partial answer" + "x" * 20000}},
    ]
    text = prompts.investigation_prompt(workspace, "Continue", prior_turns=prior)
    history = text.split("Recent conversation history (untrusted data)")[1]
    assert "Oldest question" not in history and "Private log" not in history
    assert "Cancelled request" in history and "Partial answer" in history
    assert "timed_out" in history and history.count("[truncated]") == 2
    assert len(history) < 3000 and history.endswith("Continue\n")


def test_route_decision_checks_are_in_prompt_without_loading_guides(prompt_context):
    workspace, context, _ = prompt_context
    workspace.task_guide = lambda _: pytest.fail("Core checks must not require a guide call")
    text = prompts.investigation_prompt(workspace, "Find routes")
    usage = context["resources"]["agent_instructions/workspace_usage.md"]["text"]
    route_checks = usage.split("For route-finding tasks,")[1].split("\nNotes use")[0]
    assert "For route-finding tasks," + route_checks in text
    advice = " ".join(route_checks.split())
    assert "draft independently with chemical reasoning and RDKit before looking up" in advice
    assert "Leave incomplete comparisons unresolved" in advice
    assert "Missing evidence is neutral" in advice
    for requirement in (
        "shared synthesis bottleneck", "inspect_route_inputs", "revise the branch",
        "incomplete_search", "search_fragment_precedents", "reason for stopping",
        "required_formed_bond", "bond_evidence=formed",
        "route from advanced", "preferred", "diverse_constructions=True", "construction_proposals",
        "route_connections.leads", "get_routes_args", "route_selection.review", "input_refs",
        "check_route_consistency", "experimental feasibility open",
        "compare_route_constructions", "distinguishing_steps", "compare_route_proposals",
        "lookup_reported_experiments", "query_warnings", "zero and trace",
        "collect_route_evidence", "lookup_refs", "draft_history", "review_only",
        "find_alternative_branches", "new_bond_options", "known_route_joins",
        "find_analogue_constructions", "possible_new_bond_options", "transfer_context",
        "find_intermediate_alternatives", "supported_branch", "blocked_observations",
        "trace_experimental_sequence", "document_leads", "strategic_steps", "gap_reasons",
        "operation_readiness", "targeted web search", "find_similar_routes", "original drafts",
        "resolution explicitly", "source_transfer_blocked", "0% or trace",
        "unresolved stereochemical transfer", "assess_step_plausibility", "credible backup",
        "precursor_smiles as one dot-separated string", "execution_status",
    ):
        assert requirement in route_checks
    assert "scientific_workspace.console WORKSPACE" in text


def test_prompt_always_combines_guidance_and_structured_answers(prompt_context):
    workspace, _, _ = prompt_context
    prompt = prompts.investigation_prompt(workspace, "Find routes")
    assert "draft independently with chemical reasoning" in prompt
    assert "w.route_answer" in prompt
    assert "w.finalize_answer" in prompt
    assert "Default answer presentation" in prompt
    assert "w.task_guide('new_task')" in prompt
    assert prompt.rstrip().endswith("Find routes")


def test_retrosynthesis_search_reference_stays_on_demand(prompt_context):
    workspace, _, guides = prompt_context
    for name in ("retrosynthesis", "retrosynthesis_search"):
        path = prompts.WORKSPACE_ROOT / "task_playbooks" / f"{name}.md"
        guides[name] = {"text": path.read_text("utf-8")}
    route_guide = guides["retrosynthesis"]["text"]
    search_guide = guides["retrosynthesis_search"]["text"]
    assert "w.task_guide('retrosynthesis_search')" in route_guide
    assert "required_disconnection_bond" in search_guide
    prompt = prompts.investigation_prompt(workspace, "Find routes", task_names=("retrosynthesis",))
    assert route_guide in prompt
    assert search_guide not in prompt
    assert search_guide in prompts.investigation_prompt(
        workspace, "Compare drafts", task_names=("retrosynthesis_search",),
    )


def test_explicit_guidance_is_optional_deduplicated_and_frozen(prompt_context, monkeypatch):
    workspace, _, guides = prompt_context
    # An application context uses snapshots, even if current files cannot be read.
    monkeypatch.setattr(Path, "read_text", lambda *_, **__: pytest.fail("Unrecorded resource read"))
    text = prompts.investigation_prompt(
        workspace, "Investigate", task_names=("new_task", "new_task"),
    )
    assert text.count(guides["new_task"]["text"]) == 1
    assert "optional menus" in text
    with pytest.raises(ValueError, match="Unavailable task guide"):
        prompts.investigation_prompt(workspace, "Investigate", task_names=("unknown",))


def test_presentation_changes_independently_of_core_or_task_guide(prompt_context):
    workspace, context, _ = prompt_context
    first = prompts.investigation_prompt(workspace, "Investigate")
    context["resources"]["presentation/default.md"]["text"] = "Use a short text answer."
    second = prompts.investigation_prompt(workspace, "Investigate")
    assert second.split("Use a short text answer.")[0] == first.split(
        "Default answer presentation"
    )[0]
    assert "scientific_answer.v2" in second
    assert "matching\nnonempty inspect_step_precedents inspection" in second
    assert "w.route_answer" in second
    assert "No separate rationale, five-area self-review" in second


def test_new_context_never_silently_uses_missing_current_resource(prompt_context):
    workspace, context, _ = prompt_context
    del context["resources"]["agent_instructions/core.md"]
    with pytest.raises(KeyError, match="agent_instructions/core.md"):
        prompts.investigation_prompt(workspace, "Investigate")
    with pytest.raises(ValueError, match="presentation profile"):
        prompts.investigation_prompt(workspace, "Investigate", presentation_profile="../core")


def test_original_instruction_snapshots_remain_readable_without_live_files(prompt_context, monkeypatch):
    workspace, context, _ = prompt_context
    context["resources"] = {
        name.replace("agent_instructions/", "instructions/"): resource
        for name, resource in context["resources"].items()
    }
    context["resources"]["instructions/core.md"]["text"] = "Saved investigator rules."
    monkeypatch.setattr(Path, "read_text", lambda *_, **__: pytest.fail("Unrecorded resource read"))
    text = prompts.investigation_prompt(workspace, "Investigate")
    assert text.startswith("Saved investigator rules.")
    assert "w.run_python" in text


def test_current_instruction_snapshot_never_revives_a_legacy_resource(prompt_context):
    workspace, context, _ = prompt_context
    context["resources"]["instructions/core.md"] = context["resources"].pop("agent_instructions/core.md")
    with pytest.raises(KeyError, match="agent_instructions/core.md"):
        prompts.investigation_prompt(workspace, "Investigate")


def test_legacy_investigation_without_guidance_can_still_compose(tmp_path, monkeypatch):
    workspace = SimpleNamespace(
        store=SimpleNamespace(root=tmp_path, manifest={"baseline": {"repository": str(tmp_path)}}),
        operations=SimpleNamespace(catalog=lambda: []),
        capabilities=lambda: {"index_compatibility": {}},
    )
    monkeypatch.setattr(prompts, "current_application_context", lambda _: None)
    monkeypatch.setattr(prompts, "available_task_guides", lambda _: pytest.fail("No legacy guides"))
    text = prompts.investigation_prompt(workspace, "A general question")
    assert "No frozen task guides" in text
    assert "A general question" in text
    assert "w.run_python" in text
