"""Regression checks for a strong, matched web and Python scaffold pilot."""

import asyncio
import json

import pytest

from chem_coworker.scientific_workspace.runtime.agent_runtime import AgentResult, AgentStopped
from chem_coworker.scientific_workspace.runtime.research_profiles import resolve_research_profile
from examples.ai_native import scaffold_agent_comparison as pilot
from examples.ai_native.scaffold_diagnostics import _patent_ids, _steps, diagnostics
from examples.ai_native.scaffold_review import score_review
from examples.ai_native.scaffold_server import serve


def test_panel_hidden_probes_and_unique_targets(tmp_path):
    cases = pilot.load_cases(pilot.PANEL)
    assert len(cases) == 10
    for extra in (
        {**cases[0], "case_id": "S11"},
        {**cases[1], "case_id": "../S11"},
        {**cases[1], "core_smiles": "P(=O)(O)O"},
    ):
        path = tmp_path / "cases.json"
        path.write_text(json.dumps({"cases": [cases[0], extra]}), "utf-8")
        with pytest.raises(ValueError):
            pilot.load_cases(path)


def _runtime():
    runtime = object.__new__(pilot.PilotRuntime)
    runtime.executable, runtime.model = "unused", "test"
    runtime.timeout_seconds = 180
    runtime.settings = resolve_research_profile(web_search="live", reasoning_effort="medium")
    return runtime


def test_isolated_script_verifies_server_exclusion(tmp_path, monkeypatch):
    from types import SimpleNamespace

    def command(argv, **kwargs):
        enabled = "mcp_servers.local_data.enabled=false" not in argv
        return SimpleNamespace(stdout=json.dumps([{"name": "local_data", "enabled": enabled}]))

    runtime = _runtime()
    monkeypatch.setattr("subprocess.run", command)
    assert "mcp_servers.local_data.enabled=false" in runtime.without_inherited_servers(tmp_path, [])
    monkeypatch.setattr("subprocess.run", lambda argv, **kwargs: command([]))
    with pytest.raises(RuntimeError, match="could not disable"):
        runtime.without_inherited_servers(tmp_path, [])


def test_isolated_script_preserves_parent_environment_and_rejects_stale_output(tmp_path):
    from chem_coworker.scientific_workspace.answers.answer_handoff import load_text_answer, prepare_answer_handoff
    from chem_coworker.scientific_workspace.runtime.runtime_environment import runtime_environment

    original = {"PYTHONPATH": str(tmp_path), "PYTHONSTARTUP": "injected.py", "PATH": "tools"}
    child = runtime_environment(None, search_tool={}, environment=original)
    assert "PYTHONPATH" not in child and "PYTHONSTARTUP" not in child
    assert original["PYTHONPATH"] == str(tmp_path)
    output = tmp_path / "agent-final.txt"
    output.write_text("Old answer", "utf-8")
    with pytest.raises(RuntimeError, match="already contains output"):
        prepare_answer_handoff(tmp_path, tmp_path)
    (tmp_path / "other.txt").hardlink_to(output)
    with pytest.raises(ValueError, match="not a link"):
        load_text_answer(tmp_path, tmp_path)


def test_pilot_keeps_python_and_web_but_only_offers_one_agent_the_mcp(tmp_path, monkeypatch):
    runtime = _runtime()
    monkeypatch.setattr(runtime, "without_inherited_servers",
                        lambda _, opts: [*opts, "-c", "mcp_servers.other.enabled=false"])
    for arm in pilot.ARMS:
        cmd = runtime.command(tmp_path, tmp_path / arm / "turn", None)
        assert "workspace-write" in cmd and 'web_search="live"' in cmd
        assert "features.shell_tool=false" not in cmd and "--ephemeral" in cmd
        assert "features.memories=false" in cmd and "mcp_servers.other.enabled=false" in cmd
        assert ("mcp_servers.scaffold_pilot.required=true" in cmd) == (arm == "assisted")
    with pytest.raises(ValueError):
        runtime.command(tmp_path, tmp_path / "turn", "old-thread")
    monkeypatch.setattr(runtime, "without_inherited_servers",
                        lambda _, opts: [*opts, "-c", "mcp_servers.scaffold_pilot.enabled=false"])
    with pytest.raises(RuntimeError, match="conflicts"):
        runtime.command(tmp_path, tmp_path / "assisted" / "turn", None)


def test_optional_mcp_only_advertises_the_two_smiles_arguments(tmp_path, monkeypatch):
    sdk = pytest.importorskip("mcp.server.fastmcp")
    directory = tmp_path / "investigation"
    pilot.InvestigationStore.create(directory, objective="Check public schema", baseline={})
    schemas = []

    def inspect(server, transport):
        assert transport == "stdio"
        schemas.extend(asyncio.run(server.list_tools()))

    monkeypatch.setattr(sdk.FastMCP, "run", inspect)
    serve(directory)
    tool, = schemas
    assert tool.name == "find_scaffold_constructions"
    assert tool.annotations.readOnlyHint and not tool.annotations.openWorldHint
    assert set(tool.inputSchema["properties"]) == {"target_smiles", "core_smiles"}


def test_pilot_records_failures_and_never_exposes_probes(tmp_path, monkeypatch):
    root, runtime = tmp_path / "run", _runtime()
    cases = pilot.load_cases(pilot.PANEL)[:2]
    monkeypatch.setattr(pilot, "frozen_inputs", lambda: ("fixture", {
        "baseline": {"artifacts": {}}, "assisted": {"artifacts": {"fragment_index": {}}},
    }))
    monkeypatch.setattr(pilot, "version", lambda name: "test")
    prompts = {}

    def turn(**kwargs):
        case, arm = kwargs["workspace"].parts[-2:]
        assert kwargs["execution_directory"] != kwargs["workspace"]
        assert not list(kwargs["execution_directory"].iterdir())
        assert not kwargs["thread_id"]
        prompts[case, arm] = kwargs["prompt"]
        if arm == "baseline":
            raise AgentStopped("timed_out")
        if case == "S02":
            raise RuntimeError("service failed")
        return AgentResult({"answer_markdown": "Withhold judgment."}, "one", {"output_tokens": 2})

    monkeypatch.setattr(runtime, "_run_turn", turn)
    pilot.run(root, cases, runtime, 2)
    for case in cases:
        for arm in pilot.ARMS:
            prompt = prompts[case["case_id"], arm]
            assert case["target_smiles"] in prompt and case["core_smiles"] not in prompt
            assert ("optional" in prompt) == (arm == "assisted")
            outcome = root / "trials" / case["case_id"] / arm / "outcome.json"
            if arm == "baseline":
                assert json.loads(outcome.read_text("utf-8"))["status"] == "timed_out"
    assert score_review(root)["delivered"] == {"baseline": 0, "assisted": 1}
    report = diagnostics(root)
    assert report["arms"]["baseline"]["delivery"] == {"timed_out": 2}
    assert report["arms"]["assisted"]["unparsed_or_missing"] == 2
    assert report["both_parseable"] == report["identical_forward_steps"] == 0
    with pytest.raises(ValueError, match="one matched pair"):
        pilot.run(tmp_path / "excessive", cases, runtime, 4)
    with pytest.raises(FileExistsError):
        pilot.run(root, cases, runtime, 2)


def test_diagnostics_preserve_stereo_and_ignore_serialization_differences():
    assert _steps("`CC.O>>CCO`") == _steps("O.CC>>OCC")
    assert _steps("C>>F[C@H](Cl)Br") != _steps("C>>F[C@@H](Cl)Br")
    assert _steps("C>>CC\nC>>") == []
    assert _patent_ids("US07696223B2") == _patent_ids("US7696223B2") == {"US7696223B2"}
    assert not _patent_ids("20260101123")
