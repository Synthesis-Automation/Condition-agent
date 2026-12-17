"""Multistep pilot controls, molecular graph diagnostics and independent review."""

import asyncio
import csv
import json

import pytest

from chem_coworker.scientific_workspace.runtime.agent_runtime import AgentResult, AgentStopped
from chem_coworker.scientific_workspace.runtime.research_profiles import resolve_research_profile
from examples.ai_native import route_agent_comparison as pilot
from examples.ai_native.route_diagnostics import check_answer, diagnostics
from examples.ai_native.route_review import score_review, write_review
from examples.ai_native.route_server import serve

ROUTE = """## Route 1
CCBr.O>>CCO | base
O=C(O)C.Br>>CC(=O)Br | activation
CCO.CC(=O)Br>>CCOC(C)=O | base
A proposal only.

## Route 2
CC(O)=O.OCC>>CCOC(C)=O | acid
"""
TARGET = "CCOC(=O)C"


def test_graph_checks_two_allowed_strategies_and_equivalent_serializations():
    first, second = check_answer(ROUTE, TARGET)
    assert first["written_graph_pass"] and second["written_graph_pass"]
    assert first["step_count"] == 3 and second["step_count"] == 1
    assert "CCO" in first["intermediates"] and "CCO" in second["leaves"]
    assert set(first["leaves"]) == {"CCBr", "O", "CC(=O)O", "Br"}


@pytest.mark.parametrize("line, issue", [
    ("CC>>C", "target_mismatch"), ("CC.C>>CCC\nCO>>CCO", "unconnected_step"),
    ("CC>>CO\nCO>>CC\nCC.O>>CCO", "cyclic_or_out_of_order"),
    ("CC>>CCO\nC>>CCO", "duplicate_producer"),
    ("CCCCCCCCCCCCC>>CCO", "sourcing_limit"),
    ("c1ccccc1-c1ccccc1>>CCO", "sourcing_limit"),
    ("not_smiles>>CCO", "invalid_structure"), ("C>>>>CCO", "invalid_step_line"),
    ("I abstain", "missing_steps"),
])
def test_bad_proposals_never_count_as_graph_passes(line, issue):
    row, = check_answer("## Route 1\n" + line, "CCO")
    assert issue in row["issues"] and not row["written_graph_pass"]


def test_stereo_kept_and_order_matters():
    row, = check_answer("## Route 1\nC>>F[C@H](Cl)Br", "F[C@@H](Cl)Br")
    assert "target_mismatch" in row["issues"]
    assert check_answer("Free text. No proposal.", "CCO") == []


def _runtime():
    runtime = object.__new__(pilot.RouteRuntime)
    runtime.executable, runtime.model = "unused", "test"
    runtime.timeout_seconds = 300
    runtime.settings = resolve_research_profile(web_search="live", reasoning_effort="medium")
    return runtime


def test_route_server_is_the_only_optional_difference(tmp_path, monkeypatch):
    runtime = _runtime()
    monkeypatch.setattr(runtime, "without_inherited_servers", lambda _, opts: opts)
    for arm in pilot.ARMS:
        cmd = runtime.command(tmp_path, tmp_path / arm / "turn", None)
        assert "workspace-write" in cmd and 'web_search="live"' in cmd and "--ephemeral" in cmd
        assert "features.shell_tool=false" not in cmd and "features.memories=false" in cmd
        assert "scaffold_server" not in str(cmd)
        assert ("mcp_servers.route_pilot.required=true" in cmd) == (arm == "assisted")


def test_route_server_schema(tmp_path, monkeypatch):
    sdk = pytest.importorskip("mcp.server.fastmcp")
    folder = tmp_path / "investigation"
    pilot.InvestigationStore.create(folder, objective="Check public schema", baseline={})
    schemas = []

    def inspect(server, transport):
        assert transport == "stdio"
        schemas.extend(asyncio.run(server.list_tools()))

    monkeypatch.setattr(sdk.FastMCP, "run", inspect)
    serve(folder)
    tool, = schemas
    assert tool.name == "find_similar_routes"
    assert tool.annotations.readOnlyHint and not tool.annotations.openWorldHint
    assert set(tool.inputSchema["properties"]) == {"target_smiles"}


def test_panel_frozen_before_repeat(tmp_path):
    cases = pilot.load_cases(pilot.PANEL)
    assert len(cases) == 10
    for extra in ({**cases[0], "case_id": "R11"}, {**cases[1], "case_id": "../R10"},
                  {**cases[1], "target_smiles": "CC.O"}):
        path = tmp_path / "cases.json"
        path.write_text(json.dumps({"cases": [cases[0], extra]}), "utf-8")
        with pytest.raises(ValueError):
            pilot.load_cases(path)


@pytest.fixture
def study(tmp_path, monkeypatch):
    root, runtime = tmp_path / "study", _runtime()
    cases = [{"case_id": "R01", "target_smiles": TARGET, "stratum": "hidden_label"},
             {"case_id": "R02", "target_smiles": "CCCO", "stratum": "other_hidden"}]
    captured = {}

    class Release:
        manifest = {"release_id": "fixture",
                    "artifacts": {k: {"sha256": "x"} for k in ("route_catalog", "evidence_catalog")}}

        def artifact(self, name):
            return tmp_path / name

    def snapshot(root, paths, **kwargs):
        assert not kwargs["include_guidance"]
        return {"code_files": {}, "artifacts": {k: {"sha256": "x"} for k in paths}}

    def turn(**kwargs):
        case, arm = kwargs["workspace"].parts[-2:]
        captured[case, arm] = kwargs
        if case == "R02" and arm == "baseline":
            raise AgentStopped("timed_out")
        return AgentResult({"answer_markdown": ROUTE}, case + arm, {"output_tokens": 1})

    monkeypatch.setattr(pilot, "resolve_processed_release", Release)
    monkeypatch.setattr(pilot, "capture_baseline", snapshot)
    monkeypatch.setattr(pilot, "version", lambda k: "test")
    monkeypatch.setattr(runtime, "_run_turn", turn)
    pilot.prepare(root, cases, runtime)
    pilot.execute(root, runtime, "repeat", 1)
    pilot.execute(root, runtime, "paired", 2, pilot.PANEL)
    write_review(root)
    return root, runtime, captured


def test_fresh_threads_same_controls_and_immutable_assignments(study):
    root, runtime, calls = study
    assert len(calls) == 6
    for (key, arm), kwargs in calls.items():
        assert not kwargs["thread_id"] and kwargs["execution_directory"] != kwargs["workspace"]
        assert ("find_similar_routes" in kwargs["prompt"]) == (arm == "assisted")
        assert "hidden_label" not in kwargs["prompt"] and "300 seconds" in kwargs["prompt"]
    with pytest.raises(FileExistsError):
        pilot.execute(root, runtime, "repeat", 2)
    runtime.model = "different"
    with pytest.raises(ValueError, match="changed"):
        pilot.execute(root, runtime, "paired", 2, pilot.PANEL)
    report = diagnostics(root)
    assert report["arms"]["baseline"]["delivery"] == {"delivered": 1, "timed_out": 1}
    assert report["comparisons"]["baseline_vs_repeat"]["identical_step_sets"] == 1
    assert report["arms"]["assisted"]["preferred_graph_pass"] == 1


def test_blinded_packet_effect_and_repeat_control(study):
    root, _, _ = study
    assert score_review(root)["status"] == "pending_review"
    key = json.loads((root / "review_key.json").read_text("utf8"))
    form = root / "review/form.csv"
    with form.open(encoding="utf-8-sig", newline="") as src:
        rows = list(csv.DictReader(src))
    assert len(rows) == 5
    for row in rows:
        arm = key["assignments"][row["case_id"]]["XYZ".index(row["side"])]
        row.update(willing_to_try="yes", source_verified="yes", critical_misattribution="no",
                   strategy="A", alternative_strategies="B" if arm == "assisted" else "",
                   source_locator="example", reason="verified")

    def save(values):
        with form.open("w", encoding="utf-8-sig", newline="") as dst:
            writer = csv.DictWriter(dst, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(values)

    save(rows)
    score = score_review(root)
    assert score["paired_outcomes"]["assisted_only"] == 1 and score["gain_per_100"] == 50
    assert score["exclusive_strategies"]["R01"]["assisted"] == ["B"]
    assert score["exclusive_strategies"]["R02"]["assisted"] == ["B"]
    save(rows[1:])
    with pytest.raises(ValueError, match="Missing"):
        score_review(root)
    rows[0]["alternative_strategies"] = "A"
    save(rows)
    with pytest.raises(ValueError, match="distinct"):
        score_review(root)
    (root / "review/answers.md").write_text("changed", "utf8")
    with pytest.raises(ValueError, match="changed"):
        score_review(root)
