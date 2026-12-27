"""Offline agent integration checks with a synthetic snapshot and no model calls."""

from hashlib import sha256
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys
from threading import Event

from pydantic import ValidationError
import pytest

from app.web_api import scientific_chat
from app.web_api.scientific_models import ModelChoice
from chem_coworker.scientific_workspace.runtime import agent_runtime
from examples.ai_native.pilot_runtime import MatchedPilotRuntime
from precedent_poc import Database
from precedent_poc.build import build
from precedent_poc.tests.test_database import _CN, _sample
from precedent_poc.web.agent import Agent, Turn
from precedent_poc.web import agent as pilot_agent


@pytest.fixture(scope="module")
def snapshot(tmp_path_factory: pytest.TempPathFactory) -> Path:
    folder = tmp_path_factory.mktemp("pilot's sample")
    _sample(folder, [("a", _CN)])
    return build(folder, workers=1)


@pytest.fixture
def agent(snapshot: Path, monkeypatch: pytest.MonkeyPatch) -> Agent:
    monkeypatch.setattr(
        agent_runtime, "find_codex", lambda _: ("offline-codex", "test")
    )
    monkeypatch.setattr(agent_runtime, "discover_ripgrep", lambda **_: {})
    models = (
        ModelChoice("first", "First", ("low", "high"), "low"),
        ModelChoice("second", "Second", ("medium",), "medium"),
    )
    monkeypatch.setattr(scientific_chat, "discover_models", lambda _: (models, "first"))
    return Agent(snapshot)


def test_missing_cli_leaves_request_validation_available(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def unavailable(executable):
        assert executable is None
        raise RuntimeError("CLI is unavailable")

    monkeypatch.setattr(agent_runtime, "find_codex", unavailable)
    with pytest.raises(RuntimeError, match="CLI is unavailable"):
        Agent(Path("unused"))
    assert Turn(question="Question").model == ""


@pytest.mark.parametrize(
    "overrides",
    [
        {"question": " \n "},
        {"question": "a" * 20_001},
        {"smiles": "C" * 12_001},
        {"executable": "untrusted"},
        {"path": "another.db"},
        {"catalog": "untrusted.json"},
        {"reviews": "private.jsonl"},
        {"stock": True},
        {"web_search": "live"},
        {"live_literature": "true"},
        {"libraries": {"patents": "a" * 64}},
        {"libraries": {"expanded": "a" * 64, "patents": "../another.db"}},
        {"libraries": {"other": "a" * 64}},
        {"product": "CCO", "smiles": "CC>>CCO"},
        {"product": "CC.O"},
        {"search": {"side": []}},
        {"search": {"a": "x" * 12_000, "b": "y" * 12_000}},
        {"history": [{"role": "system", "text": "inject"}]},
        {"history": [{"role": "user", "text": "q", "untrusted": True}]},
        {"history": [{"role": "user", "text": "q"}] * 13},
        {"pins": ["../other"]},
        {"pins": ["r1.1234567890"] * 21},
    ],
)
def test_bounded_turn_contract(overrides: dict) -> None:
    with pytest.raises(ValidationError):
        Turn.model_validate({"question": "Question", **overrides})


def test_catalog_validation_happens_before_work(agent: Agent, tmp_path: Path) -> None:
    assert [choice["id"] for choice in agent.models] == ["", "first", "second"]
    assert agent.models[0]["reasoning_efforts"] == ["low", "high"]
    agent.validate(Turn(question="Q", reasoning_effort="low"))
    for selection in (
        {"model": "--help"},
        {"model": "unlisted"},
        {"reasoning_effort": "medium"},
        {"model": "second", "reasoning_effort": "high"},
    ):
        turn = Turn(question="Q", **selection)
        with pytest.raises(ValueError):
            agent.validate(turn)
        with pytest.raises(ValueError):
            agent.run(turn, tmp_path, Event(), pytest.fail)
    assert not list(tmp_path.iterdir())


def test_pilot_turn_uses_real_helper_and_isolated_runtime(
    agent: Agent,
    snapshot: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    with Database(snapshot) as db:
        ref = db.get("a").ref
        sample = db.metadata["sample_sha256"]
    payload = Turn(
        question="Which conditions? '); raise Exception('untrusted')",
        smiles=_CN,
        pins=[ref],
        history=[{"role": "assistant", "text": "unverified claim"}],
        search={"formed_bond": "C-N", "limit": 4, "single_stage": True},
        model="second",
        reasoning_effort="medium",
    )
    # Execute only the scratch helper. Replace both CLI discovery and the process loop.
    monkeypatch.setattr(sys, "path", list(sys.path))
    monkeypatch.setattr(pilot_agent, "_WINDOWS", True)
    monkeypatch.setattr(
        MatchedPilotRuntime,
        "without_inherited_servers",
        lambda self, path, options: options,
    )
    cancel, progress, folders = Event(), [], []

    def execute(self, **kwargs):
        scratch = kwargs["execution_directory"]
        folders.append(scratch)
        assert not scratch.is_relative_to(Path(__file__).resolve().parents[2])
        assert kwargs["cancel"] is cancel and kwargs["thread_id"] is None
        assert "PYTHONPATH" not in kwargs["environment"]
        logs = kwargs["turn_directory"]
        assert logs.is_relative_to(tmp_path)
        command = self.command(scratch, logs, None)
        assert "workspace-write" in command and "--ephemeral" in command
        assert 'web_search="disabled"' in command and "resume" not in command
        assert (
            "features.plugins=false" in command and "features.memories=false" in command
        )
        prompt = (logs / "prompt.txt").read_text("utf-8")
        context = json.loads(prompt.splitlines()[-1])
        assert sample[:12] in prompt
        assert "from access import reagents" in prompt
        assert "No external searches." in prompt
        if len(folders) == 1:
            assert any(
                line.startswith("Matching reactant and product structures")
                and ref in line
                for line in prompt.splitlines()
            )
            assert context == payload.model_dump(
                exclude={"model", "reasoning_effort", "evidence"}
            )
            assert command[command.index("--model") + 1] == "second"
            assert 'model_reasoning_effort="medium"' in command
        else:
            assert "Matching reactant and product structures" not in prompt
            assert "--model" not in command
            assert not any(arg.startswith("model_reasoning_effort=") for arg in command)
            assert context["history"] == []
        assert payload.question not in command
        helper = scratch / "access.py"
        assert "untrusted" not in helper.read_text("utf-8")
        assert str(snapshot) not in helper.read_text("utf-8")
        with runpy.run_path(str(helper))["db"] as opened:
            staged = Path(opened._con.execute("PRAGMA database_list").fetchone()[2])
            assert staged.parent == scratch and not staged.samefile(snapshot)
            assert opened._con.execute("PRAGMA query_only").fetchone()[0] == 1
            assert opened.metadata["sample_sha256"] == sample
            assert opened.get(ref).observation_id == "a"
            assert opened.reactions(formed_bond="C-N")[0].ref == ref
        notify = kwargs["on_event"]
        notify({"type": "turn.started"})
        for kind in ("reasoning", "agent_message", "command_execution"):
            notify({"type": "item.started", "item": {"type": kind, "text": "private"}})
        notify({"type": "turn.completed"})
        (logs / "agent-final.txt").write_text(f"**Lead** {ref}", encoding="utf-8")
        return "thread", {}, ""

    monkeypatch.setattr(MatchedPilotRuntime, "_execute", execute)
    for index, turn in enumerate((payload, Turn(question="Next"))):
        directory = tmp_path / str(index)
        directory.mkdir()
        result = agent.run(turn, directory, cancel, progress.append)
        assert result.answer == f"**Lead** {ref}" and not result.additions
        assert (directory / "pilot" / "turn" / "runtime-request.json").is_file()
        assert not folders[-1].exists()
    assert folders[0] != folders[1]
    assert "Running a local command" in progress and "private" not in str(progress)


def test_scratch_reagents_check_identifiers_and_keep_product_claims_separate(
    snapshot: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Exercise the generated helper with a real observation and offline catalog."""
    import reagent_poc

    monkeypatch.setattr(sys, "path", list(sys.path))
    payload = Turn(question="Compare Pd-170'); raise RuntimeError('untrusted')")
    prompt = pilot_agent._prepare(tmp_path, snapshot, payload)
    assert "reagents.lookup" in prompt and "reagents.compare_ligands" in prompt
    assert "reagents.neighbors" in prompt and "Missing readout" in prompt
    assert "reagents.design_panel" in prompt and "p.unfilled" in prompt
    assert "reagents.panel_contexts" in prompt and "partners=c.partners" in prompt
    assert "catalyst=s.catalyst" in prompt and "ligand=s.ligand" in prompt
    assert "Never guess a label" in prompt and "weak analogy" in prompt
    for objective in ("balanced", "exploration", "performance"):
        assert f'objective="{objective}"' in prompt
    assert all(name in prompt for name in ("higher_area", "frequent", "nearest"))
    assert "reagents.pending_products" in prompt and "pending human review" in prompt
    assert "substance.cas" in prompt
    assert "conflicts" in prompt and "live availability" in prompt
    assert json.loads(prompt.splitlines()[-1])["question"] == payload.question
    helper = tmp_path / "access.py"
    assert "untrusted" not in helper.read_text("utf-8")
    # Importing access.py must not incur registry work on unrelated turns.
    with monkeypatch.context() as lazy:
        lazy.setattr(reagent_poc, "ReagentLibrary", lambda: pytest.fail("eager reagent load"))
        handles = runpy.run_path(str(helper))
    with handles["db"] as db:
        reagents = handles["reagents"]
        row = db.get("a")
        component = row.raw["conditions"]["components"][0]
        ids = {x["identifier_type"]: x["value"] for x in component["identifiers"]}
        alcohol = reagents.lookup(ids["name"], cas=ids["cas"], smiles="CCO")
        assert alcohol.substance.cas == "64-17-5" and alcohol.stock is None
        assert reagents.lookup(ids["name"], smiles="CO").status == "conflict"
        assert reagents.search("PhMe", role="solvent", limit=1)[0].stock is None
        assert reagents.lookup("Pd-170").status == "review"
        catalyst = reagents.lookup("Pd-170", supplier="Johnson Matthey")
        assert catalyst.listings == reagents.products("Pd-170", supplier="Johnson Matthey")
        assert catalyst.listings[0].status == "linked"
        assert any(form.ligand == "SPhos" for form in catalyst.same_precursor)
        assert reagents.ligand_observation(catalyst, reagents.lookup("XPhos")).status == "bound"
        held = reagents.lookup("Pd-161", supplier="Johnson Matthey")
        assert held.status == "conflict" and held.substance is None
        assert held.listings[0].product.conflict_url
        assert reagents.lookup("BINAP").status == "ambiguous"
        assert reagents.pending_products("unknown-test-id") == ()
        assert reagents.supplier_checks("unknown-test-id") == ()
        assert reagents.supplier_leads("unknown-test-id") == ()
        assert reagents.lookup("no ligand", scope="roche-v2.1").status == "control"
        assert reagents.lookup("no ligand").status == "unresolved"
        with pytest.raises(TypeError):
            reagents.lookup("EtOH", stock=True)
        with pytest.raises(TypeError):
            reagents.available_contexts("XPhos", path=tmp_path)
        assert not handles["evidence"]
        assert pilot_agent.collect(db, tmp_path, set()) == ([], False)


def test_scratch_screen_is_optional_offline_and_checksum_checked(
    snapshot: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Exercise the real paired-screen functions against a tiny synthetic snapshot."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    from reagent_poc import behavior, screens, source

    monkeypatch.setattr(sys, "path", list(sys.path))
    local = tmp_path / "tiny.parquet"
    monkeypatch.setattr(source, "DEFAULT_SOURCE", local)
    monkeypatch.setattr(source, "urlopen", lambda *a, **k: pytest.fail("network"))
    pilot_agent._prepare(tmp_path, snapshot, Turn(question="Ligand alternatives?"))
    handles = runpy.run_path(str(tmp_path / "access.py"))
    with handles["db"]:
        reagents = handles["reagents"]
        assert any(x.name == "SPhos" for x in reagents.structural_neighbors("XPhos"))
        results = reagents.neighbors("THF", role="solvent", sort="properties", limit=3)
        assert results.source_sha256 is None and results.anchor.name == "Tetrahydrofuran"
        assert len(results.neighbors) == 3 and results.neighbors[0].components
        assert not reagents.neighbors("THF", sort="outcome").neighbors
        panel = reagents.design_panel("XPhos Pd(crotyl)Cl", budget=6, sourcing="linked")
        assert panel.precursor == "Pd(crotyl)Cl" and panel.unfilled == 2
        assert panel.objective == "balanced"
        assert all(w.ligand and not w.behavior for w in panel.wells)
        exploratory = reagents.design_panel("THF", budget=3, objective="exploration")
        assert exploratory.objective == "exploration"
        assert [w.strategy for w in exploratory.wells] == ["reference", "diverse", "diverse"]
        with pytest.raises(ValueError):
            reagents.design_panel("THF", objective="other")
        with pytest.raises(TypeError):
            reagents.design_panel("THF", source=local)
        with pytest.raises(TypeError):
            reagents.panel_contexts("THF", source=local)
        unavailable = reagents.panel_contexts("XPhos", precursor="Pd(crotyl)Cl")
        assert not unavailable.available and unavailable.reason and not unavailable.choices
        with pytest.raises(RuntimeError, match="screen is unavailable"):
            reagents.available_contexts("XPhos")
        assert not local.exists()
        background = dict.fromkeys(screens.BACKGROUND_FIELDS)
        background.update({
            "FG A": "ArCl", "FG B": "ArNH2", "Reaction Type": "C-N",
            "output_column": "2 h at 60 C", "Base": "K2CO3",
        })
        rows = [
            dict(background, ELN_ID="demo", PLATENUMBER=1, Coordinate=well,
                 AREA_TOTAL_REDUCED=area, Ligand=name, Catalyst=f"{name} Pd(crotyl)Cl")
            for name, well, area in [("XPhos", "A1", 0.0), ("SPhos", "A2", 7.0)]
        ]
        rows.append(dict(rows[0], Coordinate="A3", Ligand=None))
        pq.write_table(pa.Table.from_pylist(rows), local)
        digest = sha256(local.read_bytes()).hexdigest()
        for module in (source, screens, behavior):
            monkeypatch.setattr(module, "SOURCE_SHA256", digest)
        (ctx,) = reagents.available_contexts("XPhos")
        report = reagents.compare_ligands(
            "XPhos", reaction=ctx.reaction, partners=ctx.partners, form="Pd(crotyl)Cl"
        )
        assert report.source_sha256 == digest
        (comparison,) = report.comparisons
        (pair,) = comparison.evidence
        assert (pair.experiment, pair.plate, pair.anchor[0].area) == ("demo", 1, 0)
        assert (comparison.candidate, pair.candidate[0].coordinate) == ("SPhos", "A2")
        params = dict(query="XPhos Pd(crotyl)Cl", budget=2, objective="performance")
        supported = reagents.design_panel(**params, minimum_experiments=1)
        assert supported.objective == "performance" and supported.source_sha256 == digest
        gain = supported.wells[1]
        assert gain.strategy == "higher_area" and gain.ligand.name == "SPhos"
        assert gain.behavior.plate_median_delta == 7 and gain.behavior.experiments == 1
        assert gain.behavior.examples[0].experiment == "demo"
        frequent = reagents.design_panel(**params)
        assert frequent.wells[1].strategy == "frequent"
        assert frequent.wells[1].behavior.candidate_wells == 1
        contexts = reagents.panel_contexts("K2CO3", role="base")
        assert contexts.available
        (choice,) = contexts.choices
        assert choice.reference_wells == choice.wells == len(choice.systems) == 3
        system = next(s for s in choice.systems if s.ligand == "XPhos")
        selected = dict(
            query="K2CO3", role="base", budget=2, reaction=choice.reaction,
            partners=choice.partners, catalyst=system.catalyst, ligand=system.ligand,
        )
        context = reagents.design_panel(**selected).context
        assert context.wells == context.reference_wells == 1
        assert context.catalyst == system.catalyst and context.ligand == system.ligand
        # The same catalyst is also present with an unreported ligand. Omitting
        # the ligand must select only that observation, never both.
        unreported = reagents.design_panel(
            **{k: v for k, v in selected.items() if k != "ligand"}
        ).context
        assert unreported.ligand == "" and unreported.wells == 1
        assert unreported.catalyst == system.catalyst
        with pytest.raises(ValueError):
            reagents.design_panel(**{**selected, "ligand": "SPhos"})
        with pytest.raises(ValueError):
            reagents.design_panel(**{**selected, "reaction": "invented"})
        # A graph with different handles must not recover the available C-N evidence.
        other = "Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1"
        assert not reagents.panel_contexts(params["query"], reaction_smiles=other).choices
        restricted = reagents.design_panel(**params, reaction_smiles=other, minimum_experiments=1)
        assert restricted.context.matched_contexts == 0 and restricted.warnings
        assert restricted.wells[1].strategy == "nearest"
        free = reagents.design_panel("XPhos", budget=2, objective="performance")
        assert free.wells[1].strategy == "nearest" and not free.wells[1].behavior
        assert free.source_sha256 is None
        local.write_bytes(b"changed")
        with pytest.raises(ValueError, match="checksum"):
            reagents.available_contexts("XPhos")


def test_joint_search_and_live_access_are_per_turn(
    agent: Agent, snapshot: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    folder = tmp_path / "patents"
    folder.mkdir()
    _sample(folder, [("patent", _CN)])
    paths = {"expanded": snapshot, "patents": build(folder, workers=1)}
    checksums = {}
    for name, path in paths.items():
        with Database(path) as db:
            checksums[name] = db.metadata["sample_sha256"]
    monkeypatch.setattr(pilot_agent, "library_paths", lambda: paths)
    monkeypatch.setattr(pilot_agent, "_WINDOWS", True)
    monkeypatch.setattr(sys, "path", list(sys.path))
    monkeypatch.setattr(
        MatchedPilotRuntime, "without_inherited_servers", lambda self, path, opts: opts
    )
    calls = []

    def execute(self, **kwargs):
        scratch = kwargs["execution_directory"]
        logs = kwargs["turn_directory"]
        command = self.command(scratch, logs, None)
        prompt = (logs / "prompt.txt").read_text("utf-8")
        handles = runpy.run_path(str(scratch / "access.py"))
        assert "from access import reagents" in prompt and "reagents" in handles
        with handles["db"] as primary:
            if not calls:
                assert 'web_search="live"' in command
                assert "fenced ```route" in prompt
                assert handles["expanded"] is primary
                assert len(list(scratch.rglob("precedents.sqlite"))) == 2
                with handles["patents"] as patents:
                    assert patents.get("patent").observation_id == "patent"
                    assert patents._con.execute("PRAGMA query_only").fetchone()[0] == 1
            else:
                assert 'web_search="disabled"' in command
                assert "expanded" not in handles and "patents" not in handles
                assert "fenced ```route" not in prompt
        calls.append(scratch)
        (logs / "agent-final.txt").write_text("OK", encoding="utf-8")
        return "thread", {}, ""

    monkeypatch.setattr(MatchedPilotRuntime, "_execute", execute)
    first = Turn(question="Routes?", product="CCO", live_literature=True, libraries=checksums)
    for index, turn in enumerate((first, Turn(question="Next"))):
        directory = tmp_path / str(index)
        directory.mkdir()
        assert agent.run(turn, directory, Event(), lambda _: None).answer == "OK"
    assert len(calls) == 2 and not any(p.exists() for p in calls)


@pytest.mark.parametrize("failure", ["disk", "metadata", "truncated", "rows"])
def test_staging_failure_prevents_model_call(
    agent: Agent, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, failure: str
) -> None:
    """A bad copy must fail before Codex and must not touch the published sample."""
    import sqlite3
    from contextlib import closing

    folders = []
    original = pilot_agent.shutil.copyfile
    monkeypatch.setattr(pilot_agent, "_WINDOWS", True)

    def damage(source, staged):
        folders.append(staged.parent)
        if failure == "disk":
            raise OSError("private file name")
        if failure == "truncated":
            staged.write_bytes(b"partial")
            return
        original(source, staged)
        with closing(sqlite3.connect(staged)) as con:
            if failure == "rows":
                con.execute("DELETE FROM observations")
            else:
                con.execute(
                    "UPDATE metadata SET value=? WHERE key='sample_sha256'", ("0" * 64,)
                )
            con.commit()

    monkeypatch.setattr(pilot_agent.shutil, "copyfile", damage)
    monkeypatch.setattr(
        MatchedPilotRuntime, "_run_turn", lambda *a, **k: pytest.fail("launched")
    )
    with pytest.raises(RuntimeError, match="prepare the private pilot database") as exc:
        agent.run(Turn(question="Q"), tmp_path, Event(), pytest.fail)
    assert "private file name" not in str(exc.value)
    assert len(folders) == 1 and not folders[0].exists()
    assert not list(tmp_path.iterdir())


@pytest.mark.skipif(
    sys.platform != "win32" or os.getenv("PILOT_CHECK_SANDBOX") != "1",
    reason="Opt in to the installed Windows Codex sandbox with PILOT_CHECK_SANDBOX=1",
)
def test_native_sandbox_can_read_turn_sample(snapshot: Path) -> None:
    """Launch a real isolated Python command without sending a model request."""
    from tempfile import TemporaryDirectory

    from reagent_poc.source import DEFAULT_SOURCE

    executable, _ = agent_runtime.find_codex()
    with TemporaryDirectory(prefix="precedent-pilot-") as tmp:
        scratch = Path(tmp)
        pilot_agent._prepare(scratch, snapshot, Turn(question="Q", smiles=_CN))
        screen_probe = ""
        if DEFAULT_SOURCE.is_file():
            screen_probe = (
                "report = reagents.compare_ligands('XPhos', reaction='Suzuki-Miyaura', "
                "partners=('ArBr', 'ArB(OH)2'), form='Pd(crotyl)Cl')\n"
                "assert any(c.candidate == 'SPhos' and c.evidence for c in report.comparisons)\n"
            )
        (scratch / "probe.py").write_text(
            "from access import db, evidence, reagents\n"
            "with db:\n"
            "    row = db.reactions(formed_bond='C-N')[0]\n"
            "    assert db.get(row.ref).observation_id == 'a'\n"
            "    assert reagents.lookup('EtOH').substance.cas == '64-17-5'\n"
            "    assert reagents.lookup('Pd-170', supplier='Johnson Matthey').listings\n"
            "    evidence.keep(row.ref, 'Inspect the recorded conditions')\n"
            "    print('sample readable')\n" + screen_probe,
            encoding="utf-8",
        )
        result = subprocess.run(
            [
                executable,
                "sandbox",
                "-c",
                'sandbox_mode="workspace-write"',
                "--",
                sys.executable,
                "-B",
                "-X",
                "utf8",
                "probe.py",
            ],
            cwd=scratch,
            capture_output=True,
            timeout=120,
            encoding="utf-8",
            errors="replace",
        )
        assert result.returncode == 0, result.stderr[-1000:]
        assert "sample readable" in result.stdout
        with Database(snapshot) as db:
            kept, invalid = pilot_agent.collect(db, scratch.resolve(), set())
        assert not invalid and [row["id"] for row in kept] == ["a"]


def test_stale_pins_failure_and_cancellation(
    agent: Agent,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    cancel, folders = Event(), []

    def run_turn(self, **kwargs):
        folders.append(kwargs["execution_directory"])
        if len(folders) == 1:
            raise RuntimeError("Provider unavailable")
        kwargs["cancel"].set()
        return agent_runtime.AgentResult({"answer_markdown": "Late answer"}, "id", {})

    monkeypatch.setattr(MatchedPilotRuntime, "_run_turn", run_turn)
    turn = Turn(question="Q")
    cancel.set()
    with pytest.raises(agent_runtime.AgentStopped, match="cancelled"):
        agent.run(turn, tmp_path, cancel, pytest.fail)
    cancel.clear()
    with pytest.raises(ValueError, match="pinned observation"):
        agent.run(
            Turn(question="Q", pins=["r2.0123456789"]), tmp_path, cancel, pytest.fail
        )
    assert not folders and not list(tmp_path.iterdir())
    with pytest.raises(RuntimeError, match="Provider unavailable"):
        agent.run(turn, tmp_path, cancel, lambda _: None)
    second = tmp_path / "next"
    second.mkdir()
    with pytest.raises(agent_runtime.AgentStopped, match="cancelled"):
        agent.run(turn, second, cancel, lambda _: None)
    assert len(folders) == 2 and not any(path.exists() for path in folders)


def test_failed_isolation_never_launches_or_discloses_the_command(
    agent: Agent,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def failed(*args, **kwargs):
        raise subprocess.CalledProcessError(1, ["codex", "private-configuration"])

    monkeypatch.setattr(MatchedPilotRuntime, "without_inherited_servers", failed)
    monkeypatch.setattr(
        subprocess, "Popen", lambda *args, **kwargs: pytest.fail("Unexpected CLI")
    )
    with pytest.raises(RuntimeError, match="tool isolation") as error:
        agent.run(Turn(question="Q"), tmp_path, Event(), lambda _: None)
    assert "private-configuration" not in str(error.value)
