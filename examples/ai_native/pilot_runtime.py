"""Shared isolated working directories and optional single-server agent comparisons."""

from __future__ import annotations

from datetime import datetime, timedelta, timezone
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from threading import Event
from time import monotonic
from typing import Any, Callable

from chem_coworker.scientific_workspace.answers.answer_handoff import load_text_answer, prepare_answer_handoff
from chem_coworker.scientific_workspace.core.process_utils import hidden_process_options
from chem_coworker.scientific_workspace.runtime.agent_runtime import (
    AgentResult, AgentStopped, CodexRuntime,
)
from chem_coworker.scientific_workspace.runtime.runtime_environment import runtime_environment


def write_json(path: Path, data: Any) -> None:
    """Never overwrite a prior result."""
    with path.open("x", encoding="utf-8") as handle:
        json.dump(data, handle, indent=2, ensure_ascii=False)


class MatchedPilotRuntime(CodexRuntime):
    """Run isolated experimental comparisons outside the interactive workspace."""

    arms: tuple[str, ...]
    server: Path
    server_name: str
    question: str
    extra: str

    def describe(self) -> dict[str, Any]:
        """Record the pilot's free-text output separately from a workspace answer."""
        return {
            **super().describe(),
            "answer_transport": {"schema_version": "agent_text.v1", "answer_file": "agent-final.txt"},
        }

    def without_inherited_servers(self, workspace: Path, settings: list[str]) -> list[str]:
        """Return CLI settings with inherited MCP servers explicitly disabled."""
        overrides = list(settings)
        # An empty table override can merge with inherited servers. Disable each
        # resolved server explicitly instead; never log its credentials/config.
        servers = subprocess.run(
            [self.executable, *overrides, "mcp", "list", "--json"], cwd=workspace,
            capture_output=True, text=True, encoding="utf-8", timeout=10,
            check=True, **hidden_process_options(),
        )
        records = json.loads(servers.stdout)
        if not isinstance(records, list):
            raise RuntimeError("Cannot establish MCP isolation")
        for server in records:
            name = server["name"]
            # CLI override keys split on dots; TOML-quoting a component creates
            # a different key on supported CLI releases. Refuse ambiguous names.
            if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z0-9_-]+", name):
                raise RuntimeError("Cannot isolate an MCP server with an unsupported configuration name")
            overrides.extend(["-c", f"mcp_servers.{name}.enabled=false"])
        verified = subprocess.run(
            [self.executable, *overrides, "mcp", "list", "--json"], cwd=workspace,
            capture_output=True, text=True, encoding="utf-8", timeout=10,
            check=True, **hidden_process_options(),
        )
        remaining = json.loads(verified.stdout)
        if not isinstance(remaining, list) or any(server.get("enabled") is not False for server in remaining):
            raise RuntimeError("Runtime could not disable all configured MCP servers")
        return overrides

    def command(self, workspace: Path, turn_directory: Path, thread_id: str | None) -> list[str]:
        """Disable inherited servers. Only the assisted trial receives the search."""
        if thread_id or turn_directory.parent.name not in self.arms:
            raise ValueError("This pilot requires a new isolated trial")
        cmd = self._execution_command(workspace, None)
        options = self.without_inherited_servers(workspace, [
            "-c", "project_doc_max_bytes=0", "-c", 'developer_instructions=""',
            "-c", "features.memories=false", "-c", "features.skip_host_skill_discovery=true",
            "-c", "features.plugins=false", "-c", "features.multi_agent=false",
            "-c", "features.apps=false", "-c", "features.hooks=false",
        ])
        if turn_directory.parent.name == "assisted":
            if f"mcp_servers.{self.server_name}.enabled=false" in options:
                raise RuntimeError("The pilot server name conflicts with an inherited MCP server")
            settings = {
                "command": sys.executable,
                "args": ["-E", "-B", str(self.server), str(turn_directory.parent)],
                "required": True, "enabled": True, "startup_timeout_sec": 30,
            }
            options.extend(arg for k, v in settings.items()
                           for arg in ("-c", f"mcp_servers.{self.server_name}.{k}={json.dumps(v)}"))
        return [*cmd, "--output-last-message", str(turn_directory / "agent-final.txt"),
                "--ephemeral", *options, "-"]

    def _run_turn(
        self, *, prompt: str, workspace: Path, turn_directory: Path, execution_directory: Path,
        thread_id: None, cancel: Event, on_event: Callable[[dict[str, Any]], None],
    ) -> AgentResult:
        """Keep trial prompts and free-text output independent of the workspace handoff."""
        turn_directory = prepare_answer_handoff(workspace, turn_directory)
        write_json(turn_directory / "runtime-request.json", {
            "schema_version": "scientific_runtime_request.v1",
            "configuration": self.describe(), "resumed_thread_id": thread_id,
        })
        (turn_directory / "prompt.txt").write_text(prompt, "utf-8")
        thread, usage, _ = self._execute(
            execution_directory=execution_directory, turn_directory=turn_directory,
            environment=runtime_environment(None, search_tool={}),
            thread_id=thread_id, cancel=cancel, on_event=on_event,
        )
        return AgentResult(load_text_answer(workspace, turn_directory), thread, usage)

    def trial(self, directory: Path, target: str) -> dict[str, Any]:
        """Run once in a clean working directory. Retain all failed attempts."""
        turn = directory / "turn"
        turn.mkdir()
        started = monotonic()
        deadline = datetime.now(timezone.utc) + timedelta(seconds=self.timeout_seconds)
        prompt = self.question.format(target=target, seconds=self.timeout_seconds, deadline=deadline.isoformat())
        if directory.name == "assisted":
            prompt += self.extra
        result: dict[str, Any] = {"answer": None, "usage": None}
        try:
            with TemporaryDirectory(prefix="chem-pilot-") as scratch:
                response = self._run_turn(
                    prompt=prompt, workspace=directory, turn_directory=turn,
                    execution_directory=Path(scratch),
                    thread_id=None, cancel=Event(), on_event=lambda event: None,
                )
                result.update(status="delivered", answer=response.answer["answer_markdown"],
                              usage=response.usage, thread_id=response.thread_id)
        except AgentStopped as exc:
            result.update(status="timed_out" if exc.status == "timed_out" else "error", error=str(exc))
        except Exception as exc:
            result.update(status="error", error=f"{type(exc).__name__}: {exc}")
        result["seconds"] = round(monotonic() - started, 3)
        write_json(directory / "outcome.json", result)
        return result
