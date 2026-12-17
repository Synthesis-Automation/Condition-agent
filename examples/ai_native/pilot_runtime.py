"""Shared isolated working directories and optional single-server agent comparisons."""

from __future__ import annotations

from datetime import datetime, timedelta, timezone
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from threading import Event
from time import monotonic
from typing import Any

from chem_coworker.scientific_workspace.runtime.agent_runtime import (
    AgentStopped, CodexRuntime, WorkspaceMode,
)


def write_json(path: Path, data: Any) -> None:
    """Never overwrite a prior result."""
    with path.open("x", encoding="utf-8") as handle:
        json.dump(data, handle, indent=2, ensure_ascii=False)


class MatchedPilotRuntime(CodexRuntime):
    """Reuse the recorded free-text runtime, keeping Python available in both arms."""

    arms: tuple[str, ...]
    server: Path
    server_name: str
    question: str
    extra: str

    def command(self, workspace: Path, turn_directory: Path, thread_id: str | None,
                mode: str | WorkspaceMode = WorkspaceMode.TOOLS) -> list[str]:
        """Disable inherited servers. Only the assisted trial receives the search."""
        if thread_id or mode != WorkspaceMode.TOOLS or turn_directory.parent.name not in self.arms:
            raise ValueError("This pilot requires a new free-text tools-only turn")
        cmd = super().command(workspace, turn_directory, None, mode)
        options = self.without_inherited_servers(workspace, [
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
        return [*cmd[:-1], "--ephemeral", *options, "-"]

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
                    execution_directory=Path(scratch), mode=WorkspaceMode.TOOLS,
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
