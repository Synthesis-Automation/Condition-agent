"""Optional agent harness adapters; deterministic scientific packages stay model-free."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
from copy import copy
from dataclasses import dataclass, replace
from datetime import datetime, timedelta, timezone
from pathlib import Path
from threading import Event
from time import monotonic
from typing import Any, Callable, Protocol

from ..answers.answer_contracts import ANSWER_SCHEMA
from ..answers.answer_handoff import (
    ANSWER_HANDOFF_SCHEMA,
    ANSWER_HANDOFF_VERSION,
    AnswerSubmissionError,
    answer_handoff_prompt,
    load_answer_handoff,
    prepare_answer_handoff,
)
from ..core.process_utils import hidden_process_options, stop_process_tree
from ..paths import REPOSITORY_ROOT
from .research_profiles import REASONING_EFFORTS, resolve_research_profile
from .runtime_environment import discover_ripgrep, runtime_environment


@dataclass(frozen=True)
class AgentResult:
    """An unreviewed answer from a runtime, never a chemistry validation result."""

    answer: dict[str, Any]
    thread_id: str
    usage: dict[str, Any]


class AgentRuntime(Protocol):
    """Replaceable conversation harness boundary, independent of scientific operations."""

    def describe(self) -> dict[str, Any]:
        """Report configuration and local availability, without exposing credentials."""

    def run(
        self, *, prompt: str, workspace: Path, turn_directory: Path,
        thread_id: str | None, cancel: Event,
        on_event: Callable[[dict[str, Any]], None],
    ) -> AgentResult:
        """Run one complete agent turn with iterative tools and optional conversation memory."""


class AgentStopped(RuntimeError):
    """Cancellation or elapsed wall-clock budget; partial evidence remains on disk."""

    def __init__(self, status: str) -> None:
        super().__init__(status)
        self.status = status


def find_codex(executable: str | None = None) -> tuple[str, str]:
    """Find a modern CLI, including an IDE-bundled binary when PATH is obsolete."""
    selected = executable or os.environ.get("SCIENTIFIC_CODEX_PATH")
    candidates = [selected] if selected else [shutil.which("codex.exe"), shutil.which("codex")]
    if not selected:
        candidates.extend(str(path) for path in sorted(
            (Path.home() / ".vscode" / "extensions").glob("openai.chatgpt-*/bin/*/codex.exe"),
            key=lambda path: path.stat().st_mtime, reverse=True,
        ))
    for candidate in dict.fromkeys(item for item in candidates if item):
        # Never launch a PowerShell/batch shim through a shell. Native binaries or
        # POSIX executable scripts are supported; prompts only travel over stdin.
        if Path(candidate).suffix.lower() in {".cmd", ".bat", ".ps1"}:
            continue
        try:
            help_result = subprocess.run(
                [candidate, "exec", "--help"], capture_output=True, text=True,
                encoding="utf-8", errors="replace", timeout=10, **hidden_process_options(),
            )
            if help_result.returncode or not all(
                flag in help_result.stdout for flag in ("--output-schema", "resume", "--json")
            ):
                continue
            version = subprocess.run(
                [candidate, "--version"], capture_output=True, text=True,
                encoding="utf-8", errors="replace", timeout=10, check=True,
                **hidden_process_options(),
            ).stdout.strip()
            return str(Path(candidate).resolve()), version
        except (OSError, subprocess.SubprocessError):
            continue
    raise RuntimeError(
        "A current native Codex CLI with exec, resume and --output-schema is required. "
        "Install/update Codex, run codex login, or set SCIENTIFIC_CODEX_PATH to its executable."
    )


def _runtime_error_message(value: Any) -> str:
    """Extract a bounded message from CLI errors, including encoded provider JSON."""
    for _ in range(6):
        if isinstance(value, dict):
            value = value.get("error") or value.get("message")
        elif isinstance(value, str):
            try:
                decoded = json.loads(value)
            except json.JSONDecodeError:
                return value.strip()[:2000]
            if not isinstance(decoded, dict):
                return value.strip()[:2000]
            value = decoded
        else:
            return ""
    return value.strip()[:2000] if isinstance(value, str) else ""


def _execution_setup_error(item: dict[str, Any]) -> str:
    """Recognize an execution setup failure from tool output, never agent prose."""
    if item.get("status") != "failed":
        return ""
    if item.get("type") == "command_execution":
        detail = item.get("aggregated_output", "")
    elif item.get("type") == "mcp_tool_call":
        detail = _runtime_error_message(item.get("error"))
    else:
        return ""
    if isinstance(detail, str) and "helper_unknown_error: setup refresh had errors" in detail:
        return detail.strip()[:2000]
    return ""


class CodexRuntime:
    """Use Codex's tool loop and saved thread, rather than implement an LLM planner."""

    def __init__(
        self, *, executable: str | None = None, model: str | None = None,
        profile: str = "inherit", reasoning_effort: str | None = None,
        web_search: str | None = None, timeout_seconds: float | None = None,
    ) -> None:
        self.settings = resolve_research_profile(
            profile, reasoning_effort=reasoning_effort,
            web_search=web_search, timeout_seconds=timeout_seconds,
        )
        if model is not None and (not isinstance(model, str) or not model.strip()):
            raise ValueError("model must be a nonempty identifier or None to inherit")
        self.executable, self.version = find_codex(executable)
        self.search_tool = discover_ripgrep(runtime_executable=self.executable)
        self.model = model
        self.timeout_seconds = self.settings.timeout_seconds

    def for_turn(self, *, model: str | None, reasoning_effort: str | None) -> CodexRuntime:
        """Apply validated model choices to a single turn, retaining all other launch settings."""
        selected = copy(self)
        if model is not None:
            if not model.strip():
                raise ValueError("A model identifier is required")
            selected.model = model
        if reasoning_effort is not None and reasoning_effort != self.settings.reasoning_effort:
            if reasoning_effort not in REASONING_EFFORTS:
                raise ValueError("Unrecognized thinking level")
            selected.settings = replace(
                self.settings, reasoning_effort=reasoning_effort, reasoning_source="override",
            )
        return selected

    def describe(self) -> dict[str, Any]:
        """Local discovery does not assert provider authentication or model availability."""
        model = getattr(self, "model", None)
        settings = getattr(self, "settings", None)
        if settings is None:
            settings = resolve_research_profile(timeout_seconds=self.timeout_seconds)
        return {
            "runtime": "codex_exec", "version": getattr(self, "version", "unreported"),
            "executable": getattr(self, "executable", None),
            "model": model or "Codex configuration default",
            "sandbox": "workspace-write", "timeout_seconds": self.timeout_seconds,
            "authentication": "existing Codex login; checked when a turn runs",
            "research_settings": settings.to_dict(),
            "model_request": {"value": model, "source": "override" if model else "inherited"},
            "effective_configuration_status": "unconfirmed",
            "capabilities": {"web_search": "not_checked", "code_execution": "not_checked"},
            "local_tools": {"rg": getattr(self, "search_tool", {"status": "not_checked"})},
            "answer_transport": {"schema_version": ANSWER_HANDOFF_VERSION, "answer_file": "answer-draft.json"},
            "limitations": [
                "Requested settings do not establish provider support or successful tool access.",
                "The effective model and reasoning effort are not resolved by this adapter.",
                "Disabling the web_search tool is not a network-isolation policy for shell or MCP tools.",
            ],
        }

    def _execution_command(self, workspace: Path, thread_id: str | None) -> list[str]:
        """Build the sandboxed CLI invocation with this runtime's research settings."""
        command = [
            self.executable, "exec", "--sandbox", "workspace-write",
            "-c", 'approval_policy="never"', "--cd", str(workspace),
        ]
        if thread_id:
            command.extend(["resume", thread_id])
        settings = getattr(self, "settings", None)
        if settings is not None:
            for key, value in (("model_reasoning_effort", settings.reasoning_effort),
                               ("web_search", settings.web_search)):
                if value is not None:
                    # This is a direct argv item, not shell-escaped command text.
                    command.extend(["-c", f"{key}={json.dumps(value)}"])
        command.extend(["--json", "--skip-git-repo-check"])
        if self.model:
            command.extend(["--model", self.model])
        return command

    def command(self, workspace: Path, turn_directory: Path, thread_id: str | None) -> list[str]:
        """Use the structured answer handoff on both fresh and resumed threads."""
        return [
            *self._execution_command(workspace, thread_id),
            "--output-schema", str(turn_directory / "answer-handoff-schema.json"),
            "--output-last-message", str(turn_directory / "agent-final.json"), "-",
        ]

    def run(
        self, *, prompt: str, workspace: Path, turn_directory: Path,
        thread_id: str | None, cancel: Event,
        on_event: Callable[[dict[str, Any]], None],
    ) -> AgentResult:
        """Run one workspace turn and read its structured answer after a successful exit."""
        turn_directory = prepare_answer_handoff(workspace, turn_directory)
        (turn_directory / "answer-schema.json").write_text(json.dumps(ANSWER_SCHEMA), "utf-8")
        (turn_directory / "answer-handoff-schema.json").write_text(json.dumps(ANSWER_HANDOFF_SCHEMA), "utf-8")
        (turn_directory / "runtime-request.json").write_text(json.dumps({
            "schema_version": "scientific_runtime_request.v1",
            "configuration": self.describe(), "resumed_thread_id": thread_id,
        }, indent=2), "utf-8")
        prompt_path = turn_directory / "prompt.txt"
        deadline = datetime.now(timezone.utc) + timedelta(seconds=self.timeout_seconds)
        reserve = min(120, self.timeout_seconds * 0.2)
        budget_notice = (
            f"\n\nExecution deadline: {deadline.isoformat()} (UTC). "
            f"Reserve the last {reserve:g} seconds for finalization. "
            "Stop new research in that period and deliver the supported findings with remaining gaps explicit. "
            "Save and validate the draft before the deadline, then emit the final handoff receipt immediately. "
            "Printing the receipt from a shell is not the final assistant response."
        )
        prompt_path.write_text(answer_handoff_prompt(prompt, turn_directory) + budget_notice, "utf-8")
        runtime_thread, usage, execution_setup_error = self._execute(
            execution_directory=workspace, turn_directory=turn_directory,
            environment=runtime_environment(REPOSITORY_ROOT, search_tool=getattr(self, "search_tool", {})),
            thread_id=thread_id, cancel=cancel, on_event=on_event,
        )
        try:
            answer = load_answer_handoff(workspace, turn_directory, thread_id=runtime_thread, usage=usage)
        except AnswerSubmissionError as exc:
            if (execution_setup_error and exc.payload.get("issue") == "FileNotFoundError"
                    and not (turn_directory / "answer-draft.json").exists()):
                raise RuntimeError(
                    "Local execution failed during Windows sandbox setup; no answer was submitted. "
                    "Answer correction cannot repair this runtime failure. "
                    f"{execution_setup_error} "
                    "Inspect the Codex .sandbox logs for the underlying setup error, "
                    "restore local execution, then retry the investigation."
                ) from exc
            raise
        return AgentResult(answer, runtime_thread, usage)

    def _execute(
        self, *, execution_directory: Path, turn_directory: Path, environment: dict[str, str],
        thread_id: str | None, cancel: Event, on_event: Callable[[dict[str, Any]], None],
    ) -> tuple[str, dict[str, Any], str]:
        """Run a prepared CLI request, enforce its deadline and record process observations."""
        prompt_path = turn_directory / "prompt.txt"
        output_path = turn_directory / "runtime.jsonl"
        stderr_path = turn_directory / "runtime.stderr.txt"
        started = monotonic()
        last_heartbeat = started
        completed = False
        failed = False
        usage: dict[str, Any] = {}
        runtime_thread = thread_id
        pending = ""
        observed_items: dict[str, dict[str, Any]] = {}
        failure_detail = ""
        event_error = ""
        item_error = ""
        execution_setup_error = ""
        process_options = hidden_process_options()
        if os.name != "nt":
            process_options["start_new_session"] = True
        with prompt_path.open("rb") as source, output_path.open("wb") as output, \
                stderr_path.open("wb") as errors, output_path.open("r", encoding="utf-8", errors="replace") as reader:
            process = subprocess.Popen(
                self.command(execution_directory, turn_directory, thread_id), cwd=execution_directory,
                stdin=source, stdout=output, stderr=errors, env=environment,
                **process_options,
            )
            try:
                while True:
                    exit_code = process.poll()
                    if cancel.is_set():
                        raise AgentStopped("cancelled")
                    if monotonic() - started >= self.timeout_seconds:
                        raise AgentStopped("timed_out")
                    pending += reader.read()
                    lines = pending.split("\n")
                    pending = lines.pop()
                    if exit_code is not None and pending:
                        lines.append(pending)
                        pending = ""
                    for line in lines:
                        try:
                            event = json.loads(line)
                        except json.JSONDecodeError:
                            continue
                        if not isinstance(event, dict):
                            continue
                        item = event.get("item")
                        if event.get("type") == "item.completed" and isinstance(item, dict):
                            setup_error = _execution_setup_error(item)
                            if setup_error:
                                execution_setup_error = setup_error
                            elif (
                                item.get("type") == "command_execution"
                                and item.get("exit_code") == 0
                                and item.get("status") == "completed"
                            ):
                                execution_setup_error = ""
                        if event.get("type") in {"item.started", "item.updated", "item.completed"} and isinstance(item, dict):
                            identity = item.get("id")
                            if isinstance(identity, str):
                                observed_items[identity] = {
                                    **observed_items.get(identity, {}), **item,
                                    "last_event_type": event["type"],
                                }
                            if item.get("type") == "error":
                                item_error = _runtime_error_message(item) or item_error
                        on_event(event)
                        if event.get("type") == "thread.started":
                            runtime_thread = event.get("thread_id")
                        elif event.get("type") == "turn.completed":
                            completed = True
                            usage = event.get("usage", {})
                        elif event.get("type") == "turn.failed":
                            failed = True
                            failure_detail = _runtime_error_message(event) or failure_detail
                        elif event.get("type") == "error":
                            event_error = _runtime_error_message(event) or event_error
                    if exit_code is not None:
                        break
                    if monotonic() - last_heartbeat >= 1:
                        # An internal polling signal, not an invented agent update.
                        # Consumers can observe scientific artifacts created by
                        # a still-running shell command without waiting for exit.
                        on_event({"type": "runtime.heartbeat"})
                        last_heartbeat = monotonic()
                    cancel.wait(0.1)
            finally:
                stop_process_tree(process)
                counts = {}
                for kind in ("web_search", "command_execution", "mcp_tool_call"):
                    items = [item for item in observed_items.values() if item.get("type") == kind]
                    counts[kind] = {
                        "observed": len(items),
                        "completed_events": sum(item["last_event_type"] == "item.completed" for item in items),
                        "reported_failed": sum(item.get("status") == "failed" for item in items),
                    }
                (turn_directory / "runtime-observations.json").write_text(json.dumps({
                    "schema_version": "scientific_runtime_observations.v1",
                    "thread_id": runtime_thread,
                    "elapsed_seconds": round(monotonic() - started, 3),
                    "process_exit_code": process.returncode,
                    "turn_completed_event": completed, "turn_failed_event": failed,
                    "runtime_error": failure_detail or event_error or (
                        item_error if process.returncode or not completed else None
                    ),
                    "execution_setup_error": execution_setup_error or None,
                    "tool_events": counts,
                    "limitations": [
                        "Counts reflect unique tool item IDs in observed JSONL events, not successful scientific checks.",
                        "A completed event does not establish successful access or the correctness of its result.",
                        "Missing events do not establish that a capability was unavailable.",
                        "Effective model, reasoning effort, and search mode are not inferred from these counts.",
                    ],
                }, indent=2), "utf-8")
        if process.returncode or failed or not completed or not runtime_thread:
            detail = failure_detail or event_error or item_error or stderr_path.read_text(
                "utf-8", errors="replace",
            )[-2000:].strip()
            message = f"Codex turn did not complete (exit {process.returncode})."
            if detail:
                message += f" {detail}"
            if "model" in detail.lower() and "not supported" in detail.lower():
                message += (
                    " Choose another model in the scientific chat top bar and resend your question."
                    " For a different server default, use --agent-model MODEL_ID or select"
                    " a compatible CLI with --codex PATH."
                )
            raise RuntimeError(message)
        return runtime_thread, usage, execution_setup_error
