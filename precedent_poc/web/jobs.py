"""Bounded local Codex jobs. Only a deliberate user submission starts a turn."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from threading import Event, Lock
from typing import Any
from uuid import uuid4

from .agent import Agent, Turn, TurnResult


@dataclass
class _Job:
    token: str = field(default_factory=lambda: uuid4().hex)
    cancel: Event = field(default_factory=Event)
    status: str = "running"
    progress: str = "Starting Codex…"
    result: TurnResult | None = None


class Jobs:
    """One active turn per local server. Polling never launches a turn."""

    def __init__(self, agent: Agent, folder: Path) -> None:
        self.agent = agent
        self.folder = folder
        self._pool = ThreadPoolExecutor(max_workers=1, thread_name_prefix="pilot-agent")
        self._lock = Lock()
        self._jobs: dict[str, _Job] = {}

    def start(self, payload: Turn) -> str:
        """Validate before accepting a new turn or creating a local folder."""
        self.agent.validate(payload)
        with self._lock:
            if any(j.status == "running" for j in self._jobs.values()):
                raise RuntimeError(
                    "An investigation is running. Stop it or wait for it to finish."
                )
            job = _Job()
            if len(self._jobs) >= 32:
                self._jobs.pop(next(iter(self._jobs)))
            self._jobs[job.token] = job
            self._pool.submit(self._run, job, payload)
            return job.token

    def _run(self, job: _Job, payload: Turn) -> None:
        def update(message: str) -> None:
            with self._lock:
                if not job.cancel.is_set():
                    job.progress = message[:250]

        status, message, result = "complete", "", None
        try:
            directory = self.folder / job.token
            directory.mkdir(parents=True, exist_ok=False)
            result = self.agent.run(payload, directory, job.cancel, update)
            if not result.answer.strip():
                raise RuntimeError("Codex returned an empty answer.")
        except Exception as exc:
            status = "failed"
            message = str(exc)[:700] or "Codex could not finish this turn."
        with self._lock:
            if job.cancel.is_set():
                status, message = "cancelled", "Investigation stopped."
            job.status, job.progress = status, message
            job.result = result if status == "complete" else None

    def view(self, token: str, *, stop: bool = False) -> dict[str, Any]:
        """Get a snapshot of a turn, optionally signalling the sandbox to stop."""
        with self._lock:
            job = self._jobs[token]
            if stop and job.status == "running":
                job.cancel.set()
                job.progress = "Stopping…"
            result = job.result
            data = dict(
                status=job.status,
                progress=job.progress,
                answer=result.answer if result else "",
            )
            if result:
                data.update(additions=result.additions, warning=result.warning)
            return data

    def close(self) -> None:
        """Cancel the local worker before shutting down its executor."""
        with self._lock:
            for job in self._jobs.values():
                job.cancel.set()
        self._pool.shutdown(wait=True, cancel_futures=True)
