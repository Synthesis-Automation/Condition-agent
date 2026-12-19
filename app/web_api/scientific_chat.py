"""Local browser adapter over the shared scientific conversation service."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path
import secrets
from typing import Any
from urllib.parse import urlsplit

from fastapi import APIRouter, HTTPException, Request
from fastapi.responses import FileResponse, Response
from pydantic import BaseModel, ConfigDict, Field

from chem_coworker.scientific_workspace.runtime.agent_runtime import AgentRuntime, CodexRuntime
from chem_coworker.scientific_workspace.runtime.conversation import ConversationService

from .scientific_models import ModelChoice, discover_models
from .scientific_presentation import present_conversation


class ChatRequest(BaseModel):
    """A scientific question, optionally continuing a saved investigation."""

    model_config = ConfigDict(extra="forbid")
    question: str = Field(min_length=1, max_length=20000)
    conversation_id: str | None = Field(default=None, pattern=r"^[0-9a-f]{32}$")
    model: str | None = Field(default=None, min_length=1, max_length=128)
    reasoning_effort: str | None = Field(default=None, min_length=1, max_length=16)


def _model_options(runtime: AgentRuntime | None) -> dict[str, ModelChoice]:
    """Bound web overrides to one snapshot of the installed Codex model catalog."""
    if not isinstance(runtime, CodexRuntime) or not getattr(runtime, "executable", None):
        return {}
    models, configured = discover_models(runtime.executable)
    preferred = runtime.settings.reasoning_effort
    named = {}
    for model in models:
        levels = model.reasoning_efforts
        effort = preferred
        if preferred and levels and preferred not in levels:
            effort = model.default_reasoning_effort or levels[0]
        named[model.id] = replace(model, default_reasoning_effort=effort)

    # The empty UI selection preserves --agent-model or inherits the CLI configuration.
    # Never pin an inferred model ID in a request that asked for the default.
    current = named.get(runtime.model or configured)
    label = "Server default" if runtime.model else "Codex default"
    if current:
        default = replace(current, id="", label=f"{label} ({current.label})")
    else:
        if runtime.model:
            label = f"{label} ({runtime.model})"
        default = ModelChoice(id="", label=label, reasoning_efforts=(), default_reasoning_effort=preferred)
    return {"": default, **named}


def _turn_runtime(
    runtime: AgentRuntime, options: dict[str, ModelChoice], payload: ChatRequest,
) -> AgentRuntime:
    """Validate both choices before creating or modifying a conversation."""
    if payload.model is None and payload.reasoning_effort is None:
        return runtime
    choice = options.get(payload.model or "")
    if not isinstance(runtime, CodexRuntime) or choice is None:
        raise ValueError("This model is unavailable. Reload the page and choose an available model.")
    if payload.reasoning_effort is not None and payload.reasoning_effort not in choice.reasoning_efforts:
        raise ValueError("Choose a thinking level supported by the selected model.")
    return runtime.for_turn(
        model=payload.model, reasoning_effort=payload.reasoning_effort or choice.default_reasoning_effort,
    )


def create_scientific_router(service: ConversationService) -> APIRouter:
    """Expose an opt-in loopback-only UI; never accept executable paths from the browser."""
    router = APIRouter()
    token = secrets.token_urlsafe(32)
    # Saved-conversation viewers can serve existing answers without an agent.
    options = _model_options(getattr(service, "runtime", None))

    def guard(request: Request, *, mutation: bool = False) -> None:
        hostname = request.url.hostname
        if hostname not in {"127.0.0.1", "localhost", "::1"}:
            raise HTTPException(403, "Scientific chat is only available on loopback")
        origin = request.headers.get("origin")
        if origin:
            parsed = urlsplit(origin)
            if (parsed.scheme, parsed.netloc) != (request.url.scheme, request.url.netloc):
                raise HTTPException(403, "Cross-origin scientific chat requests are not allowed")
        if mutation and not secrets.compare_digest(request.headers.get("x-scientific-token", ""), token):
            raise HTTPException(403, "Reload the scientific chat page to obtain its session token")

    def failure(exc: Exception) -> HTTPException:
        status = 404 if isinstance(exc, FileNotFoundError) else 422 if isinstance(exc, ValueError) else 409
        return HTTPException(status, str(exc))

    @router.get("/scientific", include_in_schema=False)
    def page(request: Request) -> FileResponse:
        guard(request)
        return FileResponse(Path(__file__).with_name("scientific_chat.html"), headers={"Cache-Control": "no-store"})

    @router.get("/scientific/assets/{name}", include_in_schema=False)
    def asset(name: str, request: Request) -> FileResponse:
        guard(request)
        files = {"chat.js": ("scientific_chat.js", "text/javascript"),
                 "chat.css": ("scientific_chat.css", "text/css")}
        if name not in files:
            raise HTTPException(404, "Unknown chat asset")
        filename, media_type = files[name]
        return FileResponse(Path(__file__).with_name(filename), media_type=media_type,
                            headers={"Cache-Control": "no-store"})

    @router.get("/api/v1/scientific/activity")
    def activity(request: Request) -> dict[str, Any]:
        """Expose actual worker-owned activity, even when another chat is selected."""
        guard(request)
        return {"active": service.active_turn()}

    @router.get("/api/v1/scientific/config")
    def configuration(request: Request) -> dict[str, Any]:
        guard(request)
        return {**service.describe(), "model_options": list(options.values()), "token": token}

    @router.get("/api/v1/scientific/conversations")
    def conversations(request: Request) -> list[dict[str, Any]]:
        guard(request)
        return service.list_conversations()

    @router.post("/api/v1/scientific/turns", status_code=202)
    def submit(payload: ChatRequest, request: Request) -> dict[str, str]:
        guard(request, mutation=True)
        try:
            runtime = _turn_runtime(service.runtime, options, payload)
            return service.submit(payload.question, payload.conversation_id, runtime=runtime)
        except (ValueError, FileNotFoundError, RuntimeError) as exc:
            raise failure(exc) from exc

    @router.get("/api/v1/scientific/conversations/{identity}")
    def conversation(identity: str, request: Request) -> dict[str, Any]:
        guard(request)
        try:
            return present_conversation(service.get(identity))
        except (ValueError, FileNotFoundError) as exc:
            raise failure(exc) from exc

    @router.post("/api/v1/scientific/conversations/{identity}/cancel")
    def cancel(identity: str, request: Request) -> dict[str, bool]:
        guard(request, mutation=True)
        try:
            return {"cancellation_requested": service.cancel(identity)}
        except ValueError as exc:
            raise failure(exc) from exc

    @router.get("/api/v1/scientific/conversations/{identity}/turns/{turn_id}/debug-log")
    def debug_log(identity: str, turn_id: str, request: Request) -> Response:
        """Download a snapshot of timestamped progress and errors for one turn."""
        guard(request)
        try:
            return Response(service.debug_log(identity, turn_id), media_type="application/x-ndjson",
                            headers={"Content-Disposition": 'attachment; filename="progress.jsonl"',
                                     "Cache-Control": "no-store"})
        except (ValueError, FileNotFoundError) as exc:
            raise failure(exc) from exc

    @router.get("/api/v1/scientific/conversations/{identity}/artifacts/{reference}")
    def artifact(identity: str, reference: str, request: Request, expanded: bool = False) -> Any:
        guard(request)
        try:
            return service.artifact(identity, reference, expanded=expanded)
        except (ValueError, FileNotFoundError) as exc:
            raise failure(exc) from exc

    return router
