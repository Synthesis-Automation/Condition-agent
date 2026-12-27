"""Loopback-only web adapter for observation searches and optional agent turns."""

from __future__ import annotations

import asyncio
from concurrent.futures import ThreadPoolExecutor
from contextlib import asynccontextmanager
from pathlib import Path
import secrets
import sqlite3
from typing import Any, AsyncIterator, Callable, Literal
from urllib.parse import urlsplit

from fastapi import FastAPI, HTTPException, Request
from fastapi.responses import FileResponse, JSONResponse, Response
from markdown_it import MarkdownIt
from pydantic import BaseModel, ConfigDict, Field

from .. import Database
from .agent import Agent, Turn
from .draw import draw, product, target
from .evidence import verify_sources
from .jobs import Jobs
from .reagents import reagent_router
from .routes import diagrams
from .search import (
    Search,
    choose_path,
    citations,
    clear_cache,
    coverage,
    examples,
    has_active_citations,
    library_paths,
    matching_refs,
    product_examples,
    python_query,
    record,
    search,
)

HERE = Path(__file__).resolve().parent
RUNS = HERE.parent / "data" / "web" / "runs"
ASSETS = {
    "index.html": "text/html",
    "app.js": "text/javascript",
    "evidence.js": "text/javascript",
    "reagents.js": "text/javascript",
    "neighbors.js": "text/javascript",
    "hte.js": "text/javascript",
    "reagents.css": "text/css",
    "review.js": "text/javascript",
    "review.css": "text/css",
    "routes.js": "text/javascript",
    "ui.js": "text/javascript",
    "style.css": "text/css",
}
HEADERS = {
    "Content-Security-Policy": (
        "default-src 'none'; script-src 'self'; style-src 'self'; img-src 'self' data:; "
        "connect-src 'self'; base-uri 'none'; form-action 'none'; frame-ancestors 'none'"
    ),
    "Cache-Control": "no-store",
    "Referrer-Policy": "no-referrer",
    "X-Content-Type-Options": "nosniff",
}


class _Body(BaseModel):
    model_config = ConfigDict(extra="forbid")


class _Target(_Body):
    smiles: str = Field(min_length=1, max_length=12000)


class _Refs(_Body):
    refs: list[str] = Field(min_length=1, max_length=20)
    site: str | None = Field(default=None, min_length=1, max_length=12000)
    library: Literal["expanded", "patents"] | None = None
    sha256: str | None = Field(default=None, max_length=64)


class _Text(_Body):
    text: str = Field(max_length=150000)


class _Plans(_Text):
    product: str = Field(min_length=1, max_length=12000)
    pasted: bool = Field(default=False, strict=True)


def _library_info() -> dict:
    info = {}
    for name, path in library_paths().items():
        if not path.is_file():
            continue
        try:
            with Database(path) as db:
                info[name] = {
                    "rows": int(db.metadata["rows"]),
                    "sha256": db.metadata["sample_sha256"],
                }
        except (OSError, sqlite3.Error, ValueError, KeyError, RuntimeError):
            # An optional snapshot cannot prevent a valid primary from opening.
            continue
    return info


def _illustrated(item: dict[str, Any]) -> dict[str, Any]:
    try:
        svg = draw(item["smiles"], item.get("bonds", ()))
    except (ValueError, RuntimeError):
        # Source observations can have unresolved structures. Preserve their citation.
        svg = ""
    return {**item, "svg": svg}


def _lookup(
    db: Database, ref: str, site: str | None = None, review_home: Path | None = None
) -> dict[str, Any]:
    if not ref.strip() or len(ref) > 512:
        raise ValueError("Provide a short reference or a full observation ID.")
    try:
        return record(db, ref.strip(), site, review_home=review_home)
    except KeyError as exc:
        raise HTTPException(404, "Citation not found in this snapshot.") from exc


def create_app(
    path: Path | None = None,
    *,
    enable_agent: bool = True,
    agent_factory: Callable[[Path], Agent] = Agent,
    runs: Path = RUNS,
    review_home: Path | None = None,
) -> FastAPI:
    """Open one read-only database on its owning thread for this local session."""
    token = secrets.token_urlsafe(32)
    dataset = path or choose_path()
    jobs: Jobs | None = None
    state: dict[str, Any] = {}
    markdown = (
        MarkdownIt("commonmark", {"html": False})
        .disable(["link", "image", "autolink"])
        .enable("table")
    )

    @asynccontextmanager
    async def lifespan(app: FastAPI) -> AsyncIterator[None]:
        nonlocal jobs
        with ThreadPoolExecutor(
            max_workers=1, thread_name_prefix="pilot-database"
        ) as executor:
            loop = asyncio.get_running_loop()
            app.state.executor = executor
            if not dataset.is_file():
                raise RuntimeError(
                    "Pilot database missing. See precedent_poc/README.md or use --database."
                )
            db = app.state.db = await loop.run_in_executor(executor, Database, dataset)
            try:
                meta = db.metadata
                literature = await loop.run_in_executor(
                    executor,
                    lambda: db._count_observations(source="literature_reaction_dataset"),
                )
                state.update(
                    token=token,
                    libraries=await asyncio.to_thread(_library_info),
                    products=product_examples(),
                    site_evidence=True,
                    dataset=dict(
                        reagent_scope="full" if dataset.resolve() == (HERE.parent / "data/full/precedents.sqlite").resolve() else "",
                        rows=int(meta["rows"]),
                        literature=literature == int(meta["rows"]),
                        sha256=meta["sample_sha256"],
                        rdkit=meta["rdkit"],
                        schema=meta["schema"],
                    ),
                    examples=await loop.run_in_executor(executor, examples),
                    agent=False,
                    models=[],
                    reason="This server started with --no-agent.",
                )
                if enable_agent:
                    try:
                        agent = await asyncio.to_thread(
                            agent_factory, dataset.resolve()
                        )
                    except (RuntimeError, OSError, ValueError) as exc:
                        state["reason"] = str(exc)
                    else:
                        jobs = Jobs(agent, runs)
                        state.update(agent=True, models=agent.models, reason="")
                yield
            finally:
                if jobs:
                    await asyncio.to_thread(jobs.close)
                    jobs = None
                await loop.run_in_executor(executor, clear_cache)
                await loop.run_in_executor(executor, db.close)

    app = FastAPI(lifespan=lifespan, docs_url=None, redoc_url=None, openapi_url=None)
    app.include_router(reagent_router(review_home))

    @app.middleware("http")
    async def local_only(request: Request, call_next: Callable) -> Response:
        origin = request.headers.get("origin")
        try:
            url = request.url
            local = url.hostname in {"127.0.0.1", "localhost", "::1"}
            if origin:
                browser = urlsplit(origin)
                local &= (browser.scheme, browser.netloc) == (url.scheme, url.netloc)
        except ValueError:
            local = False
        landing = request.method == "GET" and request.url.path == "/"
        if not local or (
            not landing and request.headers.get("sec-fetch-site") == "cross-site"
        ):
            return JSONResponse({"detail": "Open the pilot on localhost."}, 403)
        if request.method != "GET" or request.url.path.startswith("/api/turn/"):
            if not secrets.compare_digest(
                request.headers.get("x-pilot-token", "").encode(), token.encode()
            ):
                return JSONResponse(
                    {"detail": "Reload the workspace to reconnect."}, 403
                )
        response = await call_next(request)
        response.headers.update(HEADERS)
        return response

    @app.exception_handler(ValueError)
    async def invalid(_: Request, exc: ValueError) -> JSONResponse:
        return JSONResponse({"detail": str(exc)[:600] or "Invalid search."}, 422)

    async def read(fn: Callable, *args: Any) -> Any:
        return await asyncio.get_running_loop().run_in_executor(
            app.state.executor, fn, app.state.db, *args
        )

    @app.get("/")
    def page() -> FileResponse:
        return FileResponse(HERE / "index.html", media_type="text/html")

    @app.get("/assets/{name}")
    def asset(name: str) -> FileResponse:
        if name not in ASSETS:
            raise HTTPException(404)
        return FileResponse(HERE / name, media_type=ASSETS[name])

    @app.get("/api/workspace")
    def workspace() -> dict:
        return state

    @app.post("/api/target")
    async def analyze(payload: _Target) -> dict:
        data = await asyncio.to_thread(target, payload.smiles)
        refs = await read(matching_refs, payload.smiles)
        return {**data, "matches": refs}

    def named(name: str, checksum: str | None, fn: Callable) -> Any:
        if not checksum or state["libraries"].get(name, {}).get("sha256") != checksum:
            raise ValueError("This library is unavailable or its snapshot changed.")
        with Database(library_paths()[name]) as db:
            if db.metadata["sample_sha256"] != checksum:
                raise ValueError("This library changed. Restart the workspace.")
            return fn(db)

    @app.post("/api/product")
    def analyze_product(payload: _Target) -> dict:
        data = product(payload.smiles)

        def hits(db: Database) -> dict:
            rows = db.reactions(product=data["smiles"])
            return {"count": len(rows), "refs": [row.ref for row in rows[:5]]}

        with Database(dataset) as db:
            matches = {"active": hits(db)}
        for name, info in state["libraries"].items():
            if info["sha256"] != state["dataset"]["sha256"]:
                matches[name] = named(name, info["sha256"], hits)
        return {**data, "products": matches}

    @app.post("/api/routes")
    def check_routes(payload: _Plans) -> dict:
        return {"routes": diagrams(payload.product, payload.text, pasted=payload.pasted)}

    @app.post("/api/search")
    async def search_rows(payload: Search) -> dict:
        result = await read(search, payload)
        rows = await asyncio.to_thread(
            lambda: [_illustrated(r) for r in result["rows"]]
        )
        return {
            "total": result["total"],
            "rows": rows,
            "python": python_query(dataset, payload),
        }

    @app.post("/api/coverage")
    async def audit(payload: Search) -> dict[str, int]:
        return await read(coverage, payload)

    @app.post("/api/evidence")
    async def evidence(payload: _Refs) -> list:
        if payload.site and len(payload.refs) != 1:
            raise ValueError("Inspect one observation at a time for a site query.")

        def lookup(db: Database) -> list:
            return [_lookup(db, ref, payload.site, review_home) for ref in payload.refs]

        if payload.library:
            records = await asyncio.to_thread(named, payload.library, payload.sha256, lookup)
        else:
            records = await read(lookup)
        return await asyncio.to_thread(lambda: [_illustrated(r) for r in records])

    async def resolve_citations(text: str) -> dict:
        # A cold site query can occupy the active database thread for several
        # seconds. Product-only replies and named sources need no work there.
        if not has_active_citations(text):
            return {"sources": {}, "unresolved": 0}
        return await read(citations, text)

    @app.post("/api/format")
    async def formatted(payload: _Text) -> dict:
        # Never pass stored HTML, remote images or model-provided URLs to the browser.
        html = await asyncio.to_thread(markdown.render, payload.text)
        return {"html": html, **await resolve_citations(payload.text)}

    @app.post("/api/turn", status_code=202)
    async def start_turn(payload: Turn) -> dict:
        if not jobs:
            raise HTTPException(503, state["reason"])
        for name, checksum in payload.libraries.items():
            if state["libraries"].get(name, {}).get("sha256") != checksum:
                raise ValueError("Library unavailable or changed. Reload the workspace.")
        if payload.pins:
            await read(lambda db: [_lookup(db, ref, review_home=review_home) for ref in payload.pins])
        if payload.evidence:
            await read(verify_sources, payload.evidence)
        try:
            return {"job": jobs.start(payload)}
        except RuntimeError as exc:
            raise HTTPException(409, str(exc)) from exc

    @app.api_route("/api/turn/{key}", methods=["GET", "DELETE"])
    async def poll(key: str, request: Request) -> dict:
        if jobs:
            try:
                result = jobs.view(key, stop=request.method == "DELETE")
            except KeyError:
                pass
            else:
                if result["status"] == "complete":
                    result.update(await resolve_citations(result["answer"]))
                return result
        raise HTTPException(
            404, "This turn is no longer available. Check the local run folder."
        )

    return app
