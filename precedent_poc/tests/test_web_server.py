"""Loopback API and job lifecycle checks on a synthetic sample without Codex."""

import ast
from collections.abc import Callable, Iterator
from pathlib import Path
from threading import Event
from time import monotonic, sleep

from fastapi.testclient import TestClient
import pytest

from precedent_poc.tests.test_web_search import _AMINE, _snapshot
from precedent_poc.web.agent import Turn, TurnResult
from precedent_poc.web import server
from precedent_poc.web.server import create_app

_LOCAL = "http://127.0.0.1:8017"
_QUESTION = {
    "question": "Compare the examples",
    "model": "offline",
    "reasoning_effort": "low",
}


class _OfflineAgent:
    """Signal progress manually and optionally hold the worker until cancellation."""

    def __init__(self) -> None:
        self.models = [
            {
                "id": "offline",
                "label": "Offline",
                "reasoning_efforts": ["low"],
                "default_reasoning_effort": "low",
            }
        ]
        self.calls: list[tuple[Turn, Path]] = []
        self.started = Event()
        self.stopped = Event()
        self.wait_for_cancel = False
        self.answer = "Answer"
        self.error = ""

    def validate(self, payload: Turn) -> None:
        if payload.model != "offline" or payload.reasoning_effort != "low":
            raise ValueError("Unsupported model selection")

    def run(
        self,
        payload: Turn,
        directory: Path,
        cancel: Event,
        progress: Callable[[str], None],
    ) -> TurnResult:
        self.calls.append((payload, directory))
        progress("Inspecting observations")
        self.started.set()
        if self.wait_for_cancel:
            if not cancel.wait(5):
                raise TimeoutError("Missing cancellation signal")
            self.stopped.set()
            return TurnResult("Late answer")
        if self.error:
            raise RuntimeError(self.error)
        return TurnResult(self.answer)


@pytest.fixture(scope="module")
def snapshot(tmp_path_factory: pytest.TempPathFactory) -> Path:
    return _snapshot(
        tmp_path_factory.mktemp("web-api"),
        [
            ("one", _AMINE, 1),
            ("pooled", _AMINE, 3),
            ("invalid", "CC>>C1", None),
        ],
    )


@pytest.fixture
def agent() -> _OfflineAgent:
    return _OfflineAgent()


@pytest.fixture
def client(
    snapshot: Path, tmp_path: Path, agent: _OfflineAgent
) -> Iterator[TestClient]:
    def factory(path: Path) -> _OfflineAgent:
        assert path == snapshot.resolve()
        return agent

    app = create_app(snapshot, agent_factory=factory, runs=tmp_path)
    with TestClient(app, base_url=_LOCAL) as browser:
        info = browser.get("/api/workspace").json()
        assert info["agent"] and info["models"] == agent.models
        browser.headers["x-pilot-token"] = info["token"]
        yield browser


def test_archived_products_preserve_structure_and_stereo(client: TestClient) -> None:
    examples = client.get("/api/workspace").json()["products"]
    catalog = {e["id"]: e["smiles"] for e in examples}
    assert len(catalog) == len(examples) == 27
    assert catalog["W04"] == "CC1CC(=O)c2ncnc(N3CCN(C(=O)OC(C)(C)C)CC3)c21"
    assert "@" in catalog["W15"]
    for smiles in catalog.values():
        result = client.post("/api/product", json={"smiles": smiles})
        assert result.status_code == 200 and result.json()["smiles"] == smiles


def test_product_lookup_pins_the_correct_library(
    snapshot: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, agent: _OfflineAgent,
) -> None:
    companion = _snapshot(tmp_path, [("patent", _AMINE, 1)])
    paths = {"expanded": snapshot, "patents": companion}
    monkeypatch.setattr(server, "library_paths", lambda: paths)
    app = create_app(snapshot, agent_factory=lambda _: agent, runs=tmp_path)
    with TestClient(app, base_url=_LOCAL) as client:
        info = client.get("/api/workspace").json()
        client.headers["x-pilot-token"] = info["token"]
        keys = {k: v["sha256"] for k, v in info["libraries"].items()}
        assert keys["expanded"] == info["dataset"]["sha256"] != keys["patents"]
        product = _AMINE.split(">>")[1]
        result = client.post("/api/product", json={"smiles": product}).json()
        assert result["svg"].startswith("<svg")
        hits = result["products"]
        assert set(hits) == {"active", "patents"}
        assert hits["active"]["count"] == 2 and hits["patents"]["count"] == 1
        ref = hits["patents"]["refs"][0]
        payload = {"library": "patents", "refs": [ref], "sha256": keys["patents"]}
        assert client.post("/api/evidence", json=payload).json()[0]["id"] == "patent"
        for bad in ({"library": "../other"}, {"sha256": keys["expanded"]}, {"sha256": None}):
            assert client.post("/api/evidence", json={**payload, **bad}).status_code == 422
        active = hits["active"]["refs"][0]
        # No need to queue behind a cold C35 site search for named citations.
        monkeypatch.setattr(server, "citations", lambda *_: pytest.fail("active lookup"))
        cited = client.post("/api/format", json={"text": f"expanded:{active} patents:{ref}"})
        assert not cited.json()["sources"] and not cited.json()["unresolved"]
        stale = {**keys, "patents": keys["expanded"]}
        assert client.post("/api/turn", json={**_QUESTION, "libraries": stale}).status_code == 422
        assert not agent.calls
        url = _submit(client, product=product, libraries=keys, live_literature=True)
        assert _finish(client, url)["status"] == "complete"
        assert agent.calls[0][0].libraries == keys


@pytest.mark.parametrize("smiles", ["", "C1", "*", "C.O", "CCO ethanol", "CO>>C", "COСCl"])
def test_product_requires_one_concrete_structure(client: TestClient, smiles: str) -> None:
    assert client.post("/api/product", json={"smiles": smiles}).status_code == 422


def test_check_routes_independently(client: TestClient) -> None:
    text = (
        "Some context C>>N\n## Linked\n```route\nCCO>>CC=O | first\n"
        "CC=O>>CC(=O)O | next\n```\n## Broken\n```route\nCOСCl>>CC(=O)O\n```"
    )
    response = client.post("/api/routes", json={"product": "CC(=O)O", "text": text})
    linked, broken = response.json()["routes"]
    assert linked["title"] == "Linked" and len(linked["steps"]) == 2
    assert linked["report"]["target_match"] == "exact"
    assert linked["steps"][1]["depends_on"] == [1]
    assert linked["steps"][1]["conditions"] == "next"
    assert all(step["svg"] for step in linked["steps"])
    assert broken["report"]["status"] == "invalid" and not broken["steps"][0]["svg"]


def test_pasted_route_keeps_bad_steps_and_checks_stereo(client: TestClient) -> None:
    text = (
        "## Trial\n1. CCO>>CC=O | first\n2. malformed\n3. C>>CO\nRisk: check\n"
        "## Enantiomer\nFC(Cl)Br>>F[C@@H](Cl)Br | proposal"
    )
    payload = {"product": "F[C@H](Cl)Br", "text": text, "pasted": True}
    trial, stereo = client.post("/api/routes", json=payload).json()["routes"]
    assert len(trial["steps"]) == 3 and trial["report"]["status"] == "invalid"
    assert trial["steps"][1]["smiles"] == "malformed"
    assert not trial["steps"][2]["depends_on"]
    assert stereo["report"]["target_match"] == "mismatch"
    assert stereo["steps"][0]["stereo"]["status"] in {"created", "unresolved"}
    for bad in ("CCO>>CC=O\n" * 49, "```route\nCCO>>CC=O"):
        assert client.post("/api/routes", json={**payload, "text": bad}).status_code == 422


def _submit(client: TestClient, **context: object) -> str:
    response = client.post("/api/turn", json={**_QUESTION, **context})
    assert response.status_code == 202, response.text
    return "/api/turn/" + response.json()["job"]


def _finish(client: TestClient, url: str) -> dict:
    deadline = monotonic() + 5
    while monotonic() < deadline:
        response = client.get(url)
        assert response.status_code == 200
        result = response.json()
        if result["status"] != "running":
            return result
        sleep(0.01)
    pytest.fail("The offline worker did not finish")


def test_default_and_explicit_snapshots_stay_distinct(
    tmp_path: Path, snapshot: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr("precedent_poc.web.search.DATA", tmp_path)
    full = tmp_path / "full"
    full.mkdir()
    _snapshot(full, [("default", _AMINE, 1)])
    with TestClient(create_app(enable_agent=False), base_url=_LOCAL) as client:
        default = client.get("/api/workspace").json()["dataset"]
    with TestClient(create_app(snapshot, enable_agent=False), base_url=_LOCAL) as client:
        override = client.get("/api/workspace").json()["dataset"]
    assert default["rows"] == 1 and override["rows"] == 3
    assert default["sha256"] != override["sha256"]


def test_target_search_and_evidence_round_trip(
    client: TestClient, agent: _OfflineAgent
) -> None:
    info = client.get("/api/workspace").json()
    assert info["dataset"]["rows"] == 3 and info["examples"]
    target = client.post("/api/target", json={"smiles": _AMINE}).json()
    assert target["formed"] == ["C-N"] and target["broken"] == ["C-I"]
    page = client.post("/api/search", json={"formed_bond": "C-N", "limit": 1}).json()
    assert page["total"] == 2
    (hit,) = page["rows"]
    assert len(target["matches"]) == 2 and target["matches"][0] == hit["ref"]
    assert hit["id"] == "one" and hit["svg"] == target["svg"]
    assert hit["ids"] == [["EtOH", "64-17-5"]]
    assert hit["citation"] == "Journal (2024)" and hit["stages"] == 1
    refs = [hit["ref"], "one", "invalid"]
    row, by_id, invalid = client.post("/api/evidence", json={"refs": refs}).json()
    assert row == by_id and row["ref"] == hit["ref"]
    assert row["procedure"] == "Stage 1" and row["outcomes"][0]["value"] == 0
    assert row["warnings"] == ["a", "b"] and row["notes"] == "β"
    assert invalid["svg"] == "" and invalid["id"] == "invalid"
    assert not agent.calls


def test_loopback_origin_token_and_private_jobs(
    client: TestClient, agent: _OfflineAgent
) -> None:
    response = client.get("/api/workspace", headers={"origin": _LOCAL})
    assert response.status_code == 200
    assert response.headers["cache-control"] == "no-store"
    assert "frame-ancestors 'none'" in response.headers["content-security-policy"]
    for headers in (
        {"host": "outside.example"},
        {"origin": "https://outside.example"},
        {"origin": "http://127.0.0.1:8018"},
        {"sec-fetch-site": "cross-site"},
    ):
        assert client.get("/api/workspace", headers=headers).status_code == 403
        assert (
            client.post("/api/turn", headers=headers, json=_QUESTION).status_code == 403
        )
    client.headers["x-pilot-token"] = "stale"
    assert client.post("/api/turn", json=_QUESTION).status_code == 403
    del client.headers["x-pilot-token"]
    assert client.post("/api/search", json={"formed_bond": "C-N"}).status_code == 403
    assert client.get("/api/turn/unknown").status_code == 403
    assert client.delete("/api/turn/unknown").status_code == 403
    assert not agent.calls


def test_bad_inputs_do_not_start_jobs(
    client: TestClient, agent: _OfflineAgent, tmp_path: Path
) -> None:
    stale = "r999.1234567890"
    for endpoint, body, status in (
        ("target", {"smiles": "CC"}, 422),
        ("search", {}, 422),
        ("search", {"formed_bond": "C-Xx"}, 422),
        ("evidence", {"refs": [stale]}, 404),
        ("turn", {**_QUESTION, "pins": [stale]}, 404),
        ("turn", {**_QUESTION, "model": "other"}, 422),
        ("turn", {**_QUESTION, "executable": "untrusted"}, 422),
    ):
        response = client.post(f"/api/{endpoint}", json=body)
        assert response.status_code == status and response.json()["detail"]
    assert client.get("/api/turn/unknown").status_code == 404
    assert not agent.calls and not list(tmp_path.iterdir())


def test_submission_keeps_model_context_and_result(
    client: TestClient,
    agent: _OfflineAgent,
    tmp_path: Path,
) -> None:
    ref = client.post("/api/evidence", json={"refs": ["one"]}).json()[0]["ref"]
    context = dict(
        smiles=_AMINE,
        pins=[ref],
        search={"single_stage": True},
        history=[{"role": "user", "text": "Prior question"}],
    )
    agent.answer = f"**Evidence** {ref}"
    url = _submit(client, **context)
    result = _finish(client, url)
    assert result["status"] == "complete" and result["answer"] == agent.answer
    assert result["sources"][ref]["id"] == "one"
    assert (
        not result["additions"] and not result["warning"] and not result["unresolved"]
    )
    assert client.get(url).json() == result
    directory = tmp_path / url.rsplit("/", 1)[1]
    assert agent.calls == [(Turn(**_QUESTION, **context), directory)]
    assert directory.is_dir()


def test_cancel_signals_the_worker_and_discards_late_output(
    client: TestClient,
    agent: _OfflineAgent,
) -> None:
    agent.wait_for_cancel = True
    url = _submit(client)
    assert agent.started.wait(5)
    assert client.get(url).json()["progress"] == "Inspecting observations"
    assert client.post("/api/turn", json=_QUESTION).status_code == 409
    assert client.delete(url).status_code == 200
    assert agent.stopped.wait(5)
    result = _finish(client, url)
    assert result["status"] == "cancelled" and not result["answer"]
    assert len(agent.calls) == 1
    agent.wait_for_cancel = False
    assert _finish(client, _submit(client))["status"] == "complete"


def test_prior_evidence_is_separate_from_bookmarks_and_checked_before_start(
    client: TestClient, agent: _OfflineAgent
) -> None:
    rows = client.post("/api/evidence", json={"refs": ["one", "pooled"]}).json()
    lead, extra = [{k: row[k] for k in ("ref", "id")} for row in rows]
    stale = dict(lead, id="different")
    response = client.post("/api/turn", json={**_QUESTION, "evidence": [stale]})
    assert response.status_code == 422 and not agent.calls
    pair = [lead, dict(extra, links=[dict(complements=lead["ref"], why="Context")])]
    agent.answer = "Earlier source " + lead["ref"]
    result = _finish(client, _submit(client, evidence=pair))
    assert result["sources"][lead["ref"]]["id"] == "one"
    payload = agent.calls[0][0]
    assert not payload.pins and not payload.history
    assert payload.evidence[1].links[0].complements == lead["ref"]


def test_worker_failure_and_empty_answer(
    client: TestClient, agent: _OfflineAgent
) -> None:
    agent.error = "Offline runtime failed"
    failed = _finish(client, _submit(client))
    assert failed == {"status": "failed", "progress": agent.error, "answer": ""}
    agent.error, agent.answer = "", "  "
    empty = _finish(client, _submit(client))
    assert empty["status"] == "failed" and "empty answer" in empty["progress"]


@pytest.mark.parametrize("enabled", [False, True])
def test_search_still_works_with_disabled_or_missing_agent(
    snapshot: Path, enabled: bool
) -> None:
    def unavailable(_: Path) -> None:
        assert enabled, "Explicitly disabled agents must skip discovery"
        raise RuntimeError("Missing CLI")

    app = create_app(snapshot, enable_agent=enabled, agent_factory=unavailable)
    with TestClient(app, base_url=_LOCAL) as client:
        info = client.get("/api/workspace").json()
        assert not info["agent"] and not info["models"]
        assert ("Missing CLI" if enabled else "--no-agent") in info["reason"]
        client.headers["x-pilot-token"] = info["token"]
        assert (
            client.post("/api/search", json={"single_stage": True}).json()["total"] == 1
        )
        assert client.post("/api/turn", json=_QUESTION).status_code == 503


def test_markdown_preserves_text_but_blocks_html_and_remote_media(
    client: TestClient,
) -> None:
    text = (
        "**Lead** r1.1234567890\n\n<script>alert(1)</script>\n\n"
        "![image](https://outside.example/pixel) [link](https://outside.example) "
        "<https://outside.example> <img src=x onerror=alert(1)>"
    )
    html = client.post("/api/format", json={"text": text}).json()["html"]
    assert "<strong>Lead</strong> r1.1234567890" in html and "&lt;script&gt;" in html
    assert all(tag not in html for tag in ("<script", "<img", "<a "))


def test_agent_citations_resolve_against_the_current_sample(client: TestClient) -> None:
    hit = client.post("/api/evidence", json={"refs": ["one"]}).json()[0]
    ref = hit["ref"]
    text = f"Found {ref} twice ({ref}). Unknown r3.0000000000. Ignore invented{ref}."
    out = client.post("/api/format", json={"text": text}).json()
    assert out["sources"] == {
        ref: {k: hit[k] for k in ("ref", "id", "reference", "stages")}
    }
    assert out["unresolved"] == 1


def test_python_view_uses_current_filters_and_quotes_values(client: TestClient) -> None:
    name = "O'Brien\nprint(12)"
    query = dict(
        reference=name,
        substructure="N",
        side="product",
        site="[c:1]I.[N:2]>>[c:1]-[N:2]",
        single_stage=True,
        offset=8,
        limit=8,
    )
    code = client.post("/api/search", json=query).json()["python"]
    parsed = ast.parse(code)
    assert len(parsed.body) == 2 and isinstance(parsed.body[1], ast.With)
    assert f"reference={name!r}" in code
    assert "db.substructure('N', side='product')" in code
    assert "hits.at_site(" in code and "row.stage_count == 1" in code
    assert (
        code.index("row.stage_count")
        < code.index("hits.site_coverage(")
        < code.index("hits.at_site(")
    )
    assert "hits.site_matches(" in code
    assert "for row in hits[8:16]" in code
    assert "print(row.conditions)" in code
    assert "# Optional: print(row.ingredient_names)" in code
    assert "# Optional: print(row.conditions.context)" in code


def test_optional_coverage_and_source_sites(client: TestClient) -> None:
    site = "[c:1]I.[N:2]>>[c:1]-[N:2]"
    query = {"site": site, "offset": 1, "limit": 1}
    page = client.post("/api/search", json=query).json()
    assert "bonds" not in page["rows"][0]
    audit = client.post("/api/coverage", json=query).json()
    assert audit == {
        "matched": 2,
        "unresolved": 1,
        "unmatched": 0,
        "out_of_scope": 0,
        "total": 3,
    }
    query.update(single_stage=True, formed_bond="C-N", substructure="I")
    audit = client.post("/api/coverage", json=query).json()
    assert audit["matched"] == audit["total"] == 1
    assert client.post("/api/coverage", json={}).status_code == 422
    assert client.post("/api/coverage", json={"site": "invalid"}).status_code == 422
    row = {"refs": ["one"]}
    plain = client.post("/api/evidence", json=row).json()[0]
    assert "bonds" not in plain
    item = client.post("/api/evidence", json={**row, "site": site}).json()[0]
    (bond,) = item["bonds"]
    assert bond["reactants"] == [["C", 1, 1], ["N", 0, 3]]
    assert bond["products"] == [["C", 0, 3], ["N", 0, 4]]
    assert bond["evidence"] and not bond["inferred_inputs"]
    assert item["svg"] and item["svg"] != plain["svg"]
    assert item["svg"].count("<ellipse") == 4
    assert client.post("/api/evidence", json=row).json()[0] == plain
    wrong = client.post(
        "/api/evidence", json={**row, "site": site.replace("I", "Br")}
    ).json()[0]
    assert wrong["bonds"] == [] and wrong["svg"] == plain["svg"]
    batch = {"refs": ["one", "pooled"], "site": site}
    assert client.post("/api/evidence", json=batch).status_code == 422
