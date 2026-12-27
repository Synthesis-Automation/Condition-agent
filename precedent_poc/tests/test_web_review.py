"""Review API acceptance checks against an isolated catalog and real identity resolver."""

from __future__ import annotations

from datetime import date
import json
from pathlib import Path

from fastapi.testclient import TestClient
import pytest

from precedent_poc.tests.test_web_search import _AMINE, _snapshot
from precedent_poc.web.server import create_app
from reagent_poc.enrich import CatalogStore, build


@pytest.fixture
def prepared(tmp_path: Path) -> tuple[Path, Path]:
    """Publish a temporary worklist. The real workbench must never be written."""
    pilot = _snapshot(tmp_path, [("first", _AMINE, 1)])
    home = tmp_path / "reviews"
    home.mkdir()
    rows = [
        dict(
            scope="expanded-conditions",
            corpus=corpus,
            role="reagent",
            identifiers=[{"identifier_type": "name", "value": name}],
            occurrences=7,
            parents=2,
            examples=["fixture"],
        )
        for corpus, name in (
            ("hitea", "web-legend-A"),
            ("cbyd", "web-legend-A"),
            ("cbyd", "EtOH"),
        )
    ]
    demand = {
        "schema_version": "reagent_demand.v1",
        "rows": rows,
        "sources": {"expanded-conditions": {"occurrences": 21}},
    }
    (home / "demand.json").write_text(json.dumps(demand))
    proposal = {
        "supplier": "Fixture",
        "code": "U-1",
        "form": "substance",
        "name": "Ethanol",
        "cas": "64-17-5",
        "as_of": date.today().isoformat(),
        "url": "https://example.org/U-1",
        "details": "Synthetic test data",
    }
    proposals = home / "candidates.json"
    proposals.write_text(json.dumps({"version": "products.1", "products": [proposal]}))
    evidence = home / "evidence.json"
    evidence.write_text(
        json.dumps(
            dict(
                version="supplier_evidence.v1",
                records=[
                    dict(
                        proposal,
                        source_url=proposal["url"],
                        smiles="OCC",
                        inchikey="",
                        issues=[],
                    )
                ],
            )
        )
    )
    build(home, portfolio=home / "absent", proposals=proposals, evidence=evidence)
    return pilot, home


def test_decisions_are_token_protected_validated_and_scoped(
    prepared: tuple[Path, Path],
) -> None:
    pilot, home = prepared
    with TestClient(
        create_app(pilot, enable_agent=False, review_home=home),
        base_url="http://127.0.0.1:8017",
    ) as client:
        for tool in ("queue", "coverage", "decide"):
            assert client.post("/api/reagents/" + tool, json={}).status_code == 403
        client.headers["x-pilot-token"] = client.get("/api/workspace").json()["token"]

        def post(tool: str, **data: object) -> dict:
            response = client.post("/api/reagents/" + tool, json=data)
            assert response.status_code == 200, response.text
            return response.json()

        summary = post("coverage")
        assert summary["ready"] and summary["totals"]["pending"] == 3
        assert post("queue", kind="name")["total"] == 2
        item = post("queue", kind="name")["items"][0]
        scope = item["mapping_scope"]
        event = dict(
            revision=summary["revision"],
            id=item["id"],
            verdict="correct",
            reviewer="Fixture",
            evidence="ELN legend A",
            substance_id="cas:64-17-5",
        )
        for extra in (
            {"path": "anywhere"},
            {"evidence": " "},
            {"substance_id": "not-an-id"},
        ):
            assert (
                client.post("/api/reagents/decide", json=event | extra).status_code
                == 422
            )
        assert post("decide", **event)["state"] == "corrected"
        assert client.post("/api/reagents/decide", json=event).status_code == 409
        assert (
            post("lookup", scope=scope, query=item["label"])["substance"]["cas"]
            == "64-17-5"
        )
        remaining = post("queue", kind="name")
        assert remaining["total"] == 1
        other = remaining["items"][0]["mapping_scope"]
        assert other != scope
        assert not post("lookup", query=item["label"], scope=other)["substance"]
        assert not post("lookup", query=item["label"])["substance"]
        assert post("coverage")["fields"][0]["resolved"] == 14

        result = post("lookup", query="EtOH")
        assert result["pending_products"][0]["code"] == "U-1"
        assert result["supplier_checks"][0]["status"] == "corroborated"
        assert result["supplier_checks"][0]["supplier_svg"].startswith("<svg")
        assert not result["supplier_checks"][0]["registry_svg"]
        assert (
            post("queue", kind="supplier_matches")["items"][0]["supplier_check"][
                "source"
            ]["smiles"]
            == "OCC"
        )
        assert not post("products", supplier="Fixture")["listings"]
        batch = post("queue", kind="proposals", state="")
        proposal = batch["items"][0]
        fields = {k: v for k, v in proposal["proposed_product"].items() if v}
        accept = dict(
            event,
            revision=batch["revision"],
            verdict="accept",
            id=proposal["id"],
            product=fields,
        )
        assert post("decide", **accept)["state"] == "accepted"
        assert "Fixture" in post("products")["suppliers"]
        assert not post("lookup", query="EtOH")["pending_products"]
        assert (
            post("lookup", query="U-1", supplier="Fixture")["substance"]["cas"]
            == "64-17-5"
        )
        assert post("coverage")["totals"]["linked"] == 1
    assert CatalogStore(home).current().coverage()["totals"]["accepted"] == 1


def test_absent_workbench_leaves_normal_web_search_usable(
    prepared: tuple[Path, Path],
) -> None:
    pilot, home = prepared
    with TestClient(
        create_app(pilot, enable_agent=False, review_home=home / "other"),
        base_url="http://127.0.0.1:8017",
    ) as client:
        client.headers["x-pilot-token"] = client.get("/api/workspace").json()["token"]
        report = client.post("/api/reagents/coverage", json={}).json()
        assert not report["ready"] and "reagent_poc.demand" in report["message"]
        assert client.post("/api/reagents/queue", json={}).status_code == 503
        data = client.post("/api/reagents/lookup", json={"query": "XPhos"}).json()
        assert data["substance"]["name"] == "XPhos" and data["supplier_leads"] == []
        assert not (home / "other").exists()
