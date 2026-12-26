"""Reagent endpoints use the pilot session and only the installed local data."""

from collections.abc import Iterator
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from math import dist
from pathlib import Path

from fastapi.testclient import TestClient
import pytest
from rdkit import Chem

from precedent_poc.tests.test_web_search import _AMINE, _snapshot
from precedent_poc.web import reagents
from precedent_poc.web.server import create_app


_LOCAL = "http://127.0.0.1:8017"
_PREFIX = "/api/reagents/"
_CONTEXT = {
    "ligand": "XPhos",
    "reaction": "Suzuki-Miyaura",
    "partners": ["ArBr", "ArB(OH)2"],
    "form": "Pd(crotyl)Cl",
}


@pytest.fixture(scope="module")
def snapshot(tmp_path_factory: pytest.TempPathFactory) -> Path:
    return _snapshot(tmp_path_factory.mktemp("reagent-api"), [("first", _AMINE, 1)])


@pytest.fixture
def client(snapshot: Path) -> Iterator[TestClient]:
    with TestClient(
        create_app(snapshot, enable_agent=False), base_url=_LOCAL
    ) as browser:
        browser.headers["x-pilot-token"] = browser.get("/api/workspace").json()["token"]
        yield browser


def _post(client: TestClient, endpoint: str, **payload: object) -> dict:
    result = client.post(_PREFIX + endpoint, json=payload)
    assert result.status_code == 200, result.text
    return result.json()


def test_optional_dependency_is_lazy_and_all_methods_require_the_token(
    snapshot: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    attempts = []

    def unavailable():
        attempts.append(True)
        raise ImportError("Optional reagent package missing")

    monkeypatch.setattr(reagents, "_Workspace", unavailable)
    with TestClient(
        create_app(snapshot, enable_agent=False), base_url=_LOCAL
    ) as browser:
        for endpoint in ("lookup", "products", "search", "ligand", "compare"):
            assert browser.post(_PREFIX + endpoint, json={}).status_code == 403
        assert not attempts
        browser.headers["x-pilot-token"] = browser.get("/api/workspace").json()["token"]
        assert browser.post(_PREFIX + "products", json={}).status_code == 503
        assert attempts == [True]
        query = {"formed_bond": "C-N", "limit": 1}
        assert browser.post("/api/search", json=query).json()["total"] == 1


def test_request_validation_and_no_filesystem_controls(client: TestClient) -> None:
    for endpoint, body in (
        ("lookup", {"query": "XPhos", "reviews": "arbitrary.jsonl"}),
        ("lookup", {"query": "EtOH", "stock": "true"}),
        ("products", {"catalog": "arbitrary.json"}),
        ("compare", {**_CONTEXT, "path": "arbitrary.parquet"}),
        ("compare", {**_CONTEXT, "partners": ["ArBr"]}),
        ("search", {"text": "Pd", "limit": 101}),
        ("search", {"text": "Pd", "offset": -1}),
    ):
        assert client.post(_PREFIX + endpoint, json=body).status_code == 422


def test_concurrent_requests_share_one_library_and_full_product_filters(
    client: TestClient,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    workspaces = []
    original = reagents._Workspace

    def create():
        data = original()
        workspaces.append(data)
        return data

    monkeypatch.setattr(reagents, "_Workspace", create)
    with ThreadPoolExecutor(max_workers=3) as pool:
        results = list(
            pool.map(
                lambda text: _post(client, "products", text=text),
                ("", "XPhos", "no such name"),
            )
        )
    assert len(workspaces) == 1
    full, filtered, empty = results
    assert len(full["listings"]) > len(filtered["listings"]) > 0
    assert not empty["listings"]
    for key in ("suppliers", "roles", "forms"):
        assert full[key] and full[key] == filtered[key] == empty[key]
    assert "base" in full["roles"] and "ligand" in full["roles"]
    by_role = _post(
        client, "products", supplier="Sigma-Aldrich", role="base", form="substance"
    )
    assert "900501" in {e["product"]["code"] for e in by_role["listings"]}


def test_lookup_uses_resolved_identities_and_illustrates_registered_graphs(
    client: TestClient,
) -> None:
    free = _post(client, "lookup", query="564483-18-7")
    assert free["substance"]["name"] == free["panel_ligand"] == "XPhos"
    assert free["svg"].startswith("<svg")
    complex_ = _post(
        client,
        "lookup",
        query="Pd-170",
        supplier="Johnson Matthey",
        ligand="XPhos",
    )
    assert complex_["panel_ligand"] == "XPhos"
    assert complex_["ligand_observation"]["status"] == "bound"
    assert complex_["identity"]["substance_id"] != free["identity"]["substance_id"]
    for report in (
        _post(client, "lookup", query="BINAP"),
        _post(client, "lookup", query="XPhos", cas="64-17-5"),
        _post(client, "lookup", query="X-Phos"),
    ):
        assert (
            not report["substance"] and not report["panel_ligand"] and not report["svg"]
        )
    salt = _post(client, "lookup", query="K2CO3")
    assert salt["svg"].count('class="molecule"') == 3
    ligand = _post(client, "lookup", query="QPhos")
    assert ligand["status"] == "resolved" and ligand["svg"]
    assert ligand["substance"]["cas"] == "312959-24-3"
    disputed = _post(client, "lookup", query="QPhos", cas="384347-21-1")
    assert disputed["status"] == "conflict" and disputed["svg"] == ""
    assert _post(client, "lookup", query="cas:312959-24-3")["panel_ligand"] == "QPhos"
    assert _post(client, "lookup", smiles="CCO")["substance"]["cas"] == "64-17-5"
    scoped = _post(client, "lookup", scope="roche-v2.1", query="Octanoic acid, TMEDA")
    assert len(scoped["components"]) == 2 and not scoped["substance"]


def test_search_pages_and_optional_stock_evidence(client: TestClient) -> None:
    first = _post(client, "search", text="phos", role="ligand", limit=2)
    assert first["has_more"] and len(first["hits"]) == 2
    assert all(not hit["stock"] for hit in first["hits"])
    second = _post(client, "search", text="phos", role="ligand", offset=2, limit=1)
    assert second["hits"][0] not in first["hits"]
    hit = _post(client, "search", text="108-88-3", stock=True, limit=1)
    assert not hit["has_more"]
    assert hit["hits"][0]["stock"]["scope"] == "substance_graph_only"


@pytest.mark.parametrize("name", ["XPhos", "SPhos", "XantPhos"])
def test_crowded_ligands_have_separate_atoms_and_uncrossed_bonds(
    client: TestClient,
    name: str,
) -> None:
    report = _post(client, "lookup", query=name)
    smiles = report["substance"]["smiles"]
    assert report["svg"] and report["svg"] == reagents._illustration(smiles)
    mol = Chem.MolFromSmiles(smiles)
    before = Chem.MolToSmiles(mol)
    reagents._layout(mol)
    assert Chem.MolToSmiles(mol) == before
    points = mol.GetConformer().GetPositions()
    assert min(dist(a, b) for a, b in combinations(points, 2)) > 0.7

    def side(i: int, j: int, k: int) -> float:
        x, y, _ = points[j] - points[i]
        u, v, _ = points[k] - points[i]
        return x * v - y * u

    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    for (a, b), (c, d) in combinations(bonds, 2):
        if len({a, b, c, d}) == 4:
            assert not (
                side(a, b, c) * side(a, b, d) < 0 and side(c, d, a) * side(c, d, b) < 0
            )


def test_structure_fallback_with_no_roche_source(
    client: TestClient,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from reagent_poc import source

    path = tmp_path / "absent.parquet"
    monkeypatch.setattr(source, "DEFAULT_SOURCE", path)
    report = _post(client, "ligand", ligand="XPhos")
    assert "Pd G3" in report["forms"] and report["warning"] and not report["contexts"]
    scores = {n["name"]: n["tanimoto"] for n in report["neighbors"]}
    assert scores["SPhos"] > 0 and scores["QPhos"] > 0 and scores["AmPhos"] is None
    assert client.post(_PREFIX + "compare", json=_CONTEXT).status_code == 503
    assert not path.exists()
    assert client.post(_PREFIX + "ligand", json={"ligand": "BINAP"}).status_code == 422


def test_matched_comparison_counts_all_wells_and_caps_examples(
    client: TestClient,
) -> None:
    from reagent_poc.source import DEFAULT_SOURCE

    if not DEFAULT_SOURCE.is_file():
        pytest.skip("Requires the verified Roche snapshot")
    contexts = _post(client, "ligand", ligand="XPhos")["contexts"]
    assert any(
        r["reaction"] == "Suzuki-Miyaura" and r["anchor_wells"] for r in contexts
    )
    report = _post(client, "compare", **_CONTEXT)
    assert report["context_rows"] == 2048 and report["anchor_wells"]
    other = next(r for r in report["comparisons"] if r["candidate"] == "SPhos")
    assert other["matched_groups"] == 74 and other["plates"] == 11
    for row in report["comparisons"]:
        assert len(row["evidence"]) == min(3, row["matched_groups"])
        assert row["evidence"][0]["anchor"] and row["evidence"][0]["candidate"]
