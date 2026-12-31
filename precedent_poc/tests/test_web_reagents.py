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
_SUZUKI = "Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1"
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
        for endpoint in (
            "lookup", "products", "search", "ligand", "compare", "neighbors", "hte",
            "hte-contexts", "precedents", "reaction-panel",
        ):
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
        ("neighbors", {"query": "K2CO3", "source": "other.parquet"}),
        ("neighbors", {"query": "THF", "limit": 26}),
        ("reaction-panel", {"query": "THF", "reaction_smiles": "CC>>CC", "index_path": "other"}),
        ("reaction-panel", {"query": "THF", "reaction_smiles": " "}),
        ("precedents", {"query": "THF", "data": "untrusted"}),
        ("precedents", {"query": "THF", "limit": 100}),
        ("neighbors", {"query": "THF", "linked_only": "yes"}),
        ("neighbors", {"query": "THF", "role": "base"}),
        ("neighbors", {"query": "XPhos Pd G2", "role": "ligand"}),
        ("neighbors", {"query": "BINAP"}),
        ("hte", {"query": "THF", "csv": "other.csv"}),
        ("hte", {"query": "THF", "source": "other.parquet"}),
        ("hte", {"query": "THF", "budget": 97}),
        ("hte", {"query": "THF", "budget": True}),
        ("hte", {"query": "THF", "exclude": ["THF"]}),
        ("hte", {"query": "THF", "sourcing": "in_stock"}),
        ("hte", {"query": "THF", "objective": "maximize_yield"}),
        ("hte", {"query": "THF", "objective": None}),
        ("hte", {"query": "THF", "objective": True}),
        ("hte", {"query": "XPhos Pd G2", "precursor": "Pd G3"}),
        ("hte", {"query": "THF", "reaction_smiles": "C" * 4097}),
        ("hte", {"query": "THF", "reaction": "C-N"}),
        ("hte", {"query": "THF", "partners": []}),
        ("hte", {"query": "THF", "partners": ["ArCl", "ArNH2"]}),
        ("hte", {"query": "THF", "reaction": "C-N", "partners": ["ArCl"]}),
        ("hte", {"query": "THF", "reaction": "C-N", "partners": ["ArCl", " "]}),
        ("hte", {"query": "THF", "catalyst": "Pd"}),
        ("hte", {"query": "THF", "ligand": "XPhos"}),
        ("hte-contexts", {"query": "THF", "source": "other.parquet"}),
        ("hte-contexts", {"query": "THF", "scope": "other"}),
        ("hte-contexts", {"query": "THF", "reaction": "C-N"}),
        ("hte-contexts", {"query": "THF", "reaction_smiles": "C" * 4097}),
        ("hte-contexts", {"query": "THF", "reaction_smiles": None}),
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
    assert free["similarity_roles"] == ["ligand"]
    assert "Pd(crotyl)Cl" in free["hte_options"]["precursors"]
    assert set(free["hte_options"]["objectives"]) == {"balanced", "exploration", "performance", "frequency"}
    assert not free["hte_options"]["locked_precursor"]
    assert free["svg"].startswith("<svg")
    complex_ = _post(
        client,
        "lookup",
        query="Pd-170",
        supplier="Johnson Matthey",
        ligand="XPhos",
    )
    assert complex_["panel_ligand"] == "XPhos"
    assert not complex_["similarity_roles"]
    assert complex_["hte_options"]["locked_precursor"] == "Pd(crotyl)Cl"
    assert complex_["ligand_observation"]["status"] == "bound"
    assert complex_["identity"]["substance_id"] != free["identity"]["substance_id"]
    for report in (
        _post(client, "lookup", query="BINAP"),
        _post(client, "lookup", query="XPhos", cas="64-17-5"),
        _post(client, "lookup", query="X-Phos"),
    ):
        assert not report["similarity_roles"]
        assert report["hte_options"] is None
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
    assert scores["SPhos"] > scores["AmPhos"] > 0 and scores["QPhos"] > 0
    assert client.post(_PREFIX + "compare", json=_CONTEXT).status_code == 503
    assert not path.exists()
    assert client.post(_PREFIX + "ligand", json={"ligand": "BINAP"}).status_code == 422
    result = _post(client, "neighbors", query="K2CO3", role="base", linked_only=True)
    assert result["warnings"] and result["source_sha256"] is None
    assert result["anchor"]["svg"].count('class="molecule"') == 3
    assert result["neighbors"] and all(n["products"] for n in result["neighbors"])
    assert all(n["svg"] and n["outcome"] is None for n in result["neighbors"])
    assert "donor_similarity" not in result["available_sorts"]
    empty = _post(client, "neighbors", query="MeCN", sort="outcome")
    assert empty["eligible"] and empty["scored"] == 0 and not empty["neighbors"]
    assert not path.exists()


def test_roche_neighbors_include_examples_and_independent_axes(client: TestClient) -> None:
    from reagent_poc.source import DEFAULT_SOURCE, SOURCE_SHA256

    if not DEFAULT_SOURCE.is_file():
        pytest.skip("Requires the verified Roche snapshot")
    data = _post(client, "neighbors", query="XPhos", sort="outcome", limit=2)
    assert data["source_sha256"] == SOURCE_SHA256
    assert data["scored"] >= len(data["neighbors"]) == 2
    assert data["minimum_experiments"] == 3
    for row in data["neighbors"]:
        assert row["behavior"]["experiments"] >= 3
        assert row["behavior"]["examples"][0]["anchor"][0]["coordinate"]
        assert row["outcome"] == row["behavior"]["behavior_similarity"]
        assert row["context"] == row["behavior"]["context_similarity"]


def test_hte_returns_only_actual_materials_and_labels_ligand_drawings(
    client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    import csv
    import io
    from reagent_poc import source

    monkeypatch.setattr(source, "DEFAULT_SOURCE", tmp_path / "absent.parquet")
    missing = _post(client, "hte-contexts", query="K2CO3", role="base")
    assert not missing["available"] and missing["reason"] and not missing["choices"]
    data = _post(client, "hte", query="XPhos Pd(crotyl)Cl", budget=8, sourcing="linked")
    assert data["context"] is None
    assert data["objective"] == "balanced" and data["schema_version"] == "reagent_hte.v1"
    assert not data["source_sha256"]
    assert data["unfilled"] == 4 and len(data["wells"]) == 4
    assert data["wells"][0]["svg_kind"] == "material"
    assert "[Pd]" in data["wells"][0]["material"]["smiles"]
    assert all(w["svg"].startswith("<svg") for w in data["wells"])
    rows = list(csv.DictReader(io.StringIO(data["csv"])))
    assert {row["Objective"] for row in rows} == {"balanced"}
    assert [r["Substance ID"] for r in rows] == [w["material"]["substance_id"] for w in data["wells"]]
    assert "Pd-170" in data["csv"] and "D5038" not in data["csv"]
    base = _post(client, "hte", query="K2CO3", exclude=["Cs2CO3"])
    assert base["wells"][0]["svg_kind"] == "material"
    assert base["exclude"] == ["cas:534-17-8"]
    assert all(w["material"]["substance_id"] not in base["exclude"] for w in base["wells"])
    for objective, strategy in (("exploration", "diverse"), ("performance", "nearest"), ("frequency", "nearest")):
        panel = _post(
            client, "hte", query="XPhos Pd(crotyl)Cl", budget=8,
            sourcing="linked", objective=objective,
        )
        assert panel["objective"] == objective and panel["unfilled"] == data["unfilled"]
        assert panel["precursor"] == data["precursor"] and not panel["source_sha256"]
        assert [w["strategy"] for w in panel["wells"]] == ["reference", *([strategy] * 3)]
        assert all(w["material"]["products"] and not w["behavior"] for w in panel["wells"])
        exported = list(csv.DictReader(io.StringIO(panel["csv"])))
        assert {row["Objective"] for row in exported} == {objective}
        assert [r["Strategy"] for r in exported] == [w["strategy"] for w in panel["wells"]]


def test_hte_source_context_choices_and_graph_restriction(client: TestClient) -> None:
    from reagent_poc.source import DEFAULT_SOURCE

    if not DEFAULT_SOURCE.is_file():
        pytest.skip("Requires the verified Roche snapshot")
    query = dict(query="K2CO3", role="base", reaction_smiles=_SUZUKI)
    available = _post(client, "hte-contexts", **query)
    assert available["available"] and available["choices"]
    choice = next(
        c for c in available["choices"]
        if set(c["partners"]) == {"ArBr", "ArB(OH)2"} and c["reference_wells"]
    )
    graph_only = _post(client, "hte", **query, budget=2)["context"]
    assert graph_only["reaction_smiles"] == _SUZUKI
    assert graph_only["wells"] == sum(c["wells"] for c in available["choices"])
    system = next(
        s for s in choice["systems"]
        if s["catalyst"] and s["ligand"] and s["reference_wells"]
    )
    selected = dict(
        **query, budget=2, reaction=choice["reaction"], partners=choice["partners"],
        catalyst=system["catalyst"], ligand=system["ligand"],
    )
    context = _post(client, "hte", **selected)["context"]
    assert context["matched_contexts"] == 1
    for key in ("reaction", "partners", "reaction_smiles", "catalyst", "ligand"):
        assert context[key] == selected[key]
    assert context["wells"] == system["wells"]
    assert context["reference_wells"] == system["reference_wells"]
    for field in ("reaction", "catalyst", "ligand"):
        bad = {**selected, field: "not a recorded label"}
        assert client.post(_PREFIX + "hte", json=bad).status_code == 422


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
