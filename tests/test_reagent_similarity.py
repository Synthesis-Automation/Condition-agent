"""Integration checks for role-specific, independent reagent neighborhoods."""

from dataclasses import asdict
import json
from pathlib import Path
import sys

import pytest

from reagent_poc import (
    ReagentLibrary,
    SimilarityEngine,
    similarity_roles,
    structural_neighbors,
)
from reagent_poc import __main__ as cli
from reagent_poc.source import DEFAULT_SOURCE, SOURCE_SHA256


@pytest.fixture(scope="module")
def engine() -> SimilarityEngine:
    return SimilarityEngine(source=None)


def test_panel_parity_beyond_one_page_and_no_inferred_bound_products(engine):
    result = engine.neighbors("XPhos", limit=100)
    assert result.role == "ligand" and result.eligible > 100
    assert len(result.neighbors) == min(result.scored, 100)
    assert "cas:52364-71-3" not in {n.substance_id for n in result.neighbors}
    assert result.anchor.substance_id == "cas:564483-18-7"
    assert [p.code for p in result.anchor.products] == ["D5038"]
    assert {p.form for p in result.anchor.products} == {"substance"}
    assert result.anchor.donor_environments and result.anchor_descriptors
    assert result.anchor.substance_id not in {n.substance_id for n in result.neighbors}
    assert len({n.substance_id for n in result.neighbors}) == len(result.neighbors)
    assert [n.structure for n in result.neighbors] == sorted(
        [n.structure for n in result.neighbors], reverse=True
    )
    panel = {n.name: n.tanimoto for n in structural_neighbors("XPhos")}
    other = next(n for n in result.neighbors if n.name == "SPhos")
    assert other.structure == panel["SPhos"] == pytest.approx(0.543478, abs=1e-5)
    assert other.properties and other.components
    assert other.context is other.behavior is other.outcome is None
    assert result.definition_version and result.rdkit_version
    first_page = engine.neighbors("564483-18-7")
    assert first_page.scored == result.scored > len(first_page.neighbors)
    assert first_page.neighbors == result.neighbors[:10]
    json.dumps(asdict(result), allow_nan=False)


@pytest.mark.parametrize(
    "query",
    [
        "BINAP",
        "unknown chemical",
        "XPhos Pd(crotyl)Cl",
        "cas:528814-26-8",
        "MeO-BIPHEP",
        "(R)-MeO-BIPHEP",
        "cas:52364-71-3",
    ],
)
def test_unresolved_held_and_precatalyst_queries_fail_closed(engine, query):
    assert not similarity_roles(engine.library.lookup(query))
    with pytest.raises(ValueError, match="Cannot compare"):
        engine.neighbors(query, role="ligand")


@pytest.mark.parametrize(
    "arguments",
    [
        dict(role="base"),
        dict(sort="donor_similarity"),
        dict(sort="activity"),
        dict(limit=0),
        dict(limit=101),
        dict(minimum_experiments=3),
        dict(sort="outcome", minimum_experiments=0),
    ],
)
def test_sort_role_and_support_guards(engine, arguments):
    with pytest.raises(ValueError):
        engine.neighbors("THF", **arguments)


def test_linked_filter_is_on_whole_products_only(engine):
    report = engine.neighbors("SPhos", linked_only=True)
    assert report.neighbors
    for item in report.neighbors:
        assert item.products
        assert all(p.form == "substance" for p in item.products)
        assert all(not p.active and not p.ligand for p in item.products)
    assert not engine.neighbors("XPhos", linked_only=True).neighbors
    assert "n-Butyllithium" not in {
        n.name for n in engine.neighbors("K2CO3", linked_only=True).neighbors
    }


def test_salt_property_limits_and_preserved_calculation(engine):
    salts = engine.neighbors("K2CO3", sort="properties", limit=100)
    assert salts.anchor.form == "ionic"
    assert all(n.form == "ionic" for n in salts.neighbors)
    cesium = next(n for n in salts.neighbors if n.name == "Cesium carbonate")
    assert cesium.structure == pytest.approx(0.75)
    assert cesium.properties == pytest.approx(
        sum(c.score * c.weight for c in cesium.components)
    )
    assert all(c.unit and c.method for c in cesium.components)
    amines = engine.neighbors("DIPEA", sort="properties", limit=100)
    assert all(n.form == "neutral" for n in amines.neighbors)
    assert any(n.name == "Triethylamine" for n in amines.neighbors)
    assert "donor_similarity" not in salts.available_sorts


def test_absent_graph_is_not_zero_or_a_guess(engine):
    report = engine.neighbors("cas:229184-98-9")
    assert not report.neighbors and report.scored == 0 < report.eligible
    assert report.anchor.smiles is None and report.anchor.warnings


@pytest.mark.parametrize("query,identity", [
    ("CyMPhos", "material:cymphos"), ("PMe3", "cas:594-09-2"),
])
def test_repaired_phosphines_are_compared_as_free_ligands(engine, query, identity):
    report = engine.neighbors(query, role="ligand")
    assert report.anchor.substance_id == identity
    assert report.anchor.smiles and report.neighbors


@pytest.mark.parametrize("sort", ["structure", "donor_similarity", "properties"])
def test_identical_drawings_cannot_rank_distinct_stereo_ids_as_alternatives(
    engine, sort
):
    result = engine.neighbors("S-BINAP", sort=sort, limit=100)
    assert result.anchor.substance_id == "cas:76189-56-5"
    assert "cas:98327-87-8" in result.anchor.shared_graph_ids
    assert any("stereochemistry" in reason for reason in result.anchor.warnings)
    assert result.neighbors
    assert all(n.smiles != result.anchor.smiles for n in result.neighbors)
    assert all(n.substance_id != "cas:98327-87-8" for n in result.neighbors)


def test_bad_screen_keeps_structure_and_does_not_fall_back(tmp_path: Path):
    path = tmp_path / "roche.parquet"
    engine = SimilarityEngine(source=path)
    assert engine.neighbors("THF").neighbors
    path.write_bytes(b"not the verified source")
    result = engine.neighbors("THF", sort="outcome")
    assert result.source_sha256 is None and result.minimum_experiments == 3
    assert not result.neighbors and "unverified" in result.warnings[0]
    assert not engine.neighbors("THF", sort="context").neighbors


def test_cli_delegates_to_library_and_retains_source_query(monkeypatch, capsys):
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "reagent_poc",
            "neighbors",
            "MeCN",
            "--role",
            "solvent",
            "--no-screen",
            "--sort",
            "properties",
            "--limit",
            "3",
        ],
    )
    cli.main()
    data = json.loads(capsys.readouterr().out)
    assert data["query"] == "MeCN" and data["anchor"]["name"] == "Acetonitrile"
    assert data["sort"] == "properties" and len(data["neighbors"]) == 3
    assert data["source_sha256"] is None


@pytest.mark.skipif(not DEFAULT_SOURCE.is_file(), reason="Local Roche snapshot absent")
def test_observed_support_and_index_reuse(monkeypatch):
    from reagent_poc import similarity

    calls = []
    load = similarity.load_behavior

    def track(library: ReagentLibrary, path: Path):
        calls.append(path)
        return load(library, path)

    monkeypatch.setattr(similarity, "load_behavior", track)
    engine = SimilarityEngine()
    for query, second in (
        ("XPhos", "SPhos"),
        ("K2CO3", "Cesium carbonate"),
        ("THF", "Acetonitrile"),
    ):
        report = engine.neighbors(query, sort="outcome", limit=100)
        assert report.source_sha256 == SOURCE_SHA256
        assert report.warnings and "zero" in report.warnings[0]
        assert all(n.behavior.experiments >= 3 for n in report.neighbors)
        pair = next(n for n in report.neighbors if n.name == second)
        assert pair.behavior.anchor_missing_readout_wells
        assert pair.behavior.examples[0].experiment
        assert pair.outcome == 1 - pair.behavior.plate_median_absolute_delta / 100
        assert 0 < pair.context < 1 and pair.behavior.shared_contexts > 0
        assert not engine.neighbors(
            query, sort="outcome", minimum_experiments=10000
        ).neighbors
    assert calls == [DEFAULT_SOURCE]
