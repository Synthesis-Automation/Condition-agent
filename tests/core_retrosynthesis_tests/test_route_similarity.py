"""Observed route target search must be reproducible, graph-backed and bound."""

import json
import sqlite3
import zlib

import pytest
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

from condition_recommender.corpus_io import file_sha256
from core_retrosynthesis.processed_routes import build_processed_route_catalog
from core_retrosynthesis.route_similarity import build_route_similarity_index, search_route_candidates
from tests.core_retrosynthesis_tests.test_processed_routes import _wrapper, _write


_CHIRAL = ("[CH3:1][OH:2].[C@H:3]([CH3:4])([Br:5])[CH2:6][CH3:7]"
           ">>[CH3:1][O:2][C@H:3]([CH3:4])[CH2:6][CH3:7]")
_PHENYL = ("[CH3:1][OH:2].[c:3]1([Br:4])[cH:5][cH:6][cH:7][cH:8][cH:9]1"
           ">>[CH3:1][O:2][c:3]1[cH:5][cH:6][cH:7][cH:8][cH:9]1")


def _route(name, reaction=None):
    wrapper = _wrapper()
    route = wrapper["raw_route"]
    route["route_id"] = name
    records = route["subtrees"][0]["reactions"]
    records.pop(0)
    if reaction:
        records[-1]["reaction_smiles"] = reaction
    else:
        records.pop()
    route["original_tree"].update(
        num_reactions=len(records), reaction_ids=[r["_id"].removeprefix("sub_") for r in records],
    )
    return wrapper


@pytest.fixture
def catalog(tmp_path):
    routes, steps, path = (tmp_path / name for name in ("routes.gz", "steps.gz", "routes.sqlite"))
    _write(routes, [
        _wrapper(), _route("US_SINGLE_0"), _route("US_CHIRAL_0", _CHIRAL),
        _route("US_B_0", _PHENYL), _route("US_A_0", _PHENYL), _route("US_INVALID_0", "CC>>CO"),
    ])
    _write(steps, [{"observation_id": "obs-" + key, "source": {"source_record_id": key}}
                   for key in ("root", "methanol", "ethyl_bromide")])
    report = build_processed_route_catalog(routes, steps, path)
    assert report["counts"] == {"validated_tree": 5, "unresolved": 1}
    return path


def test_identical_scaffold_retrieval_and_rdkit_similarity(tmp_path, catalog):
    path = tmp_path / "index.sqlite"
    report = build_route_similarity_index(catalog, path)
    assert report["excluded"] == {"single_step": 1}
    assert report["validated_tree_count"] == 5 and report["indexed_route_count"] == 4
    digest = file_sha256(catalog)
    result = search_route_candidates(path, "CCOc1ccccc1", expected_route_catalog_sha256=digest)
    top = result["candidates"][0]
    assert [c["route_id"] for c in result["candidates"][:2]] == ["US_A_0", "US_B_0"]
    assert top["same_scaffold"] and top["scaffold_smiles"] == result["scaffold_smiles"]
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
    fps = [gen.GetFingerprint(Chem.MolFromSmiles(smiles)) for smiles in ("CCOc1ccccc1", "COc1ccccc1")]
    assert top["similarity"] == round(DataStructs.TanimotoSimilarity(*fps), 6)
    other = search_route_candidates(path, "c1ccccc1OCC", expected_route_catalog_sha256=digest, limit=1)
    assert other["candidates"] == [top]
    assert other["index_id"] == report["index_id"]
    with pytest.raises(FileExistsError):
        build_route_similarity_index(catalog, path)


@pytest.mark.parametrize("target", ["CCC(OC)C", "CC[C@H](OC)C", "CC[C@@H](OC)C"])
def test_exact_target_graph_excluded_even_for_unspecified_stereo(tmp_path, catalog, target):
    path = tmp_path / "index.sqlite"
    report = build_route_similarity_index(catalog, path)
    result = search_route_candidates(path, target, expected_route_catalog_sha256=report["route_catalog_sha256"])
    assert result["excluded_exact_count"] == 1
    assert all(r["route_id"] != "US_CHIRAL_0" and not r["same_scaffold"] for r in result["candidates"])


def test_legacy_requalification_and_tree_consistency(tmp_path, catalog):
    wrapper = _wrapper()
    wrapper["raw_route"]["subtrees"][0]["reactions"][0]["reaction_smiles"] = (
        "[NH3:1].[OH2:2]>>[CH3:1][OH:2]"
    )
    with sqlite3.connect(catalog) as db:
        old = json.loads(db.execute("SELECT payload FROM metadata").fetchone()[0])
        old.pop("route_curation_policy")
        db.execute("UPDATE metadata SET payload=?", (json.dumps(old),))
        db.execute("UPDATE routes SET source=? WHERE id='US_TEST_0'", (zlib.compress(json.dumps(wrapper).encode()),))
        db.execute("UPDATE routes SET tree=(SELECT tree FROM routes WHERE id='US_A_0') WHERE id='US_B_0'")
    report = build_route_similarity_index(catalog, tmp_path / "index.sqlite")
    assert report["historical_requalification"]
    assert report["excluded"]["mapped_element_or_isotope_mismatch"] == 1
    assert report["excluded"]["incompatible_tree"] == 1
    assert report["indexed_route_count"] == 2


def test_catalog_binding_and_incomplete_index_fail_closed(tmp_path, catalog):
    path = tmp_path / "index.sqlite"
    report = build_route_similarity_index(catalog, path)
    digest = report["route_catalog_sha256"]
    with pytest.raises(ValueError, match="different route catalog"):
        search_route_candidates(path, "CCO", expected_route_catalog_sha256="0" * 64)
    with pytest.raises(ValueError, match="connected"):
        search_route_candidates(path, "CCO.C", expected_route_catalog_sha256=digest)
    with pytest.raises(ValueError, match="limit"):
        search_route_candidates(path, "CCO", expected_route_catalog_sha256=digest, limit=True)
    with sqlite3.connect(path) as db:
        db.execute("DELETE FROM targets WHERE route_id='US_A_0'")
    with pytest.raises(ValueError, match="Incomplete"):
        search_route_candidates(path, "CCO", expected_route_catalog_sha256=digest)
