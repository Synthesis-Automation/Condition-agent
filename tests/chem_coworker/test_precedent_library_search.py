"""Exercise the recorded Python library against real fragment and observation indexes."""

from dataclasses import asdict
from pathlib import Path

import pytest

from chem_coworker.scientific_workspace import ScientificWorkspace
from condition_recommender.fragment_index import build_fragment_index
from reactive_taxonomy import featurize_reaction
from tests.chem_coworker.test_workspace_reported_experiments import _workspace
from tests.condition_recommender.test_reported_experiments import assay, catalog, source_record


ETHER = "[Br:1][CH2:2][CH3:3].[OH:4][CH3:5]>>[CH3:3][CH2:2][O:4][CH3:5]"


@pytest.fixture
def library_root(tmp_path: Path) -> Path:
    reactions = [
        ("ether", ETHER, [assay(0, "CCOC")]),
        ("alcohol", "CCOC>>CCO", []),
        ("chiral", "C[C@H](F)CCl.N>>C[C@H](F)CN", []),
    ]
    rows = []
    for oid, rxn, outcomes in reactions:
        row = source_record(oid, reaction=rxn, outcomes=outcomes)
        row["reaction_id"] = f"rxn-{oid}"
        row["reaction_observation"] = asdict(featurize_reaction(rxn).observation)
        rows.append(row)
    evidence = catalog(tmp_path, rows)
    index = tmp_path / "fragment.sqlite"
    build_fragment_index(tmp_path / "source.jsonl", index, evidence_catalog=evidence)
    return _workspace(tmp_path / "workspace", fragment_index=index, evidence_catalog=evidence).store.root


def test_molecule_pages_preserve_exact_side_and_stereochemistry(library_root: Path) -> None:
    with ScientificWorkspace.session(library_root) as w:
        library = w.precedents()
        first = library.find_molecule("COCC", limit=1)
        assert first.status == "matched" and first.truncated and first.next_offset == 1
        last = library.find_molecule("COCC", limit=1, offset=first.next_offset)
        assert last.truncated and last.next_offset is None  # The first page is outside this view.
        assert [(hit.observation_id, hit.details["matched_side"]) for hit in (*first, *last)] == [
            ("ether", "product"), ("alcohol", "reactant"),
        ]
        assert first.artifact_ref != last.artifact_ref
        assert w.store.read_artifact(last.artifact_ref)["arguments"]["offset"] == 1
        for side, expected in (("product", "ether"), ("reactant", "alcohol")):
            page = library.find_molecule("CCOC", side=side)
            assert [hit.observation_id for hit in page] == [expected]
        assert library.find_molecule("C[C@H](F)CN", side="product").status == "matched"
        for smiles in ("C[C@@H](F)CN", "CC(F)CN"):
            empty = library.find_molecule(smiles)
            assert empty.status == "not_found" and not empty and not empty.truncated


def test_bond_searches_keep_worker_evidence_and_link_source_receipts(library_root: Path) -> None:
    with ScientificWorkspace.session(library_root) as w:
        library = w.precedents()
        ready = library.prepare()
        assert ready["status"] == "ready" and ready["execution"]["session_library_loads"] == 1
        assert not ready["execution"]["library_reused"]
        warm = library.prepare()
        assert warm["execution"]["library_reused"]
        assert warm["execution"]["session_id"] == ready["execution"]["session_id"]
        substructure = library.find_substructure("COC", side="either")
        assert substructure.metadata["execution"]["library_reused"]
        assert substructure.status == "complete"
        assert {hit.observation_id for hit in substructure} == {"ether", "alcohol"}
        assert all(hit.bond_evidence is None for hit in substructure)
        formed = library.find_bond_formation("CCOC", (1, 2))
        cleaved = library.find_bond_cleavage("CCBr", (1, 2), target_smiles="CCCBr")
        retained = library.find_preserved_site("CCOC", (2, 3), side="product")
        for page, fate, side in (
            (formed, "formed", "product"), (cleaved, "broken", "reactant"),
            (retained, "preserved", "product"),
        ):
            assert page.status == "complete" and not page.truncated
            hit, = page
            assert (hit.observation_id, hit.bond_evidence) == ("ether", fate)
            assert hit.artifact_ref == page.artifact_ref
            assert page.metadata["bond_focus"]["counts"][fate] == 1
            receipt = w.store.read_artifact(page.artifact_ref)
            assert receipt["execution_status"] == "completed"
            assert receipt["operation"] == "search_fragment_precedents"
            assert receipt["arguments"]["search_side"] == side
            assert receipt["arguments"][f"required_{fate}_bond"] == page.metadata["bond_focus"]["query_atoms"]

        observations = cleaved.observations()
        assert observations.search_ref == cleaved.artifact_ref
        obs, = observations
        assert (obs.observation_id, obs.reaction_smiles, obs.yield_pct) == ("ether", ETHER, 0)
        assert obs.artifact_ref != cleaved.artifact_ref
        event = next(e for e in w.store.events() if e.artifact_ref == obs.artifact_ref)
        assert tuple(event.evidence_refs) == (cleaved.artifact_ref,)
        exact = library.find_transformation("CO.CCBr>>CCOC")
        assert exact.status == "found" and [hit.observation_id for hit in exact] == ["ether"]


def test_observation_batch_keeps_evidence_and_measurements(library_root: Path) -> None:
    w = ScientificWorkspace(library_root)
    db = w.precedents()
    assert "w.precedents()" in w.help("precedents")[0]["example"]
    with pytest.raises(RuntimeError, match="ScientificWorkspace.session"):
        db.prepare()
    batch = db.get_observations(["ether", "missing", "ether", "alcohol"])
    assert len(batch) == 2 and batch.missing_ids == ("missing",)
    first, second = batch
    assert first.yield_pct == 0 and second.yield_pct is None
    assert first.measurement_bases == ("isolated",)
    assert first.source["locator"]["source_record_id"] == "ether"
    assert first.outcomes and first.catalog_id == second.catalog_id
    assert first.downstream().status == "catalog_unavailable"
    assert first.related().observations().counts(lambda o: o.observation_id) == {"alcohol": 1, "chiral": 1}
    saved, = batch.artifact_refs
    for detailed in (False, True):
        summary = w.call_summary(saved, detailed=detailed)["result_summary"]
        assert summary["records"][0]["yield_pct"] == 0
        assert summary["records"][1]["yield_pct"] is None
        assert summary["missing_observation_ids"] == ["missing"]
    before = len(w.store.events())
    assert batch.filter(lambda o: o.yield_pct == 0).records == (first,)
    assert batch.group_by(lambda o: o.reference_id)["ref"] == batch
    assert [row["yield_pct"] for row in batch.rows()] == [0, None]
    original_map = first.products[0].GetAtomWithIdx(0).GetAtomMapNum()
    first.products[0].GetAtomWithIdx(0).SetAtomMapNum(999)
    assert first.products[0].GetAtomWithIdx(0).GetAtomMapNum() == original_map != 999
    assert len(w.store.events()) == before
    broken = first.bond_fate("reactant", 0, (0, 1))
    assert broken["status"] == "broken"
    assert w.call_summary(broken["artifact_ref"])["result_summary"]["status"] == "broken"
    with pytest.raises(KeyError):
        db.get_observation("missing")
    assert w.store.read_artifact(w.replay(saved).artifact_ref)["matches"]


def test_large_requests_are_batched_and_timeout_is_distinct_from_absence(library_root: Path) -> None:
    w = ScientificWorkspace(library_root)
    db = w.precedents()
    records = db.get_observations([*(f"absent{i}" for i in range(100)), "ether"])
    assert len(records.artifact_refs) == 2 and len(records.missing_ids) == 100
    assert len(records.records) == 1
    timeout = w.store.append("call", {
        "operation": "search_fragment_precedents", "execution_status": "timed_out",
        "result": {"counts": {"products": {"value": None}}, "hits": []},
    })
    page = db.from_search(timeout.artifact_ref)
    assert page.status == "timed_out" and page.truncated and not page
    assert page.observations().truncated
