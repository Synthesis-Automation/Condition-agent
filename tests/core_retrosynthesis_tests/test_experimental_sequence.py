"""Document navigation from a source hit, including branches and evidence gaps."""

import sqlite3
from contextlib import closing

import pytest

from condition_recommender.processed_catalog import ProcessedCatalog, build_processed_catalog
from condition_recommender.record_storage import write_object_records
from core_retrosynthesis import experimental_sequence as seq


def _row(oid, reaction, **changes):
    return {
        "observation_id": oid, "reaction_id": "id-" + oid, "reference_id": "ref",
        "reference_identity": {"doi": "10.0000/example"}, "source_dataset": "test",
        "source_row_number": 12, "admission_tier": "review", "source": {},
        "reaction_smiles": reaction, **changes,
    }


def _catalog(folder, *rows):
    data = folder / "data.jsonl"
    with data.open("w", encoding="utf-8") as stream:
        write_object_records(stream, list(rows))
    path = folder / "index.sqlite"
    build_processed_catalog(data, path)
    return path


def _trace(path, **args):
    return seq.trace_experimental_sequence(evidence_catalog=path, observation_id="seed", **args)


def test_trace_keeps_a_rejected_gap_between_two_exact_handoffs(tmp_path):
    path = _catalog(
        tmp_path, _row("seed", "CC1CC1>>OC1CC1"),
        _row("earlier", "[Br:4][CH2:1][CH2:2][CH2:3][Br:5]>>[CH2:1]1[CH2:2][CH2:3]1",
             source={"experimental_procedure": "Example 3. " + "X" * 650}, yield_pct=41),
        _row("gap", "C1CC1>>NC1CC1", admission_tier="rejected", admission_reasons=["missing_input"]),
        _row("later", "NC1CC1>>CC1CC1"),
    )
    result = _trace(path)
    assert result == _trace(path)
    branch, = result["paths"]
    assert branch["status"] == "contains_gap" and branch["gap_count"] == 1
    assert branch["strategic_steps"] == [1] and result["warnings"]
    ring, gap, later = branch["steps"]
    assert ring["role"] == "ring_construction" and ring["formed_bonds"] == [[0, 2]]
    assert ring["procedure_truncated"] and len(ring["procedure_excerpt"]) == 600
    assert ring["yield_pct"] == 41 and gap["yield_pct"] is None
    assert gap["role"] == "gap" and gap["admission_reasons"] == ["missing_input"]
    assert later["role"] == "unresolved" and later["formed_bonds"] == []
    partial = _trace(path, max_depth=2)
    assert partial["stop_reason"] == "depth_limit"
    assert partial["paths"][0]["strategic_steps"] == []


def test_strategic_fragment_join_requires_two_substantial_suppliers(tmp_path):
    path = _catalog(
        tmp_path, _row("seed", "CCCCCC.CCCC>>CCCCCCCCCC"),
        _row("large", "[CH3:1][CH2:2][CH2:3][Br:7].[CH3:6][CH2:5][CH2:4][Cl:8]"
             ">>[CH3:1][CH2:2][CH2:3][CH2:4][CH2:5][CH3:6]"),
        _row("small", "[CH3:1][CH2:2][CH2:3][Br:7].[CH3:4][Cl:8]>>[CH3:1][CH2:2][CH2:3][CH3:4]"),
    )
    result = _trace(path)
    assert [b["steps"][0]["role"] for b in result["paths"]] == ["fragment_join", "other"]
    assert result["paths"][0]["steps"][0]["formed_bonds"] == [[2, 3]]
    assert _trace(path, limit=1)["stop_reason"] == "path_limit"
    assert _trace(path, precursor_smiles="CCCC")["paths"][0]["strategic_steps"] == []
    with pytest.raises(ValueError, match="exact isomeric reactant"):
        _trace(path, precursor_smiles="CC")


def test_exact_stereo_and_one_publication_no_agent_or_cycle_links(tmp_path):
    path = _catalog(
        tmp_path, _row("seed", "C[C@H](O)F>CCN>CC(F)=O"),
        _row("yes", "CCC>>F[C@@H](O)C"), _row("antipode", "CCCl>>C[C@@H](O)F"),
        _row("unspecified", "CCBr>>CC(O)F"), _row("different", "CCBr>>C[C@H](O)F", reference_id="other"),
        _row("conflict", "CCBr>>C[C@H](O)F", reference_identity={"doi": "10.0000/wrong"}),
        _row("cycle", "CC(F)=O>>CCC"), _row("middle", "CCBr>>CCN"),
        _row("salt", "CCCC>>CCC.[Na+]"), _row("same", "CCC.C>>CCC"),
    )
    result = _trace(path)
    branch, = result["paths"]
    only, = branch["steps"]
    assert only["observation_id"] == "yes"
    assert result["exclusions"] == {
        "invalid_or_multipart_product": 1, "unchanged_product": 1, "conflicting_source": 1, "cycle": 1,
    }
    with pytest.raises(ValueError, match="exact_target_occurrence"):
        _trace(path, target_smiles="C[C@@H](F)O")


@pytest.mark.parametrize(("changes", "reason"), [
    ({"yield_pct": 0.0}, "reported_zero"),
    ({"outcome_status": "reported_trace"}, "reported_trace"),
    ({"source": {"source_transfer_blocked": True}}, "source_transfer_blocked"),
    ({"reaction_smiles": "[CH3:1][CH2:2][Br:3]>>[CH3:1][CH2:2][OH:4]"}, "product_atom_without_reactant_source"),
])
def test_conflict_or_nonproductive_observation_can_only_locate_an_experiment(tmp_path, changes, reason):
    row = _row("step", "CCBr>>CCO")
    row.update(changes)
    path = _catalog(tmp_path, _row("seed", "CCO>>CCOC"), row)
    step, = _trace(path)["paths"][0]["steps"]
    assert step["role"] == "gap" and reason in step["gap_reasons"] and step["formed_bonds"] == []


def test_limits_duplicate_preparations_and_target_exclusion(tmp_path, monkeypatch):
    path = _catalog(
        tmp_path, _row("seed", "CCO>>CCOC"), _row("a", "CCBr>CCCN>CCO"),
        _row("b", "CCCl>>CCO"), _row("c", "CCI>>CCO"),
    )
    catalog = ProcessedCatalog(path)
    rows, capped = catalog.reference_reactions("ref", limit=2)
    assert capped and [oid for oid, rxn in rows] == ["a", "b"]
    result = _trace(path, target_smiles="NCCC")
    assert result["exclusions"]["exact_target_occurrence"] == 1
    assert result["returned_count"] == 2
    monkeypatch.setattr(seq, "_MAX_EDGES", 1)
    assert _trace(path)["stop_reason"] == "edge_limit"
    monkeypatch.setattr(seq, "_MAX_RECORDS", 1)
    result = _trace(path)
    assert result["stop_reason"] == "reference_limit" and result["seed"]["observation_id"] == "seed"


def test_rejects_missing_citations_bad_indices_and_bad_contract_values(tmp_path):
    path = _catalog(tmp_path, _row("seed", "CCO>>CCOC", reference_identity={}))
    with pytest.raises(ValueError, match="DOI or patent"):
        _trace(path)
    with pytest.raises(ValueError, match="Unknown observation"):
        seq.trace_experimental_sequence(evidence_catalog=path, observation_id="absent")
    for args in ({"max_depth": True}, {"limit": 7}, {"target_smiles": "C.C"}):
        with pytest.raises(ValueError):
            _trace(path, **args)
    with closing(sqlite3.connect(path)) as db:
        db.execute("UPDATE observations SET reaction_id='wrong'")
        db.commit()
    with pytest.raises(ValueError, match="Inconsistent source identity"):
        ProcessedCatalog(path).reference_reactions("ref")
