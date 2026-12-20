"""Compact previews preserve warnings, source scope and the original evidence."""

from copy import deepcopy

import pytest

from chem_coworker.scientific_workspace.views.compact_calls import render_call
from reactive_taxonomy import audit_target, compare_molecules, featurize_reaction


def _call(operation: str, result: dict) -> dict:
    return {"operation": operation, "execution_status": "completed", "result": result}


def test_disconnection_page_keeps_source_scope_and_selectivity_warnings() -> None:
    payload = _call("disconnect_target", {
        "strategies": [
            {"strategy_rank": 1, "representative": {"precursor_smiles": "CCO"}},
            {"strategy_rank": 2, "independent_reference_support": 244,
             "returned_realization_count": 1, "total_realization_count": 8, "representative": {
                 "precursor_smiles": "CCBr.N", "independent_reference_support": 17,
                 "selectivity_warnings": [{"code": "POSSIBLE_SITE_COMPETITION", "detail": "x" * 10000}],
             }},
        ],
        "search_diagnostics": {"budget_limited": True},
    })
    original = deepcopy(payload)
    text = render_call(payload, columns=["precursors", "template_refs"], offset=1, limit=1)
    assert "2-2 of 2" in text and "budget_limited=True" in text
    assert "2 | CCBr.N | 17 | POSSIBLE_SITE_COMPETITION" in text
    assert "1/8 realizations" in text and "244" not in text and "CCO" not in text
    assert "244" in render_call(payload, columns=["strategy_refs"])
    assert payload == original and len(text) < 500
    with pytest.raises(ValueError):
        render_call(payload, columns=["unrecognized"])


def test_molecular_and_reaction_analysis_keep_coordinate_scope() -> None:
    molecule = render_call(_call("analyze_molecule", audit_target("N[C@@H](C)C(=O)O").to_dict()))
    assert "C3H7NO2" in molecule and "component_local_in_canonical_smiles" in molecule
    assert "reactive_sites" in molecule and "motifs" in molecule
    result = featurize_reaction("CCBr.CN>>CCNC").to_dict()
    text = render_call(_call("analyze_reaction", result))
    assert "formed" in text and "broken" in text and "Br reactant.0.2" in text
    assert "zero-based" in text and "INFERRED_GLOBAL_ATOM_CORRESPONDENCE" in text
    assert "local_environment_id" not in text
    comparison = compare_molecules("CCBr", "CCCl").to_dict()
    comparison.update(search_timed_out=True, alignments_truncated=True, alignment_ambiguous=True)
    text = render_call(_call("compare_molecules", comparison))
    assert "search_timed_out=True" in text and "alignments_truncated=True" in text
    assert "alignment_ambiguous=True" in text and "left_only" in text


def test_captured_passage_preserves_literal_match_and_original_search_scope() -> None:
    source = {
        "schema_version": "literature_source.v1", "source_url": "https://example.org/article",
        "title": "Article", "retrieval_status": "completed", "claim_support": "not_assessed",
        "extraction": {"status": "partial_text_limit", "limitations": ["OCR absent"], "text": "a" * 10000},
    }
    text = render_call(source)
    assert "partial_text_limit" in text and "not_assessed" in text and "OCR absent" in text
    assert len(text) < 550
    excerpt = render_call({"schema_version": "literature_excerpt.v1", "text": "step 4",
                           "location": {"start": 103, "end": 109}, "claim_support": "not_assessed"})
    assert "step 4" in excerpt and "start=103" in excerpt and "not_assessed" in excerpt
    result = _call("search_captured_sources", {
        "scope": "captured_text_only", "total": 16, "offset": 4, "next_offset": 5,
        "matches": [{"query": "amine", "source_ref": "sha256:example", "start": 70, "match_start": 270,
                     "text": "z" * 200 + "amine salt" + "x" * 400, "claim_support": "not_assessed"}],
    })
    text = render_call(result)
    assert "amine salt" in text and "270" in text and "sha256:example" in text
    assert "total=16" in text and "next_offset=5" in text and "not_assessed" in text
    assert "x" * 200 not in text


def test_errors_and_generic_overview_do_not_dump_raw_results() -> None:
    text = render_call({"operation": "disconnect_target", "execution_status": "error",
                        "error": {"type": "FileNotFoundError", "message": "Missing index"}})
    assert "FileNotFoundError" in text and "Missing index" in text and "No completed result" in text
    text = render_call(_call("other", {
        "status": "partial", "warnings": ["CHECK_SOURCE"], "candidate_truncated": True,
        "nested": {"raw": "not shown"}, "details": [{"raw": "not shown"}], "count": 0,
    }))
    assert "CHECK_SOURCE" in text and "candidate_truncated" in text
    assert "count | 0" in text and "not shown" not in text and "raw" not in text
    with pytest.raises(ValueError):
        render_call(_call("other", {}), limit=True)
