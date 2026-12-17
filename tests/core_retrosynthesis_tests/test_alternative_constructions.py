"""Check the evidence boundary between scaffold and multistep search."""

from pathlib import Path

import pytest

from core_retrosynthesis import alternative_constructions as search


def _example(**fields):
    card = {
        "observation_id": "a", "citation": "paper-a", "product_smiles": "C1CN1",
        "reactants_smiles": "NCCBr", "product_bonds": [[0, 2]],
        "target_bond_options": [[[1, 3]], [[2, 3]]],
    }
    return {**card, **fields}


def _pool(fragments, routes=(), history=None):
    region = search._region("N1CC1C", "C1CN1", history)
    return search._pool(region, {"fragments": {"constructions": fragments},
                                 "routes": {"constructions": routes}}, 3)


def test_symmetry_is_one_pattern_and_either_known_placement_excludes_it():
    chosen, _ = _pool([_example()])
    assert [r["target_bond_options"] for r in chosen] == [[[[0, 1]], [[0, 2]]]]
    for i in [1, 2]:
        chosen, omitted = _pool([_example()], history=[[[i, 0]]])
        assert not chosen and omitted == {"known_construction": 1}


def test_grouped_joins_with_shared_bond_survive_and_both_references_are_retained():
    first = _example(product_bonds=[[0, 2], [1, 2]], reactants_smiles="N.BrCCBr",
                     target_bond_options=[[[1, 3], [2, 3]]])
    second = {**first, "observation_id": "b", "citation": "paper-b", "route_context": {"step": 2},
              "reactants_smiles": "BrCCBr.N", "target_bond_options": [[[2, 0], [1, 0]]]}
    chosen, omitted = _pool([first], [second], [[[0, 1]]])
    assert omitted == {"repeated_reaction": 1}
    hit, = chosen
    assert hit["target_bond_options"] == [[[0, 1], [0, 2]]]
    assert hit["sources"] == ["fragments", "routes"] and hit["route_context"]["step"] == 2
    assert (hit["observation_id"], hit["citation"]) == ("b", "paper-b")
    assert {r["citation"] for r in hit["supporting_records"]} == {"paper-a", "paper-b"}
    assert not _pool([first], [second], [[[0, 2], [1, 0]]])[0]


@pytest.mark.parametrize("conflict", [
    {"observation_id": "another", "target_bond_options": [[[0, 2]]]},
    {"reactants_smiles": "NCCI", "target_bond_options": [[[0, 1]], [[0, 2]]]},
])
def test_conflicting_projection_or_reused_observation_is_withheld(conflict):
    assert _pool([_example()], [_example(**conflict)]) == ([], {"conflicting_evidence": 2})


def test_rejects_leakage_partial_mapping_and_missing_provenance():
    chosen, omitted = _pool([
        _example(product_smiles="C[C@H]1CN1"), _example(reactants_smiles="Cl.CC1CN1"),
        _example(citation=""), _example(warnings=["PARTIAL_ATOM_MAPPING"]),
    ])
    assert not chosen
    assert omitted == {"missing_reference": 1, "partial_mapping": 1, "target_connectivity": 2}


def test_pattern_evidence_kept_separate_from_selected_reaction():
    second = _example(observation_id="b", citation="other", reactants_smiles="NCCI",
                      target_bond_options=[[[0, 1]], [[0, 2]]])
    chosen, omitted = _pool([_example()], [second])
    card, = chosen
    assert omitted == {"same_pattern": 1}
    assert card["pattern_sources"] == ["fragments", "routes"]
    assert len(card["sources"]) == len(card["supporting_records"]) == 1
    assert card["citation"] == card["supporting_records"][0]["citation"]


def test_acyclic_amine_formation_does_not_support_an_amide():
    region = search._region("CC(=O)N", "CN", None)
    card = _example(reactants_smiles="CBr.N", product_smiles="CN",
                    product_bonds=[[0, 1]], target_bond_options=[[[1, 3]]])
    assert search._pool(region, {"routes": {"constructions": [card]}}, 2) == (
        [], {"incompatible_acyclic_context": 1},
    )


def test_prior_routes_are_not_merged_and_unknown_positions_are_not_invented():
    region = search._region("N1CC1C", "C1CN1", None, [[[2, 0]], [[0, 1]]])
    hit = _example(product_bonds=[[0, 2], [1, 2]], reactants_smiles="N.BrCCBr",
                   target_bond_options=[[[1, 3], [2, 3]]],
                   _mapped_reaction="[NH3:3].[Br:4][CH2:1][CH2:2][Br:5]>>[CH2:1]1[CH2:2][NH:3]1")
    cards, _ = search._pool(region, {"fragments": {"constructions": [hit]}}, 3)
    review = cards[0]["origin_review"]
    assert review["comparison"] == "different_joins"
    assert review["scope"] == "single_step" and review["trace_status"] == "complete"
    only, = review["projections"]
    assert only["precursor_groups"] == [
        {"step": 1, "component": 0, "target_atoms": [0]},
        {"step": 1, "component": 1, "target_atoms": [1, 2]},
    ]
    assert not only["unresolved_target_atoms"]
    assert "_mapped_reaction" not in str(cards)


def test_ring_carbonyl_mismatch_is_visible_even_when_projection_is_ambiguous():
    region = search._region("CC1CC1", "C1CC1", None)
    card = _example(product_smiles="O=C1CC1", product_bonds=[[1, 2]],
                    reactants_smiles="O=CCCBr",
                    target_bond_options=[[[1, 2]], [[1, 3]], [[2, 3]]])
    cards, _ = search._pool(region, {"routes": {"constructions": [card]}}, 3)
    review = cards[0]["origin_review"]
    assert review["comparison"] == "unresolved" and cards[0]["needs_comparison_review"]
    assert review["ring_carbonyl_context"] == "different"
    assert len(review["projections"]) == 6
    for option in review["projections"]:
        assert len(option["ring_carbonyl_differences"]) == 1
        assert option["unresolved_target_atoms"] == [1, 2, 3]


def test_competing_ring_origin_keeps_supplied_record_and_flags_uncertainty():
    region = search._region("OC1CO1", "C1CO1", None)
    card = _example(product_smiles="C1CO1", product_bonds=[[0, 2]],
                    reactants_smiles="OCCO", target_bond_options=[[[1, 3]], [[2, 3]]],
                    _mapped_reaction="[OH:9][CH2:1][CH2:2][OH:3]>>[CH2:1]1[CH2:2][O:3]1")
    cards, _ = search._pool(region, {"routes": {"constructions": [card]}}, 3)
    review = cards[0]["origin_review"]
    assert review["comparison"] == "unresolved" and cards[0]["needs_comparison_review"]
    assert review["competing_origins"] == [
        {"assigned_map": 3, "anchor_map": 1, "lost_neighbor_map": 9, "product_atom": 2},
    ]
    assert review["trace_status"] == "complete"
    assert len(review["projections"]) == 2
    with pytest.raises(ValueError, match="known_route_joins"):
        search._region("OC1CO1", "C1CO1", None, [[[0, 1]]])


@pytest.mark.parametrize(("warning", "uncertain", "complete"), [
    ("step_1:ambiguous_intermediate_atoms", [0, 2], True),
    ("step_1:ambiguous_intermediate_atoms", [0, 1], False),
    ("step_1:conflicting_input_assignments", [0, 2], False),
])
def test_symmetric_positions_outside_the_selected_ring_preserve_invariant_trace(warning, uncertain, complete):
    region = search._region("NC1(C)CN1", "C1CN1", None, [[[1, 4]]])
    trace = {
        "status": "partial", "scope": "route", "warnings": [warning],
        "steps": [{"step": 2, "observation_id": "a", "product_bonds": [[1, 4]], "inputs": [
            {"component": 0, "smiles": "CC(C)(Br)CN", "prior_step": None, "product_atoms": list(range(5)),
             "unresolved_product_atoms": uncertain},
        ]}],
    }
    hit = _example(product_smiles="CC1(C)CN1", reactants_smiles="CC(C)(Br)CN",
                   product_bonds=[[1, 4]], target_bond_options=[[[1, 4]], [[3, 4]]],
                   source_origins=trace)
    cards, _ = search._pool(region, {"routes": {"constructions": [hit]}}, 3)
    review = cards[0]["origin_review"]
    assert review["trace_status"] == "partial" and warning in review["warnings"]
    assert review["all_core_atoms_traced"] is complete
    assert review["comparison"] == "unresolved"  # two placements, only one known


@pytest.mark.parametrize(("target", "core", "known"), [
    ("C[NH2:1]", "CN", None), ("CN.H", "CN", None), ("N1CC1", "CN", None),
    ("CCN", "CC text", None), ("CCN", "CC", [[[1, 2]]]), ("CCN", "CCN", [[[2, 0]]]),
    ("CCN", "CCN", [[[False, 1]]]), ("CCN", "CCN", [[[0, 1], [1, 0]]]),
    ("CCN", "CCN", [[]]), ("CCCC", "CC", [[[0, 1], [2, 3]]]),
])
def test_invalid_history_or_region_fails_before_index_access(target, core, known):
    with pytest.raises(ValueError):
        search.find_alternative_constructions(
            target_smiles=target, core_smiles=core, known_constructions=known,
            index_path="", route_step_index="", route_catalog="", evidence_catalog="",
            expected_route_catalog_sha256="",
        )


def test_partial_sources_preserve_deadline_and_coverage(monkeypatch):
    class Session:
        index_path = Path("example")
        manifest = {"index_id": "index"}
        def ensure_open(self):
            pass

        def load_library(self):
            pass

    timer = iter([0, 91, 91])
    monkeypatch.setattr(search, "monotonic", lambda: next(timer))
    monkeypatch.setattr(search, "search_route_constructions", lambda **kw: {
        "search_status": "partial", "stop_reason": "pattern_limit", "constructions": [],
    })
    result = search.find_alternative_constructions(
        target_smiles="CCN", core_smiles="CN", index_path="example",
        route_step_index="", route_catalog="", evidence_catalog="",
        expected_route_catalog_sha256="", _session=Session(),
    )
    assert result["search_status"] == "partial"
    assert result["stop_reason"] == "pattern_limit,deadline"
    assert not result["constructions"] and result["warnings"]
