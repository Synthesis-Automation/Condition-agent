"""A component trace follows supplied maps within steps and exact graphs across steps."""

from pathlib import Path

import pytest

from core_retrosynthesis import source_origins as origins
from tests.core_retrosynthesis_tests.test_route_step_search import _build, _search


METHANOL = "[CH3:1][Br:2].[OH2:3]>>[CH3:1][OH:3]"


def test_single_step_maps_to_written_product_and_distinguishes_coproduct():
    trace = origins.trace_source_origins(METHANOL + ".[BrH:2]", "OC", observation_id="obs")
    assert trace["scope"] == "single_step" and trace["status"] == "complete"
    step, = trace["steps"]
    assert step["observation_id"] == "obs"
    assert step["product_bonds"] == [[0, 1]]
    assert step["inputs"] == [
        {"component": 0, "smiles": "CBr", "product_atoms": [1], "prior_step": None},
        {"component": 1, "smiles": "O", "product_atoms": [0], "prior_step": None},
    ]


@pytest.mark.parametrize(("reaction", "product", "warning"), [
    ("CBr.O>>CO", "CO", "incomplete_atom_mapping"),
    (METHANOL, "CN", "indexed_step_product_mismatch"),
    ("[CH3:1][Br:2].[OH2:1]>>[CH3:1][OH:3]", "CO", "duplicate_reactant_atom_map"),
    ("[CH3:1][Br:2].[NH3:3]>>[CH3:1][OH:3]", "CO", "mapped_element_or_isotope_mismatch"),
    ("[CH3:1][CH2:2][OH:3]>>[CH3:2][CH:1]=[O:3]", "CC=O", "conflicting_map_center"),
    ("[CH3:1][Br:2].[OH2:3]>[ClH:1]>[CH3:1][OH:3]", "CO", "conflicting_agent_map"),
    ("[CH3:1][OH:2].[CH3:3][OH:4]>>[CH3:1][OH:2].[CH3:3][OH:4]", "CO",
     "missing_or_ambiguous_product_component"),
])
def test_unresolved_assignments_never_supply_input_evidence(reaction, product, warning):
    trace = origins.trace_source_origins(reaction, product, observation_id="obs")
    assert trace["status"] == "unresolved" and not trace["steps"]
    assert trace["warnings"] == [f"step_1:{warning}"]


def test_route_integration_follows_both_branches_and_omits_lost_join(tmp_path: Path):
    paths = _build(tmp_path)
    card, = _search(paths, "CCOCC", "COC")["constructions"]
    trace = card["source_origins"]
    assert trace["scope"] == "route" and trace["status"] == "complete"
    assert trace["warnings"] == []
    root, first, second = trace["steps"]
    assert (root["observation_id"], root["product_bonds"]) == ("obs-root", [[1, 2]])
    assert root["inputs"] == [
        {"component": 0, "smiles": "CO", "product_atoms": [2, 3], "prior_step": 1},
        {"component": 1, "smiles": "CCBr", "product_atoms": [0, 1], "prior_step": 2},
    ]
    assert (first["observation_id"], first["product_bonds"]) == ("obs-methanol", [[2, 3]])
    assert (second["observation_id"], second["product_bonds"]) == ("obs-ethyl_bromide", [])
    assert [row["product_atoms"] for row in first["inputs"]] == [[3], [2]]
    assert second["inputs"] == [
        {"component": 0, "smiles": "CCO", "product_atoms": [0, 1], "prior_step": None},
    ]
    assert card["product_bonds"] == [[1, 2]]
    internal, = _search(paths)["constructions"]
    assert [s["step"] for s in internal["source_origins"]["steps"]] == [2]


def _route(product, *steps):
    def source(n):
        mapped, prior, *joined = steps[n - 1]
        return f"obs-{n}", mapped, joined[0] if joined else mapped, prior

    return origins._trace(len(steps), product, source, route=True)


def test_trace_three_steps_renumbers_every_intermediate_without_map_number_carryover(monkeypatch):
    steps = [
        ("[Br:1][CH2:2][CH2:3][Br:4].[OH2:5]>>[OH:5][CH2:2][CH2:3][Br:4]", {}),
        ("[OH:7][CH2:8][CH2:9][Br:10].[NH3:11]>>[NH2:11][CH2:9][CH2:8][OH:7]", {"OCCBr": [1]}),
        ("[NH2:7][CH2:8][CH2:9][OH:10].[CH3:11][Br:12]>>[CH3:11][NH:7][CH2:8][CH2:9][OH:10]",
         {"NCCO": [2]}),
    ]
    trace = _route("CNCCO", *steps)
    assert trace["status"] == "complete"
    assert [step["product_bonds"] for step in trace["steps"]] == [[[0, 1]], [[1, 2]], [[3, 4]]]
    assert trace["steps"][-1]["inputs"][-1]["product_atoms"] == [4]
    monkeypatch.setattr(origins, "_MAX_STEPS", 2)
    limited = _route("CNCCO", *steps)
    assert limited["status"] == "partial" and len(limited["steps"]) == 2
    assert "step_1:step_or_cycle_limit" in limited["warnings"]


def test_symmetric_methyl_groups_are_unresolved_but_invariant_atoms_still_trace(monkeypatch):
    steps = [
        ("[CH3:9][CH:10]([CH3:11])[Br:12].[OH2:13]>>[CH3:9][CH:10]([CH3:11])[OH:13]", {}),
        ("[CH3:1][CH:2]([CH3:3])[OH:4].[CH3:5][Br:6]>>[CH3:1][CH:2]([CH3:3])[O:4][CH3:5]",
         {"CC(C)O": [1]}),
    ]
    result = _route("COC(C)C", *steps)
    assert result["status"] == "partial"
    assert result["warnings"] == ["step_1:ambiguous_intermediate_atoms"]
    hit, prior = result["steps"]
    assert hit["inputs"][0]["unresolved_product_atoms"] == [3, 4]
    assert prior["product_bonds"] == [[1, 2]]
    assert [c["product_atoms"] for c in prior["inputs"]] == [[2], [1]]
    monkeypatch.setattr(origins, "_MAX_ALIGNMENTS", 1)
    limited = _route("COC(C)C", *steps)
    assert limited["warnings"] == ["step_1:alignment_limit"]
    assert len(limited["steps"]) == 1


def test_consistency_check_compares_origins_even_when_formed_bonds_agree():
    reaction = "[CH3:1][Br:2].[OH2:3].[OH-:4]>>[CH3:1][OH:3]"
    reordered = "[OH2:7].[OH-:8].[CH3:5][Br:6]>>[CH3:5][OH:7]"
    assert _route("CO", (reaction, {}, reordered))["status"] == "complete"
    conflicted = _route("CO", (reaction, {}, reordered.replace("[OH:7]", "[OH:8]")))
    assert conflicted["status"] == "unresolved"
    assert conflicted["warnings"] == ["step_1:conflicting_input_assignments"]
    assert not conflicted["steps"]


def test_unresolved_upstream_record_preserves_hit_and_stops_before_gap():
    reaction = "[CH3:1][OH:2].[CH3:3][Br:4]>>[CH3:1][O:2][CH3:3]"
    result = _route("COC", (METHANOL, {}, "CBr.O>>CO"), (reaction, {"CO": [1]}))
    assert result["status"] == "partial"
    assert result["warnings"] == ["step_1:incomplete_atom_mapping"]
    hit, = result["steps"]
    assert hit["product_bonds"] == [[1, 2]]


def test_duplicate_reactant_occurrences_cannot_choose_a_unique_prior():
    reaction = "[CH3:1][OH:2].[CH3:3][OH:4]>>[CH3:1][O:2][CH3:3]"
    result = _route("COC", (METHANOL, {}), (reaction, {"CO": [1]}))
    assert result["status"] == "partial"
    assert result["warnings"] == ["step_2:ambiguous_input_occurrence"]
    hit, = result["steps"]
    assert all(c["unresolved_product_atoms"] == c["product_atoms"] for c in hit["inputs"])
