"""Whole-reaction evidence binding, persistence and adverse report boundaries."""

from copy import deepcopy

import pytest

from condition_recommender.route_evidence import RecordedLookup, collect_route_evidence
from condition_recommender.reported_experiments import lookup_reported_experiments
from tests.condition_recommender.test_reported_experiments import assay, catalog, source_record


RX = "CCBr.O>>CCO"


def test_reject_mislabelled_lookup_receipt(tmp_path):
    db = catalog(tmp_path, [source_record("obs", outcomes=[assay(70)])])
    other = "CCCl.O>>CCO"
    receipt = RecordedLookup("ref", other, lookup_reported_experiments(RX, db).to_dict())
    with pytest.raises(ValueError, match="does not match"):
        collect_route_evidence("CCO", [route("a", other)], lookups=(receipt,))


def route(name, step=RX, *claims):
    return {"route_id": name, "reactions": [step], "evidence": list(claims)}


def citation(**changes):
    return {"step": 1, "reaction_smiles": RX, "url": "https://example.org/patent", "locator": "3a", **changes}


def test_share_only_exact_materials_and_never_promote_the_shared_recipe():
    a = route("a", RX, citation())
    b = route("b", "O.CCBr>O>OCC")
    c = route("c", "CCCl.O>>CCO")
    d = route("d", "O.O.CCBr>>CCO")
    e = route("e", "O.[13CH3]CBr>>CCO")
    data = collect_route_evidence("OCC", [a, b, c, d, e])
    assert len(data["groups"]) == 4 and data["ranking"] == "not_performed"
    assert data["experimental_feasibility"] == "not_established"
    positions = [p for g in data["groups"] for p in g["positions"]]
    assert [p["pointer"] for p in positions] == ["direct", "shared", "none", "none", "none"]
    assert positions[1]["reaction_smiles"] == b["reactions"][0]
    assert data["citations"][0]["assessment"] == "lead"


def test_repeated_publications_are_review_links_and_mixed_claims_survive():
    claim = citation(assessment="support", scope="exact", observed="Product isolated", experiment_id="run1")
    counter = citation(assessment="adverse", scope="exact", observed="Reported trace", locator="3b")
    repeat = {**claim, "origin": "review", "url": "https://example.org/translation"}
    analogue = citation(assessment="adverse", scope="analogue", observed="Related compound only")
    group, = collect_route_evidence("CCO", [
        route("a", RX, claim, counter, claim), route("b", RX, repeat, analogue),
    ])["groups"]
    assert group["citation_indices"] == [0, 1, 2, 3]
    assert group["adverse_indices"] == [1, 3]
    assert group["mixed_exact_claims"]
    assert group["linked_reports"] == [[0, 2]]
    assert group["repeated_locators"] == [[0, 3]]
    group, = collect_route_evidence("CCO", [route("a", RX, claim, analogue)])["groups"]
    assert not group["mixed_exact_claims"] and group["adverse_indices"] == [1]


def test_edits_follow_previously_bound_graph_and_keep_bad_claims_unmatched():
    stale = citation(reaction_smiles="CCCl.O>>CCO")
    first = collect_route_evidence("CCO", [route("a", RX, citation(), stale)])
    frozen = deepcopy(first)
    changed = collect_route_evidence("CCO", [route("a", stale["reaction_smiles"])], previous=first)
    assert changed["groups"][0]["positions"][0]["pointer"] == "none"
    assert changed["unmatched"] == first["unmatched"] and changed["detached_citation_indices"] == [0]
    again = collect_route_evidence("CCO", [route("b")], previous=changed)
    assert again["groups"][0]["positions"][0]["pointer"] == "shared"
    assert again["citations"][0]["route_id"] == "a"
    assert frozen == first
    with pytest.raises(ValueError, match="exact target"):
        collect_route_evidence("CCN", [route("a", "CCBr.N>>CCN")], previous=first)


def test_invalid_or_stale_claim_never_attaches_to_another_step():
    data = collect_route_evidence("CCO", [
        route("a", RX, citation(step=2), citation(reaction_smiles="CCO>>CCBr.O"),
              citation(product_bonds=[[0, 1]]), citation(reaction_smiles="CCBr..O>>CCO")),
    ])
    assert not data["citations"]
    assert len(data["unmatched"]) == 4 and data["unmatched"][2]["reason"] == "construction_mismatch"
    assert data["groups"][0]["positions"][0]["pointer"] == "none"


def test_conflicting_maps_quarantined_but_partial_reactions_retain_warnings():
    bad = "[CH3:1][CH2:2][CH2:3][OH:4]>>[CH3:3][CH2:2][CH:1]=[O:4]"
    result = collect_route_evidence("CCC=O", [
        route("bad", bad, citation(reaction_smiles=bad)), route("plain", "CCCO>>CCC=O"),
    ])
    assert "SUPPLIED_MAPPING_CONFLICT" in result["unresolved_positions"][0]["query_warnings"]
    assert result["unmatched"] and result["groups"][0]["positions"][0]["pointer"] == "none"
    a = collect_route_evidence("CCO", [route("a", "O.[CH3:1]CBr>>CCO")])
    assert a["groups"][0]["positions"][0]["query_warnings"] == ["PARTIAL_ATOM_MAPPING"]


def test_changed_atom_origin_with_same_materials_holds_bond_claim_for_review():
    rx = "[CH3:1][C:2](=[O:3])[OH:4].[CH3:5][OH:6]>>[CH3:1][C:2](=[O:3])[O:6][CH3:5]"
    changed = rx.replace("[O:6]", "[O:4]")
    claim = citation(reaction_smiles=rx, product_bonds=[[1, 2]])
    first = collect_route_evidence("COC(C)=O", [route("a", rx, claim)])
    saved = collect_route_evidence("COC(C)=O", [
        route("a", changed), route("b", rx), route("c", changed),
    ], previous=first)
    group, = saved["groups"]
    assert group["citation_indices"] == [0]
    a, b, c = group["positions"]
    assert a["own_citation_indices"] == [] and a["pointer"] == c["pointer"] == "none"
    assert a["construction_mismatch_indices"] == c["construction_mismatch_indices"] == [0]
    assert b["applicable_citation_indices"] == [0] and b["pointer"] == "shared"
    stale = dict(claim, reaction_smiles=changed)
    new = collect_route_evidence("COC(C)=O", [route("a", rx, stale)])
    assert not new["citations"] and new["unmatched"][0]["reason"] == "construction_mismatch"


def test_stereo_and_enhanced_group_are_part_of_graph_identity():
    drafts = [route(str(i), x + ">>CCO") for i, x in enumerate(
        ["F[C@H](Br)Cl", "F[C@@H](Br)Cl", "F[C@H](Br)Cl |&1:1|", "F[C@H](Br)Cl |o1:1|"])]
    assert len(collect_route_evidence("CCO", drafts)["groups"]) == 4


def test_assay_and_lookup_attempts_remain_separate(tmp_path):
    db = catalog(tmp_path, [source_record(f"r{i}", outcomes=[assay(v)]) for i, v in enumerate([99, 0, "Trace"])])
    lookups = tuple(RecordedLookup(str(limit), RX, lookup_reported_experiments(RX, db, limit=limit).to_dict())
                    for limit in (1, 10))
    data = collect_route_evidence("CCO", [route("a")], lookups=lookups)
    group, = data["groups"]
    assert group["incomplete_lookup"] and group["zero_or_trace"] == ["r1", "r2"]
    assert group["lookup_indices"] == [0, 1] and not group["has_local_link"]
    row = data["lookups"][1]["records"][1]
    assert row["yield_pct"] == 0 and row["record_path"] == ["result", "records", 1]
    assert not data["citations"]


@pytest.mark.parametrize("changes", [
    {"url": "javascript:alert(1)"}, {"url": "https://user@example.com"}, {"locator": "  "},
    {"step": True}, {"assessment": "support"}, {"experiment_id": "uninspected"}, {"scope": "certain"},
])
def test_bad_provenance_rejected(changes):
    with pytest.raises(ValueError):
        collect_route_evidence("CCO", [route("a", RX, citation(**changes))])


def test_reject_wrong_target_and_silently_discarded_components():
    with pytest.raises(ValueError, match="Final product"):
        collect_route_evidence("CO", [route("x")])
    for rx in ("CCBr.O>>CCO name", "C*.O>>CCO", "CCBr>O name>CCO"):
        with pytest.raises(ValueError, match="Invalid reaction"):
            collect_route_evidence("CCO", [route("x", rx)])
