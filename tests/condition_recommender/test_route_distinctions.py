"""Only evidence at a diagnostic join may highlight a proposed synthesis."""

from copy import deepcopy

import pytest

from condition_recommender.route_distinctions import compare_route_constructions


_TARGET = "COc1ccc(-c2ccsc2C(=O)c2cccc(F)c2)cc1"
_ESTER = "COC(=O)c1sccc1-c1ccc(OC)cc1"
_AMIDE = "CON(C)C(=O)c1sccc1-c1ccc(OC)cc1"
_ALDEHYDE = "COc1ccc(-c2ccsc2C=O)cc1"
_ALCOHOL = "COc1ccc(-c2ccsc2C(O)c2cccc(F)c2)cc1"
_KETONE = "O=C(c1cccc(F)c1)c1sccc1Br"


def _drafts():
    return [
        {"route_id": "ester", "reactions": [
            f"COC(=O)c1sccc1Br.COc1ccc(B(O)O)cc1>>{_ESTER}",
            f"{_ESTER}.CONC>>{_AMIDE}",
            f"{_AMIDE}.Fc1cccc([Mg]Br)c1>>{_TARGET}",
        ]},
        {"route_id": "aldehyde", "reactions": [
            f"O=Cc1sccc1Br.COc1ccc(B(O)O)cc1>>{_ALDEHYDE}",
            f"{_ALDEHYDE}.Fc1cccc([Mg]Br)c1>>{_ALCOHOL}",
            f"{_ALCOHOL}>>{_TARGET}",
        ]},
        {"route_id": "ketone", "reactions": [
            f"Brc1ccsc1.O=C(Cl)c1cccc(F)c1>>{_KETONE}",
            f"{_KETONE}.COc1ccc(B(O)O)cc1>>{_TARGET}",
        ]},
    ]


def _review(check, assessment="support"):
    return {
        "step": check["step"], "reaction_smiles": check["reaction_smiles"],
        "product_bonds": check["product_bonds"], "url": "https://example.org/study",
        "locator": "Example 1", "observed": "Synthetic fixture from a manual review.",
        "assessment": assessment,
    }


def test_group_by_target_cut_identify_different_step_and_keep_shared_evidence_separate():
    routes = _drafts()
    original = deepcopy(routes)
    result = compare_route_constructions(_TARGET, routes)
    assert routes == original
    assert [g["route_ids"] for g in result["groups"]] == [["ester", "aldehyde"], ["ketone"]]
    assert [r["distinguishing_steps"] for r in result["routes"]] == [[3], [2], [1]]
    assert result["pairs"][1]["shared_in_left_coordinates"] == [[5, 6]]
    assert result["pairs"][1]["left_only"] == [[11, 13]]
    assert result["pairs"][1]["right_only"] == [[10, 11]]
    assert result["promoted_route_ids"] == []
    a, b, c = result["routes"]
    routes[0]["evidence"] = [_review(a["checks"][0])]
    routes[1]["evidence"] = [_review(b["checks"][1])]
    routes[2]["evidence"] = [_review(c["checks"][0], "uncertain")]
    reviewed = compare_route_constructions(_TARGET, routes)
    assert reviewed["promoted_route_ids"] == ["aldehyde"]
    assert reviewed["groups"][0]["representative"] == "aldehyde"
    assert reviewed["routes"][0]["checks"][0]["status"] == "supported_by_review"
    assert reviewed["routes"][0]["checks"][1]["status"] == "unreviewed"
    assert reviewed["routes"][2]["checks"][0]["status"] == "uncertain"
    assert reviewed["routes"][2]["checks"][0]["searches"][0]["target_smiles"] == _KETONE
    assert reviewed["experimental_feasibility"] == "not_established"


def test_reaction_or_product_site_must_match_review_and_conflicts_are_retained():
    routes = _drafts()
    record = compare_route_constructions(_TARGET, routes)["routes"][2]["checks"][0]
    review = _review(record)
    routes[2]["evidence"] = [
        dict(review, reaction_smiles="O=C=O>>O=C=O"), dict(review, product_bonds=[[0, 1]]),
    ]
    result = compare_route_constructions(_TARGET, routes)
    assert [r["reason"] for r in result["routes"][2]["unmatched_reviews"]] == [
        "reaction_mismatch", "construction_mismatch",
    ]
    assert not result["promoted_route_ids"]
    routes[2]["evidence"] = [_review(record, "adverse"), review]
    result = compare_route_constructions(_TARGET, routes)
    assert not result["promoted_route_ids"]
    assert result["routes"][2]["checks"][0]["status"] == "conflicting"
    assert len(result["routes"][2]["checks"][0]["reviews"]) == 2


def test_nested_purchase_boundary_does_not_count_as_a_different_proposal():
    long = _drafts()[2]
    short = {"route_id": "purchased", "reactions": long["reactions"][1:]}
    wrong = {"route_id": "wrong", "reactions": ["CCBr.N>>CCN"]}
    result = compare_route_constructions(_TARGET, [long, short, wrong])
    assert [p["relation"] for p in result["pairs"]] == ["nested_scope", "indeterminate", "indeterminate"]
    assert result["routes"][-1]["status"] == "invalid"
    assert all(not r["distinguishing_steps"] for r in result["routes"])


def test_partial_review_of_two_ring_joins_cannot_promote_a_route():
    target = "CCOC(=O)C1CCN(CC)CC1"
    a = f"CCOC(=O)C(CC=O)CC=O.CCN>>{target}"
    routes = [{"route_id": "double", "reactions": [a]},
              {"route_id": "prebuilt", "reactions": [f"CCOC(=O)C1CCNCC1.CCBr>>{target}"]}]
    check = compare_route_constructions(target, routes)["routes"][0]["checks"][0]
    assert len(check["product_bonds"]) == len(check["target_bonds"]) == 2
    routes[0]["evidence"] = [dict(_review(check), product_bonds=check["product_bonds"][:1])]
    result = compare_route_constructions(target, routes)
    assert result["routes"][0]["unmatched_reviews"][0]["reason"] == "construction_mismatch"
    assert result["pairs"][0]["relation"] == "indeterminate"


@pytest.mark.parametrize("change", [
    {"url": "not a URL"}, {"assessment": "verified"}, {"product_bonds": [[True, 1]]},
    {"step": 0}, {"locator": ""}, {"observed": " "},
])
def test_review_contract_rejects_malformed_claims(change):
    rows = _drafts()
    check = compare_route_constructions(_TARGET, rows)["routes"][2]["checks"][0]
    rows[2]["evidence"] = [dict(_review(check), **change)]
    with pytest.raises(ValueError):
        compare_route_constructions(_TARGET, rows)


def test_invalid_scope_and_repeated_route_ids_are_rejected():
    with pytest.raises(ValueError, match="connected"):
        compare_route_constructions("CO.C", _drafts())
    with pytest.raises(ValueError, match="unique"):
        compare_route_constructions(_TARGET, [_drafts()[0]] * 2)


@pytest.mark.parametrize("suffix", [" name", " |&1:1|", "|&1:1|"])
def test_target_metadata_cannot_silently_disappear(suffix):
    with pytest.raises(ValueError, match="plain target"):
        compare_route_constructions("C[C@H](F)CCOCCC" + suffix, _drafts())


def test_unresolved_draft_cannot_merge_or_promote_another_route():
    target = "c1ccccc1-c1ccc(-c2ccncc2)cc1"
    first = "Brc1ccccc1.OB(O)c1ccc(-c2ccncc2)cc1>>" + target
    second = "Brc1ccncc1.OB(O)c1ccc(-c2ccccc2)cc1>>" + target
    rows = [{"route_id": "left", "reactions": [first]},
            {"route_id": "gap", "reactions": ["O>>OB(O)c1ccc(-c2ccccc2)cc1", second]},
            {"route_id": "right", "reactions": [second]}]
    comparison = compare_route_constructions(target, rows)
    assert [g["route_ids"] for g in comparison["groups"]] == [["left"], ["gap"], ["right"]]
    uncertain, exact, other = comparison["pairs"]
    assert uncertain["observed_relation"] == exact["relation"] == "different_construction"
    assert other["observed_relation"] == "same_construction"
    assert uncertain["relation"] == other["relation"] == "indeterminate"
    assert comparison["routes"][1]["possible_distinguishing_steps"] == [2]
    assert not comparison["routes"][1]["distinguishing_steps"]
    assert comparison["routes"][0]["checks"][0]["distinguishes_from"] == ["right"]
    rows[0]["evidence"] = [_review(comparison["routes"][0]["checks"][0])]
    assert not compare_route_constructions(target, rows[:2])["promoted_route_ids"]
