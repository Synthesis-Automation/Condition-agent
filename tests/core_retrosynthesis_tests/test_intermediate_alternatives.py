"""Source identity, construction diversity and handoff gates for exact intermediates."""

from collections import Counter
from copy import deepcopy

import pytest

from core_retrosynthesis import intermediate_alternatives as finder
from core_retrosynthesis.intermediate_plans import prepare_intermediates
from tests.condition_recommender.test_reported_experiments import assay, catalog, source_record


PRODUCT = "O=C1Cc2ccccc2N1"
TARGET = "CN1C(=O)Cc2ccccc21"
OLD = ["Nc1ccccc1.O=C(O)CBr>>O=C(CBr)Nc1ccccc1", "O=C(CBr)Nc1ccccc1>>" + PRODUCT]
NEW = ["O=C(O)Cc1ccccc1.O=[N+]([O-])O>>O=C(O)Cc1ccccc1[N+](=O)[O-]",
       "O=C(O)Cc1ccccc1[N+](=O)[O-]>>" + PRODUCT]
END = PRODUCT + ".CI>>" + TARGET
DRAFT = {"route_id": "draft", "reactions": [*OLD, END]}
URL = "https://patents.google.com/patent/US1234567A/en"
CLAIMS = [{
    "observation_id": str(i), "reaction_smiles": rx, "verdict": "confirmed",
    "url": URL + "#example", "locator": f"Example {i}", "observed": "Product isolated in the fixture.",
} for i, rx in enumerate(NEW, 1)]


def _query(tmp_path, monkeypatch, *, outcomes=(), blocked=False):
    """Use a real processed evidence catalog and substitute only the tree lookup."""
    steps, records = [], []
    for i, rx in enumerate(NEW, 1):
        row = source_record(str(i), reaction=rx, outcomes=outcomes if i == 2 else [])
        row.update(admission_tier="review", reference_identity={"patent_number": "US01234567A"})
        if blocked and i == 2:
            row["source"]["source_transfer_blocked"] = True
        records.append(row)
        steps.append({"step": i, "observation_id": str(i), "reference_id": "ref", "reaction_smiles": rx})
    card = {"product_smiles": PRODUCT, "route_id": "source", "citation": "US01234567A", "steps": steps}
    monkeypatch.setattr(finder, "_intermediate_candidates", lambda **kw: (
        {"target_smiles": TARGET, "coverage": [{"product_smiles": PRODUCT, "truncated": False}], "limits": {}},
        [deepcopy(card), deepcopy(card)], Counter(),
    ))
    return dict(target_smiles=TARGET, routes=[DRAFT], route_step_index="", route_catalog="",
                evidence_catalog=catalog(tmp_path, records), expected_route_catalog_sha256="")


def test_confirm_all_steps_then_preserve_unreviewed_downstream(tmp_path, monkeypatch):
    q = _query(tmp_path, monkeypatch)
    for claims in (None, CLAIMS[:1], [CLAIMS[0], dict(CLAIMS[1], verdict="uncertain")]):
        result = finder.find_intermediate_alternatives(**q, reviews=claims)
        card, = result["cards"]
        assert result["screened_count"] == 1 and result["exclusions"]["duplicate_observation_path"] == 1
        assert card["status"] == "needs_source_review" and not card["replacements"]
        assert card["steps"][0]["source_url"] == URL
    good = finder.find_intermediate_alternatives(**q, reviews=CLAIMS)
    assert good == finder.find_intermediate_alternatives(**q, reviews=CLAIMS + CLAIMS)
    card, = good["cards"]
    assert card["status"] == "supported_branch" and card["comparisons"][0]["draft_only"] == [[2, 3]]
    repl, = card["replacements"]
    assert repl["reactions"] == NEW + [END] and repl["inserted_steps"] == [1, 2]
    assert repl["kept_steps"] == [3] and DRAFT["reactions"] == OLD + [END]
    assert good["experimental_feasibility"] == "not_established" and good["ranking"] == "not_performed"


def test_reuse_in_any_draft_or_an_omitted_history_withholds_replacement(tmp_path, monkeypatch):
    q = _query(tmp_path, monkeypatch)
    other = {"route_id": "existing", "reactions": NEW + [END]}
    q["routes"] = [DRAFT, other]
    card, = finder.find_intermediate_alternatives(**q, reviews=CLAIMS)["cards"]
    assert card["status"] == "repeat" and not card["replacements"]
    assert [c["identical_reactions"] for c in card["comparisons"]] == [False, True]
    projection = prepare_intermediates(TARGET, [DRAFT])
    projection["omitted"].append({"product_smiles": PRODUCT, "reason": "MAP_UNRESOLVED"})
    monkeypatch.setattr(finder, "prepare_intermediates", lambda *args: projection)
    card, = finder.find_intermediate_alternatives(**q, reviews=CLAIMS)["cards"]
    assert card["status"] == "unresolved" and not card["replacements"]


def test_conflicting_product_reports_and_misassigned_reviews(tmp_path, monkeypatch):
    q = _query(tmp_path, monkeypatch)
    for patch in ({"url": URL + ".other"}, {"observation_id": "stale"}, {"reaction_smiles": OLD[-1]}):
        bad = dict(CLAIMS[-1], **patch)
        result = finder.find_intermediate_alternatives(**q, reviews=[CLAIMS[0], bad])
        assert result["unmatched_reviews"] == [bad]
        assert result["cards"][0]["status"] == "needs_source_review"
    counter = dict(CLAIMS[-1], verdict="contradicted", observed="A different product was isolated.")
    for claims, status in [([counter], "contradicted"), (CLAIMS + [counter], "conflicting")]:
        result = finder.find_intermediate_alternatives(**q, reviews=claims)
        card, = result["cards"]
        assert result["blocked_observations"] == ["2"] and card["status"] == "blocked"
        assert not card["replacements"] and card["steps"][-1]["review_status"] == status


@pytest.mark.parametrize("value", [0, "Trace", "conflict", "source_block"])
def test_asserted_confirmation_cannot_override_adverse_catalog(tmp_path, monkeypatch, value):
    values = [10, 70] if value == "conflict" else [value] if value != "source_block" else []
    q = _query(tmp_path, monkeypatch, outcomes=[assay(v, PRODUCT) for v in values], blocked=value == "source_block")
    result = finder.find_intermediate_alternatives(**q, reviews=CLAIMS)
    assert result["blocked_observations"] == ["2"] and result["counts"]["blocked"] == 1
    assert not result["cards"][0]["replacements"]


@pytest.mark.parametrize("params", [
    {"limit": True}, {"limit": 13}, {"reviews": {}}, {"reviews": [{}]},
    {"reviews": [dict(CLAIMS[0], verdict="supported")]}, {"reviews": [dict(CLAIMS[0], locator=" ")]},
    {"reviews": [dict(CLAIMS[0], url="https://user@host/doc")]},
])
def test_bad_request_rejected_before_io(params):
    with pytest.raises(ValueError):
        finder.find_intermediate_alternatives(target_smiles=TARGET, routes=[DRAFT], route_step_index="",
                                             route_catalog="", evidence_catalog="",
                                             expected_route_catalog_sha256="", **params)


def test_recombining_existing_joins_can_differ_from_each_complete_branch():
    product = "O=C1NC(c2ccccc2)Nc2ccccc21"
    before = ["Nc1ccccc1C(N)=O.O=Cc1ccccc1>>" + product]
    other = ["Ic1ccccc1C(=O)O.NC(=N)c1ccccc1>>" + product]
    proposed = ["COC(=N)c1ccccc1.Nc1ccccc1C(=O)O>>" + product]

    def compare(sequence):
        return finder._compare({"route_id": "d", "step": 1, "prefix_steps": [1], "prefix_reactions": sequence,
                                "product_smiles": product}, proposed)

    a, b = compare(before), compare(other)
    assert a["relation"] == b["relation"] == "different_construction"
    assert a["source_only"] == b["shared_in_draft_coordinates"]
    assert b["source_only"] == a["shared_in_draft_coordinates"]
