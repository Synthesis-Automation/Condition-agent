"""Synthetic controls for separate aryl and amine evidence on the paired panel."""

from dataclasses import replace
import json

import pytest

from precedent_poc.checks.citation_sites import site_evidence
from precedent_poc.checks.paired_reference import PANEL
from precedent_poc.checks.site_check import _Question, _questions
from reactive_taxonomy.reaction_graph import build_reaction_graph


@pytest.fixture(scope="module")
def questions() -> dict[str, _Question]:
    return {q.key: q for q in _questions(json.loads(PANEL.read_bytes()))}


def test_frozen_targets_in_either_order(questions: dict[str, _Question]) -> None:
    cases = json.loads(PANEL.read_bytes())["cases"]
    expected = [["aryl", "amine", "aryl_detail", "amine_detail", "local"]]
    for key, question in questions.items():
        inputs, product = cases[key]["reaction"].split(">>")
        for order in (inputs, ".".join(reversed(inputs.split(".")))):
            graph = build_reaction_graph(f"{order}>>{product}")
            assert site_evidence(graph, question) == expected, key


@pytest.mark.parametrize(("reaction", "expected"), [
    ("Brc1c(Cl)cc(C(F)(F)F)cc1.N1CCCCC1>>C1CCN(c2c(Cl)cc(C(F)(F)F)cc2)CC1",
     [["aryl", "aryl_detail"]]),
    ("Clc1ccc(Br)cc1.CC1CNCCO1>>CC1CN(c2ccc(Br)cc2)CCO1",
     [["amine", "amine_detail"]]),
    ("Brc1ccccc1.N1CCOCC1>>C1COCCN1c1ccccc1", [["aryl", "amine", "local"]]),
    ("Clc1ccccc1.N1CCCCC1>>C1CCN(c2ccccc2)CC1", []),
    ("CC(=O)Cl.CC1CNCCO1>>CC1CN(C(C)=O)CCO1", []),
    ("BrCC.CC1CNCCO1>>CC1CN(CC)CCO1", []),
])
def test_c15_independent_support(
    questions: dict[str, _Question], reaction: str, expected: list[list[str]],
) -> None:
    graph = build_reaction_graph(reaction)
    assert graph.status == "resolved"
    assert site_evidence(graph, questions["C15"]) == expected


def test_c15_different_edits_never_combine(questions: dict[str, _Question]) -> None:
    # Methylmorpholine replaces Cl. Piperidine replaces Br on the same ring.
    graph = build_reaction_graph(
        "Clc1c(F)cc(Br)cc1.CC1CNCCO1.N1CCCCC1>>CC1CN(c2c(F)cc(N3CCCCC3)cc2)CCO1"
    )
    expected = [["amine", "amine_detail"], ["aryl"]]
    assert site_evidence(graph, questions["C15"]) == expected
    repeated = replace(graph, edits=tuple(reversed(graph.edits)) + graph.edits)
    assert site_evidence(repeated, questions["C15"]) == expected


def test_unresolved_missing_or_conflicting_correspondence(questions: dict[str, _Question]) -> None:
    graph = build_reaction_graph(json.loads(PANEL.read_bytes())["cases"]["C15"]["reaction"])
    question = questions["C15"]
    assert site_evidence(replace(graph, status="unresolved"), question) == []
    formed, = (edit for edit in graph.edits if edit.edit_type == "formed")
    swapped = replace(formed, product_atom_1=formed.product_atom_2,
                      product_atom_2=formed.product_atom_1)
    # Redirect the carbon to another aromatic carbon not bonded to the nitrogen.
    field = "product_atom_1" if formed.atom_1.element == "C" else "product_atom_2"
    carbon = getattr(formed, field)
    remote = replace(formed, **{field: replace(carbon, atom_index=carbon.atom_index + 1)})
    for invalid in (swapped, remote, replace(formed, product_atom_1=None)):
        assert site_evidence(replace(graph, edits=(invalid,)), question) == []
