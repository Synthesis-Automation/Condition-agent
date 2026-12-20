"""Guard the C–N development diagnostic against amide / amine confusion."""

from dataclasses import replace
from unittest.mock import patch

import pytest

from reactive_taxonomy.reaction_graph import build_reaction_graph

from precedent_poc.checks.exhaustive import _bonds
from precedent_poc.checks.refine_controls import C31_CONTROL, _expected, _profiles
from precedent_poc.checks.scale import _panel
from precedent_poc.checks.site_check import _questions, _Question
from precedent_poc.sites import _SiteQuery

OXINDOLE = "O=C1Cc2ccccc2N1.Brc1ccc(I)cc1>>O=C1Cc2ccccc2N1c1ccc(Br)cc1"
INDOLINE = "Ic1ccccc1.N1CCc2ccccc21>>c1ccc(N2CCc3ccccc32)cc1"


@pytest.fixture(scope="module")
def question() -> _Question:
    return next(q for q in _questions(_panel()) if q.key == "C31")


def test_c31_control_retains_indoline_and_remote_ester(question: _Question) -> None:
    query = _SiteQuery.parse(C31_CONTROL)
    for reaction in (INDOLINE, _panel()["cases"]["C31"]["reaction"]):
        graph = build_reaction_graph(reaction)
        assert _expected(graph, question) is False
        assert query.matches(graph)


def test_lactam_matches_original_motif_but_has_carbonyl_neighbor(
    question: _Question,
) -> None:
    graph = build_reaction_graph(OXINDOLE)
    assert "local" in _profiles(graph, question)[True]
    assert not _SiteQuery.parse(C31_CONTROL).matches(graph)


def test_ambiguous_or_unresolved_target_is_not_assumed_to_be_an_amine(
    question: _Question,
) -> None:
    graph = build_reaction_graph(INDOLINE)
    with pytest.raises(ValueError, match="Unknown"):
        _expected(replace(graph, status="unresolved"), question)
    sites = [
        site
        for reaction in (INDOLINE, OXINDOLE)
        for site in _bonds(build_reaction_graph(reaction), {"C-N"})
    ]
    with patch("precedent_poc.checks.refine_controls._bonds", return_value=sites):
        with pytest.raises(ValueError, match="conflicting"):
            _expected(graph, question)
