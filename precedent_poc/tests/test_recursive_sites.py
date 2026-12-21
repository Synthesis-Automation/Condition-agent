"""Recursive SMARTS have their own atom order, independent of the edit anchors."""

from pathlib import Path

import pytest

from precedent_poc import Database
from precedent_poc.build import build
from precedent_poc.sites import _SiteQuery
from precedent_poc.tests.test_database import _AMBIGUOUS, _BAD_MAPPING, _sample
from reactive_taxonomy.reaction_graph import build_reaction_graph

_OH = "Clc1ccnc(Cl)n1.OC1CCNCC1>>OC1CCN(c2ccnc(Cl)n2)CC1"
_ALCOHOL = "[c:1]Cl.[NH:2]>>[c:1]-[N;$(NCCC[OH]):2]"
_LACTAM = "O=C1CCCCN1.Ic1ccccc1>>O=C1CCCCN1c1ccccc1"
_AMINE = "C1CCNCC1.Ic1ccccc1>>c1ccc(N2CCCCC2)cc1"
_NOT_AMIDE = "[c:1]I.C[N;!$(N-C=O):2]>>[c:1]-[N:2]"


@pytest.mark.parametrize(
    ("smarts", "expected"),
    [
        (_ALCOHOL, True),
        (_ALCOHOL.replace("NCCC[OH]", "NC"), True),
        (_ALCOHOL.replace("$(", "!$("), False),
        (_ALCOHOL.replace("NCCC", "NCC"), False),
        ("[c:1]Cl.[NH:2]>>c[c:1]-[N;$(N):2]", True),
        ("[c:1]Cl.[NH:2]>>[N;$(NCCC[OH]):2]-[c:1]", True),
        ("[c:1]Cl.[NH:2]>>[N;$(NCCC[OH]):2]-[c:1]Cl", False),
    ],
)
def test_product_recursion_uses_outer_anchors(smarts: str, expected: bool) -> None:
    query = _SiteQuery.parse(smarts)
    inputs, product = _OH.split(">>")
    for reactants in (inputs, ".".join(reversed(inputs.split(".")))):
        graph = build_reaction_graph(reactants + ">>" + product)
        assert query.matches(graph) is expected


def test_recursive_negation_rejects_lactam_and_preserves_cached_pattern() -> None:
    amine = _SiteQuery.parse(_NOT_AMIDE)
    amide = _SiteQuery.parse(_NOT_AMIDE.replace("!$", "$"))
    # Reuse the same query across different nitrogen positions.
    for rxn, expected in ((_AMINE, True), (_LACTAM, False), (_AMINE, True)):
        graph = build_reaction_graph(rxn)
        assert amine.matches(graph) is expected
        assert amide.matches(graph) is not expected


def test_recursive_motif_on_preexisting_methyl_ether_bond_is_not_the_edit() -> None:
    graph = build_reaction_graph("CCBr.CO>>CCOC")
    assert _SiteQuery.parse("[C:4]Br.[O:9]C>>[CH2;$(CO):4][O:9]").matches(graph)
    assert not _SiteQuery.parse("[C:4]Br.[O:9]C>>[CH3;$(CO):4][O:9]").matches(graph)


def test_recursive_queries_match_before_and_after_index_prefilter(
    tmp_path: Path,
) -> None:
    _sample(
        tmp_path,
        [
            ("alcohol", _OH),
            ("amine", _AMINE),
            ("ambiguous", _AMBIGUOUS),
            ("conflict", _BAD_MAPPING),
            *((f"amide-{i}", _LACTAM) for i in range(509)),
        ],
    )
    with Database(build(tmp_path, workers=1)) as db:
        rows = db.reactions()
        for subset in (rows[:512], rows):
            for smarts, key, n in (
                (_NOT_AMIDE, "amine", 1),
                # Put recursion first to exercise the index before it narrows the rows.
                ("C[N;!$(N-C=O):2].[c:1]I>>[c:1]-[N:2]", "amine", 0),
                (_ALCOHOL, "alcohol", 1),
            ):
                audit = subset.site_coverage(smarts)
                assert [r.observation_id for r in audit.matched] == [key]
                assert len(audit.unresolved) == 2
                assert len(audit.unmatched) == len(subset) - 3
                (match,) = subset.site_matches(smarts)
                assert match.observation.observation_id == key
                assert (
                    match.observation.atom(match.reactant_atoms[n]).GetSymbol() == "N"
                )
