"""Verify which atoms support each pilot site match on an offline sample."""

from collections.abc import Iterator
from dataclasses import FrozenInstanceError
import doctest
from pathlib import Path

import pytest

from precedent_poc import Database
from precedent_poc.build import build
from precedent_poc.tests.test_database import (
    _AMBIGUOUS,
    _BAD_MAPPING,
    _CN,
    _SUZUKI,
    _sample,
)

_ARYL = "[c:7](:c)Cl.[NH2:9]c>>[NH:9]([c:7])c"
_AMINE = "[NH2:1].[#6:2]>>[N:1][#6:2]"
_SUBSTITUTION = "[NH2:1].[c:2]Cl>>[N:1][c:2]"
_ADDITION = "[NH2:1].[CH2:2]=C>>[N:1][CH2:2]"
_MAPPED = "[NH3:93].[CH3:1]Br>>[C:1][N:93]"
_SYMMETRIC = "[c:1]:c.[c:2]:c>>c:[c:2]-[c:1]:c"


@pytest.fixture(scope="module")
def db(tmp_path_factory: pytest.TempPathFactory) -> Iterator[Database]:
    folder = tmp_path_factory.mktemp("site-match")
    _sample(
        folder,
        [
            ("a", _CN),
            ("b", _CN),
            ("wrong-site", "Nc1ccccc1.Brc1ccc(Cl)cc1>>Clc1ccc(Nc2ccccc2)cc1"),
            ("ambiguous", _AMBIGUOUS),
            ("bad-map", _BAD_MAPPING),
            ("intramolecular", "NCCCCBr>>N1CCCC1"),
            ("shared", "C=Cc1cc(Cl)nnc1Cl.NC>>CN1CCc2cc(Cl)nnc21"),
            ("distinct", "C=Cc1cc(Cl)nnc1Cl.NC.NCC>>CNCCc1cc(Cl)nnc1NCC"),
            ("first", "[CH3:5][Br:6].[NH3:7]>>[NH2:7][CH3:5]"),
            ("second", "[NH3:7].[CH3:5][Br:6]>>[NH2:7][CH3:5]"),
            ("ether", "[CH3:5][I:8].[CH3:2][OH:7]>>[CH3:2][O:7][CH3:5]"),
            ("sulfide", "[CH3:5][I:8].[CH3:2][SH:7]>>[CH3:2][S:7][CH3:5]"),
            ("stereo", "C[C@H](F)CCBr.N>>C[C@H](F)CCN"),
            ("biaryl", _SUZUKI),
        ],
    )
    with Database(build(folder, workers=1)) as sample:
        yield sample


def test_identical_structures_keep_separate_citations_and_endpoint_ownership(
    db: Database,
) -> None:
    rows = db.reactions()[::-1]
    matches = list(rows.site_matches(_ARYL))
    assert [m.observation.observation_id for m in matches] == ["b", "a"]
    assert [m.observation for m in matches] == list(rows.at_site(_ARYL))
    assert len({m.observation.ref for m in matches}) == 2
    for m in matches:
        assert m.edit.edit_type == "formed"
        assert any(e is m.edit for e in m.observation.graph.edits)
        carbon, nitrogen = map(m.observation.atom, m.reactant_atoms)
        assert (carbon.GetSymbol(), nitrogen.GetSymbol()) == ("C", "N")
        assert any(atom.GetSymbol() == "Cl" for atom in carbon.GetNeighbors())
        c, n = map(m.observation.atom, m.product_atoms)
        assert c.GetOwningMol().GetBondBetweenAtoms(c.GetIdx(), n.GetIdx())
    with pytest.raises(ValueError, match="endpoint"):
        matches[1].observation.atom(matches[0].reactant_atoms[0])
    with pytest.raises(FrozenInstanceError):
        matches[0].edit = matches[1].edit


def test_source_maps_and_product_order_do_not_choose_query_orientation(
    db: Database,
) -> None:
    matches = list(db.reactions().site_matches(_MAPPED))
    assert [m.observation.observation_id for m in matches] == ["first", "second"]
    assert [m.reactant_atoms[0].component_index for m in matches] == [1, 0]
    for m in matches:
        for pair in (m.reactant_atoms, m.product_atoms):
            assert tuple(atom.atom_map_number for atom in pair) == (7, 5)
            assert tuple(atom.element for atom in pair) == ("N", "C")
        assert tuple(atom.side for atom in m.product_atoms) == ("product", "product")


def test_two_matching_bonds_can_involve_one_or_two_nitrogens(db: Database) -> None:
    rows = db.reactions()
    both = rows.at_site(_SUBSTITUTION) & rows.at_site(_ADDITION)
    assert [row.observation_id for row in both] == ["shared", "distinct"]
    # Both amines in the non-annulated example have component-local index 0.
    # Checking that number alone would incorrectly identify a ring closure.
    for row, expected in zip(both, (1, 2), strict=True):
        subset = both.filter(lambda r: r.ref == row.ref)
        assert len(subset.at_site(_AMINE)) == 1
        sites = list(subset.site_matches(_AMINE))
        assert len(sites) == 2
        (substitution,) = subset.site_matches(_SUBSTITUTION)
        (addition,) = subset.site_matches(_ADDITION)
        assert substitution.reactant_atoms[1].aromatic
        assert not addition.reactant_atoms[1].aromatic
        assert {s.reactant_atoms for s in sites} == {
            substitution.reactant_atoms,
            addition.reactant_atoms,
        }
        assert {s.reactant_atoms[0].atom_index for s in sites} == {0}
        assert len({s.reactant_atoms[0].component_index for s in sites}) == expected
        assert len({s.product_atoms[0].atom_index for s in sites}) == expected


def test_symmetric_products_keep_the_formed_bond_for_oxygen_and_sulfur(
    db: Database,
) -> None:
    # Either methyl fits the product motif, but only one came from the iodide.
    matches = list(db.reactions().site_matches("[C:4]I.[O,S:9]C>>[C:4][O,S:9]C"))
    assert [m.product_atoms[1].element for m in matches] == ["O", "S"]
    for m in matches:
        assert [p.atom_map_number for p in m.product_atoms] == [5, 7]
        assert m.edit.product_atom_1 is not None
        assert m.edit.product_atom_2 is not None
        endpoints = {
            m.edit.atom_1: m.edit.product_atom_1,
            m.edit.atom_2: m.edit.product_atom_2,
        }
        assert tuple(endpoints[p] for p in m.reactant_atoms) == m.product_atoms


def test_symmetry_preserves_both_orientations_without_counting_embeddings(
    db: Database,
) -> None:
    # Each aromatic endpoint has two choices of neighboring ring carbon.
    rows = db.reactions(formed_bond="C-C")
    assert len(rows.at_site(_SYMMETRIC)) == 1
    forward, reverse = rows.site_matches(_SYMMETRIC)
    assert (
        forward.observation.observation_id
        == reverse.observation.observation_id
        == "biaryl"
    )
    assert forward.reactant_atoms == reverse.reactant_atoms[::-1]
    assert forward.product_atoms == reverse.product_atoms[::-1]
    assert forward.reactant_atoms[0] != forward.reactant_atoms[1]


def test_invalid_scope_and_unresolved_graphs_cannot_supply_a_site(db: Database) -> None:
    hits = db.reactions()
    with pytest.raises(ValueError):
        list(hits[:0].site_matches("[C:1]Br.[N:1]>>[C:1][N:1]"))
    with pytest.raises(ValueError):
        list(hits.site_matches("[N:2]CCCC[CH2:1]Br>>[N:2]1CCC[CH2:1]1"))
    assert db.get("intramolecular").graph_status == "resolved"
    assert all(
        db.get(key).graph_status == "unresolved" for key in ("ambiguous", "bad-map")
    )
    excluded = hits.filter(
        lambda r: r.observation_id in {"intramolecular", "ambiguous", "bad-map"}
    )
    assert not list(excluded.site_matches("[#6:1].[#7:2]>>[#6:1][#7:2]"))


def test_documented_controls(db: Database) -> None:
    guide = Path(__file__).resolve().parents[1] / "SITE_EVIDENCE.md"
    result = doctest.testfile(
        str(guide), module_relative=False, globs={"db": db}, encoding="utf-8"
    )
    assert result.attempted and not result.failed


def test_chirality_checked_on_both_sides(db: Database) -> None:
    query = "C[C@H](F)C[C:1]Br.[N:2]>>C[C@H](F)C[C:1][N:2]"
    hits = db.reactions()
    (match,) = hits.site_matches(query)
    assert match.observation.observation_id == "stereo"
    left, right = query.split(">>")
    assert not list(hits.site_matches(left.replace("@", "@@") + ">>" + right))
    assert not list(hits.site_matches(left + ">>" + right.replace("@", "@@")))
