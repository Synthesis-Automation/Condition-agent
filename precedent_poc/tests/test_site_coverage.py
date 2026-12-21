"""Count each input observation once, including rows bypassed by molecule indexes."""

from pathlib import Path

import pytest

from precedent_poc import Database, SiteCoverage
from precedent_poc.build import build
from precedent_poc.tests.test_database import (
    _AMBIGUOUS,
    _BAD_MAPPING,
    _CN,
    _SUZUKI,
    _sample,
)

_QUERY = "[c:1]Cl.[NH2:2]c>>[c:1]-[NH:2]c"


@pytest.fixture(scope="module")
def sample(tmp_path_factory: pytest.TempPathFactory) -> Path:
    folder = tmp_path_factory.mktemp("coverage")
    _sample(
        folder,
        [
            ("first", _CN),
            ("unrelated", _SUZUKI),
            ("duplicate", _CN),
            ("ambiguous", _AMBIGUOUS),
            ("conflict", _BAD_MAPPING),
            ("invalid", "CC>>C1"),
            ("cyclization", "NCCCCBr>>N1CCCC1"),
            ("oxidation", "CCO>>CC=O"),
            *((f"extra-{i}", _SUZUKI) for i in range(515)),
        ],
    )
    return build(folder, workers=1)


def test_disjoint_reversible_partitions(sample: Path) -> None:
    with Database(sample) as db:
        rows = db.reactions()[:8][::-1]
        audit = rows.site_coverage(_QUERY)
        assert isinstance(audit, SiteCoverage)
        assert audit.total == len(rows) == 8
        assert audit.matched == rows.at_site(_QUERY)
        assert [r.observation_id for r in audit.matched] == ["duplicate", "first"]
        assert [r.observation_id for r in audit.unmatched] == ["unrelated"]
        assert [r.observation_id for r in audit.unresolved] == [
            "invalid",
            "conflict",
            "ambiguous",
        ]
        assert [r.observation_id for r in audit.out_of_scope] == [
            "oxidation",
            "cyclization",
        ]
        assert audit.unresolved[1].raw["observation_id"] == "conflict"


def test_index_prefilter_preserves_denominator_and_evidence(sample: Path) -> None:
    with Database(sample) as db:
        rows = db.reactions()
        audit = rows.site_coverage(_QUERY)
        assert audit.total == len(rows) == 523
        assert len(audit.unmatched) == 516
        assert len(audit.out_of_scope) == 2
        assert len(audit.unresolved) == 3
        assert (
            [m.observation.ref for m in rows.site_matches(_QUERY)]
            == [row.ref for row in audit.matched]
            == [rows[0].ref, rows[2].ref]
        )
        filtered = db.reactions(formed_bond="C-N")
        scope = filtered.site_coverage(_QUERY)
        assert scope.total == len(filtered) == 3
        assert not scope.unresolved
        assert scope.out_of_scope[0].observation_id == "cyclization"


def test_empty_and_malformed_queries(sample: Path) -> None:
    with Database(sample) as db:
        rows = db.reactions()[:0]
        assert rows.site_coverage(_QUERY).total == 0
        for method in (rows.at_site, rows.site_coverage, rows.site_matches):
            with pytest.raises(ValueError):
                method("[C:1]>>[C:1]")


def test_source_maps_cannot_create_stereo_below_index_cutoff(tmp_path: Path) -> None:
    # Mapped methyls are chemically identical. Only the F analogue is chiral.
    pseudo = (
        "[CH3:1][C@H:2]([CH3:3])[CH2:4][Br:5].[NH3:6]"
        ">>[CH3:1][C@H:2]([CH3:3])[CH2:4][NH2:6]"
    )
    genuine = pseudo.replace("[CH3:3]", "[F:3]")
    _sample(
        tmp_path,
        [("pseudo", pseudo), ("genuine", genuine)]
        + [(f"other-{i}", _SUZUKI) for i in range(511)],
    )
    with Database(build(tmp_path, workers=1)) as db:
        rows = db.reactions()
        assert all(r.graph_status == "resolved" for r in rows[:2])
        for query, expected in (
            ("C[C@H](C)[C:1]Br.[N:2]>>[C:1][N:2]", []),
            ("[C:1]Br.[N:2]>>C[C@H](C)[C:1][N:2]", []),
            ("C[C@H](F)[C:1]Br.[N:2]>>[C:1][N:2]", ["genuine"]),
            ("C[C@@H](F)[C:1]Br.[N:2]>>[C:1][N:2]", []),
            ("[C:1]Br.[N:2]>>[C:1][N:2]", ["pseudo", "genuine"]),
        ):
            for selection in (rows[:512], rows):
                matched = selection.site_coverage(query).matched
                assert [r.observation_id for r in matched] == expected
                sites = list(selection.site_matches(query))
                assert [m.observation.observation_id for m in sites] == expected
                assert all(m.reactant_atoms[0].atom_map_number == 4 for m in sites)
