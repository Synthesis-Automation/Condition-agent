"""Verify that choosing the site-search path preserves the chemical evidence."""

from pathlib import Path

import pytest

from precedent_poc import Database
from precedent_poc.build import build
from precedent_poc.tests.test_database import _AMBIGUOUS, _BAD_MAPPING, _CN, _SUZUKI, _sample

_ARYL_AMINE = "[c:1]Cl.[NH2:2]c>>[NH:2]([c:1])c"
_BIARYL = "[c:1]:c.[c:2]:c>>c:[c:2]-[c:1]:c"


@pytest.fixture(scope="module")
def snapshot(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Keep distinct citations at both ends of a multi-batch selection."""
    root = tmp_path_factory.mktemp("site-planner")
    _sample(root, [
        ("first", _CN),
        ("ambiguous", _AMBIGUOUS),
        ("conflict", _BAD_MAPPING),
        ("cyclization", "NCCCCBr>>N1CCCC1"),
        ("wrong-site", "Nc1ccccc1.Brc1ccc(Cl)cc1>>Clc1ccc(Nc2ccccc2)cc1"),
        *((f"extra-{i}", _SUZUKI) for i in range(507)),
        ("last", _CN),
        ("after", _CN),
    ])
    return build(root, workers=1)


def test_snapshot_fraction_and_absolute_floor(
    snapshot: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Exercise the real molecule prefilter without building a 25,650-row test file."""
    with Database(snapshot) as db:
        rows = db.reactions()
        assert len(rows[:512].at_site(_ARYL_AMINE)) == 1
        assert db._library is None
        # Only the cost estimate changes. The chemistry and index stay identical.
        monkeypatch.setitem(db.metadata, "rows", str(513 * 50))
        assert len(rows[:513].at_site(_ARYL_AMINE)) == 2
        assert db._library is None
        assert len(rows.at_site(_ARYL_AMINE)) == 3
        assert db._library is not None


@pytest.mark.parametrize("query", [_ARYL_AMINE, _BIARYL])
def test_refinement_matches_index_in_reverse_order(
    snapshot: Path, monkeypatch: pytest.MonkeyPatch, query: str,
) -> None:
    with Database(snapshot) as db:
        rows = db.reactions()[::-1]
        indexed = rows.site_coverage(query)
        sites = list(rows.site_matches(query))
        assert db._library is not None
        assert indexed.total == len(rows)
        assert [r.observation_id for r in indexed.unresolved] == ["conflict", "ambiguous"]
        if query == _ARYL_AMINE:
            assert [r.observation_id for r in indexed.matched] == ["after", "last", "first"]
        else:
            # Each biaryl has two query orientations on a single edit.
            assert len(sites) == 2 * len(indexed.matched) == 1014
        monkeypatch.setitem(db.metadata, "rows", "100000")
        # A warm library should not change the path for a narrow selection.
        monkeypatch.setattr(db, "substructure", pytest.fail)
        assert rows.at_site(query) == indexed.matched
        assert rows.site_coverage(query) == indexed
        assert list(rows.site_matches(query)) == sites
