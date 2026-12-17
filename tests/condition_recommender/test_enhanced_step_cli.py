"""CLI contracts for parallel baseline and enhanced step assessments."""

import json
from pathlib import Path

import pytest

from condition_recommender.generic_indexing import build_generic_index, load_generic_index
from condition_recommender.shared_core_index import build_shared_core_index
from condition_recommender.sqlite_indexing import save_sqlite_generic_index
from condition_recommender.step_plausibility_cli import main
from tests.condition_recommender.test_shared_core_retrieval import QUERY, record


def _arguments(directory: Path, yields: list[float | None]) -> list[str]:
    records = [
        {**record(i, QUERY), "yield_pct": value, "outcome_status": "missing" if value is None else "usable"}
        for i, value in enumerate(yields, 1)
    ]
    canonical = directory / "index.sqlite"
    shared = directory / "shared.sqlite"
    save_sqlite_generic_index(build_generic_index(records), canonical)
    build_shared_core_index(load_generic_index(canonical), shared)
    return [QUERY, "--index", str(canonical), "--shared-index", str(shared)]


def test_baseline_grade_with_missing_yields_is_neutral(tmp_path, capsys) -> None:
    """Unmeasured reports can document a transformation without justifying a bonus."""
    args = _arguments(tmp_path, [None, None, None])
    assert main([*args, "--json"]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["evidence_rank"] == 4
    assert result["enhanced"]["promotion"] == "neutral"
    assert result["enhanced"]["positive_observation_count"] == 0
    assert main([*args, "--baseline-only", "--json"]) == 0
    baseline = json.loads(capsys.readouterr().out)
    assert "enhanced" not in baseline
    assert baseline["schema_version"] == "step_plausibility.v4"
    assert result == {**baseline, "schema_version": "step_plausibility.v5", "enhanced": result["enhanced"]}
    assert main([*args, "--concise"]) == 0
    text = capsys.readouterr().out
    assert "Baseline 4/4" in text and "route promotion neutral" in text
    assert "Positive observations 0" in text and "yield unreported" in text
    assert main([*args, "--baseline-only", "--concise"]) == 0
    assert "route promotion" not in capsys.readouterr().out


def test_expansion_preserves_baseline_and_displays_measured_sources(tmp_path, capsys) -> None:
    """An explicit cap stays fixed until the caller requests a wider enhanced search."""
    args = [*_arguments(tmp_path, [None, 68, 0]), "--candidate-limit", "1", "--match-limit", "1"]
    assert main([*args, "--json"]) == 0
    fixed = json.loads(capsys.readouterr().out)
    assert fixed["enhanced"]["candidate_count"] == 1
    assert fixed["enhanced"]["promotion"] == "neutral"
    assert fixed["enhanced"]["candidate_truncated"]
    expanded = [*args, "--expand-to", "3"]
    assert main([*expanded, "--json"]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["candidate_count"] == 1 and result["candidate_truncated"]
    view = result["enhanced"]
    assert view["candidate_count"] == 3 and not view["candidate_truncated"]
    assert view["experimental_outcome"] == "mixed"
    assert view["promotion"] == "neutral"
    assert view["positive_match"]["precedent"]["reference_id"] == "REF1:2"
    assert view["adverse_match"]["precedent"]["reference_id"] == "REF1:3"
    for mode in ([], ["--concise"]):
        assert main([*expanded, *mode]) == 0
        text = capsys.readouterr().out
        assert "outcomes mixed" in text
        assert "3 candidates visited" in text
        assert "REF1:2" in text and "REF1:3" in text


def test_documented_low_nonzero_yield_remains_a_positive_outcome(tmp_path, capsys) -> None:
    """Make the two policies legible when the baseline excludes an observed product."""
    args = _arguments(tmp_path, [5])
    assert main([*args, "--concise"]) == 0
    text = capsys.readouterr().out
    assert "Baseline 2/4" in text
    assert "Enhanced 3/4" in text
    assert "route promotion recommended" in text
    assert "transfer exact" in text and "outcomes positive" in text
    assert "REF1:1" in text and "5%" in text


@pytest.mark.parametrize("arguments", [
    ["--baseline-only", "--expand-to", "512"],
    ["--recipe", "unused.json", "--expand-to", "256"],
    ["--recipe", "unused.json", "--baseline-only"],
])
def test_incompatible_scoring_modes_exit_before_loading_indexes(arguments, capsys) -> None:
    """Reject combinations that would silently ignore an assessment choice."""
    with pytest.raises(SystemExit) as exc:
        main([QUERY, *arguments])
    assert exc.value.code == 2
    assert arguments[0] in capsys.readouterr().err
