"""Verify that optional condition displays retain the source observation."""

from dataclasses import FrozenInstanceError, replace
from pathlib import Path
from typing import Any

import pytest

from precedent_poc import Database, Observation
from precedent_poc.tests.test_web_search import _AMINE, _BAD_MAP, _snapshot


@pytest.fixture(scope="module")
def snapshot(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Include the same reaction in distinct experiments, plus a conflicting graph."""
    return _snapshot(tmp_path_factory.mktemp("conditions"), [
        ("one", _AMINE, 1), ("pooled", _AMINE, 2), ("unmapped", _BAD_MAP, None),
    ])


def test_compact_record_survives_database_close(snapshot: Path) -> None:
    with Database(snapshot) as db:
        row = db.get("one")
        card = row.conditions
        assert card is row.conditions
        assert card.ref == row.ref and card.stages == row.stage_count == 1
        assert card.ids == (("EtOH", "64-17-5"),)
        assert card.citation == "Journal (2024)"
        assert card.warnings == ("a", "b")
        assert card.context == "title=Pilot study\nnotes=β"
        assert row.raw["conditions"]["components"][0]["identifiers"][1]["value"] == " 64-17-5 "
        assert "graph" not in vars(row) and "ingredient_names" not in vars(row)
    assert str(card) == f"{card.ref} | stages=1 | EtOH / 64-17-5 | Journal (2024) | !a, b"
    with pytest.raises(FrozenInstanceError):
        setattr(card, "stages", 2)
    with Database(snapshot) as db:
        assert db.get(card.ref).conditions == card


def test_stages_and_graph_status_remain_separate(snapshot: Path) -> None:
    with Database(snapshot) as db:
        first, pooled, unresolved = [row.conditions for row in db.reactions()]
        assert first.ref != pooled.ref and first.ids == pooled.ids
        assert "stages=2" in str(pooled)
        assert unresolved.stages is None and "stages=?" in str(unresolved)
        assert "unresolved" in unresolved.warnings
        assert "unresolved" not in first.warnings


@pytest.mark.parametrize("stages", [0, -1, True, "2", None])
def test_context_does_not_assign_identity_or_hide_ambiguous_stages(
    snapshot: Path, monkeypatch: pytest.MonkeyPatch, stages: Any,
) -> None:
    with Database(snapshot) as db:
        row = db.get("one")
        raw = row.raw
        raw["conditions"]["declared_stage_count"] = stages
        raw["conditions"]["components"] = [
            {"identifiers": [{"identifier_type": "cas", "value": "unknown-id"}],
             "source_role_hint": "catalyst"},
            {"identifiers": []},
            {"identifiers": [{"identifier_type": "name", "value": "a\nb"}]},
        ]
        raw["raw_fields"] = {
            "citation": "J. Example", "title": "Pd study", "catalyst_amd": "silica-supported",
            "reagent_amd": "added later", "notes": "pooled observations",
        }
        monkeypatch.setattr(Observation, "raw", property(lambda _: raw))
        card = row.conditions
        assert row.stage_count is card.stages is None
        assert card.ids == (("unknown-id",), (), ("a\nb",))
        assert card.citation == "J. Example"
        assert "catalyst_amd=silica-supported" in card.context
        assert "notes=pooled observations" in card.context
        assert "Pd" not in repr(card) and "unknown-id + ? + a b" in repr(card)
        assert len(str(card).splitlines()) == 1


def test_missing_source_and_empty_ingredients(snapshot: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    with Database(snapshot) as db:
        row = db.get("one")
        raw = row.raw
        raw["reaction"].pop("source_labels")
        raw.pop("raw_fields")
        raw["conditions"]["components"] = []
        monkeypatch.setattr(Observation, "raw", property(lambda _: raw))
        assert row.conditions.citation == row.reference
        missing = replace(row, reference="").conditions
        assert missing.context == "" and missing.ids == ()
        assert "no citation" in str(missing)
