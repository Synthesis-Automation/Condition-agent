"""Agent entry points should be short, executable and consistent across callers."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from chem_coworker.scientific_workspace import ScientificWorkspace
from chem_coworker.scientific_workspace.__main__ import main
from chem_coworker.scientific_workspace.console import ScientificConsole
from chem_coworker.scientific_workspace.views.helper_help import HELPER_EXAMPLES
from tests.chem_coworker import test_precedent_library_search, test_workspace_condition_reviews as fixtures

indexes = fixtures.indexes
review_indexes = fixtures.review_indexes
workspace = fixtures.workspace
library_root = test_precedent_library_search.library_root


def test_starter_help_needs_neither_catalogue_nor_scientific_call(
    workspace: ScientificWorkspace, capsys: pytest.CaptureFixture[str], monkeypatch: pytest.MonkeyPatch,
) -> None:
    before = len(workspace.store.events())

    def unexpected_catalogue() -> None:
        pytest.fail("Starter help should only inspect public Python helpers")

    monkeypatch.setattr(workspace.operations, "catalog", unexpected_catalogue)
    entries = workspace.help()
    names = ["conditions", "precedents", "materials"]
    assert [entry["name"] for entry in entries] == names
    assert entries == workspace.help(names)
    assert len(json.dumps(entries)) < 1800
    assert all(entry["example"].endswith(".preview())") for entry in entries)
    assert "ingredients()" not in entries[0]["example"]
    assert ScientificConsole(workspace).dispatch({"action": "help"}) == {"help": entries}
    for selected in ([], ["conditions"]):
        assert main(["help", str(workspace.store.root), *selected]) == 0
        assert json.loads(capsys.readouterr().out) == (entries[:1] if selected else entries)
    for invalid in ([], ["conditions"] * 11, [None], [False], [["materials"]]):
        with pytest.raises(ValueError, match="1..10"):
            workspace.help(invalid)
    assert len(workspace.store.events()) == before


def test_named_help_preserves_raw_operations_and_guides_unknown_names(workspace: ScientificWorkspace) -> None:
    names = ["materials", "analyze_reaction", "conditions"]
    entries = workspace.help(names)
    assert [e["name"] for e in entries] == names
    assert "signature" in entries[0] and "required_artifacts" in entries[1]
    with pytest.raises(ValueError, match=r"help\(obj.method\)"):
        workspace.help("db.find_molecule")


def test_help_discovers_workspace_methods_without_adding_starters(
    workspace: ScientificWorkspace, monkeypatch: pytest.MonkeyPatch,
) -> None:
    def unexpected_catalogue() -> None:
        pytest.fail("Python method help should not load operation schemas")

    before = len(workspace.store.events())
    with monkeypatch.context() as patch:
        patch.setattr(workspace.operations, "catalog", unexpected_catalogue)
        methods = ["capabilities", "describe", "session", "replay", "help"]
        items = workspace.help(methods)
        assert [item["name"] for item in items] == methods
        assert all(item["signature"] and item["description"] for item in items)
        assert "512" in workspace.help("conditions")[0]["description"]
        assert len(workspace.help()) == 3
    for name in ("__init__", "store", "operations", "conditions.__globals__"):
        with pytest.raises(ValueError, match="Unknown public"):
            workspace.help(name)
    assert len(workspace.store.events()) == before


@pytest.mark.parametrize(("name", "result"), [("conditions", "review"), ("materials", "checks")])
def test_starter_examples_use_public_views(
    workspace: ScientificWorkspace, capsys: pytest.CaptureFixture[str], name: str, result: str,
) -> None:
    scope = {"w": workspace, "rxn": fixtures.QUERY}
    exec(HELPER_EXAMPLES[name], scope)
    assert capsys.readouterr().out.strip() == scope[result].preview()


def test_precedent_example_uses_public_view(library_root: Path, capsys: pytest.CaptureFixture[str]) -> None:
    scope = {"w": ScientificWorkspace(library_root)}
    exec(HELPER_EXAMPLES["precedents"], scope)
    assert capsys.readouterr().out.strip() == scope["page"].preview()


def test_filtered_lead_numbers_are_not_review_ids(workspace: ScientificWorkspace) -> None:
    q = workspace.conditions(fixtures.QUERY)
    pool = q.search()
    review = q.review(pool)
    part = pool.filter(lambda hit: hit is pool.get(3))
    assert "id and S# local to this selection" in part.preview()
    selection = review.for_leads(part)
    assert "review IDs" in selection.preview()
    assert selection.get(3).lead == part.get(1)
    assert selection.preview().splitlines()[2].startswith("3 | ")
    with pytest.raises(ValueError):
        selection.get(1)
    packet = q.evidence(review.artifact_ref, [selection.get(3).row_id])
    assert packet["records"][0]["observation_id"] == part.get(1).observation_id
