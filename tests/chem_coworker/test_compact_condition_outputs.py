"""Interactive condition views retain evidence, row identity and screening uncertainty."""

from dataclasses import replace

import pytest

from chem_coworker.scientific_workspace import ScientificWorkspace
from chem_coworker.scientific_workspace import conditions
from chem_coworker.scientific_workspace.__main__ import main
from chem_coworker.scientific_workspace.views.compact_calls import render_call
from chem_coworker.scientific_workspace.views.tables import get_row, render_table
from tests.chem_coworker import test_workspace_condition_reviews as fixtures

QUERY = fixtures.QUERY
indexes = fixtures.indexes
review_indexes = fixtures.review_indexes
workspace = fixtures.workspace


def test_paging_and_cli_expand_exact_source_without_new_calls(
    workspace: ScientificWorkspace, capsys: pytest.CaptureFixture[str],
) -> None:
    q = workspace.conditions(QUERY)
    pool = q.search()
    review = q.review(pool)
    event = workspace.store.events()[-1]
    count = len(workspace.store.events())
    assert pool.get(1) == review.get(1).lead
    assert "indexed only" in pool.preview()
    assert workspace.preview(pool.artifact_ref) == pool.preview()
    text = review.preview()
    assert "0%" in text and "unreported" in text and "BLOCKED" in text
    assert "missing_observation" in text and "source_blocked" in text
    assert "unverified" in text and "sha256:" not in text and len(text.splitlines()) == 6
    assert text == workspace.preview(event) == workspace.preview(review.artifact_ref)
    assert "artifact_ref" not in repr(review) and "recipe_id" not in repr(review.get(1))
    assert "graph" not in repr(pool.get(1))
    for row in review:
        assert row.brief()["observation_id"] == row.lead.observation_id
        assert review.get(row.row_id) is row
    capsys.readouterr()
    assert main(["preview", str(workspace.store.root), review.artifact_ref, "--columns", "yield",
                 "--limit", "1", "--offset", "1"]) == 0
    assert capsys.readouterr().out.strip() == review.preview(columns=["yield"], limit=1, offset=1)
    assert len(workspace.store.events()) == count


def test_filtered_groups_keep_original_review_ids_and_counts(workspace: ScientificWorkspace) -> None:
    q = workspace.conditions(QUERY)
    pool = q.search()
    review = q.review(list(reversed(pool.hits)))
    selected = review.filter(lambda row: row.row_id in (2, 4))
    assert [r.row_id for r in selected] == [2, 4]
    assert selected.get(4) is review.get(4)
    assert selected.preview(offset=1).splitlines()[2].startswith("4 | ")
    for invalid in (1, 0, -1, True, 2.0, "4"):
        with pytest.raises(ValueError):
            selected.get(invalid)
    grouped = review.group_by(lambda row: row.link_status)
    assert review.counts(lambda row: row.link_status) == review.summary()["link_counts"]
    linked = grouped["linked"]
    assert linked.summary()["link_counts"] == {"linked": 2}
    assert linked.summary()["missing_observation_ids"] == []
    assert linked.summary()["outcome_counts"] == {"measured": 1, "unreported": 1}
    assert linked.summary()["pool_count"] == 4 and review.summary()["reviewed_count"] == 4
    assert linked.summary()["reviewed_count"] == 2 and linked.artifact_ref == review.artifact_ref
    assert len(review.representatives(lambda row: row.link_status)) == 3
    assert len(review.representatives(lambda row: None)) == 4
    empty = selected.filter(lambda _: False)
    assert empty.summary()["compatibility_counts"] == {} and "0 of 0" in empty.preview()
    assert q.resume_review(review.artifact_ref).get(4).source == selected.get(4).source


def test_preview_needs_no_query_featurization_and_flags_unusable_numbers(
    workspace: ScientificWorkspace, monkeypatch: pytest.MonkeyPatch,
) -> None:
    q = workspace.conditions(QUERY)
    pool = q.search()
    review = q.review(pool)
    hit = replace(pool.get(1), outcome="unusable", yield_pct=24.0, yield_measurement_bases=("UV area",))
    view = replace(pool, hits=(hit,)).preview()
    assert "unusable" in view and "24%" not in view
    assert "unresolved" in replace(pool, hits=(), status="unresolved").preview()
    assert "unreported" in review.preview(columns=["ingredients"])

    def reject_graph(*args, **kwargs):
        pytest.fail("A saved preview must not featurize the target")

    monkeypatch.setattr(conditions, "build_reaction_graph", reject_graph)
    assert workspace.preview(pool.artifact_ref) == pool.preview()
    assert workspace.preview(review.artifact_ref) == review.preview()
    assert workspace.conditions(QUERY).resume_review(review.artifact_ref).rows == review.rows


def test_conflicting_catalog_outcomes_do_not_count_as_attributed(workspace: ScientificWorkspace) -> None:
    from chem_coworker.scientific_workspace.condition_reviews import _restore

    q = workspace.conditions(QUERY)
    pool = q.search()
    hit = next(item for item in pool if item.observation_id == "obs-1")
    review = q.review(hit)
    data = workspace.store.read_artifact(review.artifact_ref)["result"]
    assert data["outcome_counts"] == {"measured": 1}
    data["reviews"][0].update(link_status="outcome_conflict", source_transfer_blocked=True, compatibility=None)
    conflict = _restore(q, pool, review.artifact_ref, data)
    assert conflict.summary()["outcome_counts"] == {"unverified": 1}
    assert conflict.get(1).observation is None
    assert "outcome_conflict" in conflict.preview() and "0%" not in conflict.preview()


def test_full_fields_and_compact_unresolved_ingredients(workspace: ScientificWorkspace) -> None:
    q = workspace.conditions(QUERY)
    review = q.review(q.search(candidate_limit=4))
    row = next(r for r in review if r.link_status == "linked")
    report = row.observation.report
    component = replace(report.components[0], name="Methanol", name_basis="source")
    raw = replace(component, name="123-45-6", raw_identifier="123-45-6",
                  name_basis="raw_identifier", identifier_type="cas")
    extra = replace(component, name="unknown ligand", source_role="other")
    report = replace(report, components=(component, extra, raw, raw))
    row = replace(row, observation=replace(row.observation, report=report),
                  compatibility={"status": "conflict", "hard_conflicts": ["test"]})
    selected = replace(review, rows=(row,))
    preview = selected.preview()
    assert "+2 raw" in preview and "unknown ligand" in preview and "CONFLICT" in preview
    assert "123-45-6" not in preview and "123-45-6" in selected.preview(columns=["raw_identifiers"])
    assert "CONFLICT" in selected.preview(columns=["solvents"])
    fields = row.fields()
    assert fields["raw_identifiers"][-2:] == ("123-45-6", "123-45-6")
    assert fields["ingredients"] == (component.name, extra.name, raw.name, raw.name)
    assert fields["solvents"] and fields["substance_ids"] and fields["roles"]
    pytest.importorskip("pandas")
    frame = selected.to_dataframe()
    assert frame.iloc[0]["id"] == row.row_id and frame.iloc[0]["ingredients"] == fields["ingredients"]
    assert frame.iloc[0]["reference_id"] == row.lead.reference_id
    assert "reaction_smiles" not in selected.to_dataframe(["ingredients"]).columns
    assert list(review.filter(lambda _: False).to_dataframe(["source"]).columns) == ["id", "source", "flags"]


def test_projection_bounds_control_characters_and_invalid_choices() -> None:
    data = [{"id": 5, "x": "value |\nsecond" + "C" * 200, "flags": "check"}]
    options = dict(title="test", available=("id", "x", "flags"), default=("x",))
    text = render_table(data, **options)
    assert "truncated" in text and "…" in text and len(text.splitlines()) == 3
    assert r"value \| second" in text and text.endswith(" | check")
    assert render_table(data, columns=["flags", "id", "x"], **options) == text
    assert "0 of 1" in render_table(data, offset=1, **options)
    for kwargs in ({"columns": "x"}, {"columns": []}, {"columns": ["x", "x"]}, {"columns": ["other"]},
                   {"limit": 51}, {"limit": 0}, {"offset": -1}, {"offset": True}):
        with pytest.raises(ValueError):
            render_table(data, **options, **kwargs)
    for invalid in (-1, 0, True, "1", 2):
        with pytest.raises(ValueError):
            get_row(data, invalid)


def test_brief_has_source_screen_and_full_details_on_demand(workspace: ScientificWorkspace) -> None:
    q = workspace.conditions(QUERY)
    review = q.review(q.search())
    before = len(workspace.store.events())
    for row in review:
        short = row.brief()
        full = row.brief(detailed=True)
        assert short["id"] == row.row_id and short["source"] == row.source
        assert short["flags"] == row.fields()["flags"]
        for field in ("observation_id", "reference_id", "yield_pct", "outcome_status",
                      "ingredients", "measurement_bases", "link_status", "condition_status",
                      "source_transfer_blocked", "compatibility", "hard_conflicts",
                      "capability_coverage", "unresolved_requirements", "excluded_by_low_yield"):
            assert short[field] == full[field]
        assert {"reaction_smiles", "covered", "missing", "source_only", "recipe_id"}.isdisjoint(short)
        assert full["reaction_smiles"] == row.lead.reaction_smiles
        assert full["missing"] == [r.key for r in row.lead.missing]
        assert full["warnings"] == row.warnings
        assert full["missing_operating_fields"] == row.missing_operating_fields
        if row.source_transfer_blocked:
            assert "BLOCKED" in short["flags"]
    conflict = replace(review.get(1), compatibility={"hard_conflicts": ["test"], "status": "conflict"})
    assert "CONFLICT" in conflict.brief()["flags"]
    assert len(workspace.store.events()) == before


def test_page_notes_follow_visible_rows_and_explicit_columns(workspace: ScientificWorkspace) -> None:
    pool = workspace.conditions(QUERY).search()
    a = replace(pool.get(1), level="one", status="seen", outcome="measured",
                yield_pct=71, yield_measurement_bases=("isolated",), excluded_by_low_yield=False)
    b = replace(a, level="two", status="other", yield_pct=0,
                yield_measurement_bases=("area",), excluded_by_low_yield=True)
    selection = replace(pool, hits=(b, a, a))
    page = selection.preview(offset=1, limit=2)
    assert "page level: one" in page and "page context: seen" in page
    assert "yield basis: isolated" in page and "low yield excluded" not in page
    assert "level" not in page.splitlines()[1] and "context" not in page.splitlines()[1]
    assert page.splitlines()[2].startswith("2 | ")
    assert "low yield excluded" in selection.preview(limit=1)
    assert "level | context" in selection.preview(limit=2)
    assert "level | context" in selection.preview(columns=["level", "context"], offset=1)
    with pytest.raises(ValueError, match="empty"):
        pool.filter(lambda _: False).get(1)


def test_ranked_preview_keeps_unassigned_components_and_retrieval_scope() -> None:
    payload = {"operation": "recommend_conditions", "execution_status": "completed", "result": {
        "search_scope": "automatic", "recommendations": [{
            "rank": 1, "retrieval_level": "generic", "reference_support": 2,
            "compatibility_status": "unknown", "cautions": ["partial"],
            "resolved_recipe": {"other_components": [{"raw_identifier": "unassigned"}],
                                "ligands": [{"canonical_name": "ligand name"}]},
        }],
    }}
    view = render_call(payload)
    for part in ("automatic", "generic", "unassigned", "ligand name", "unknown", "partial"):
        assert part in view
