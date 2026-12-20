"""Local review navigation and verified evidence expansion without repeated retrieval."""

import json
from dataclasses import replace

import pytest

from chem_coworker.scientific_workspace import ScientificWorkspace
from chem_coworker.scientific_workspace.__main__ import main
from tests.chem_coworker import test_workspace_condition_reviews as fixtures

indexes = fixtures.indexes
review_indexes = fixtures.review_indexes
workspace = fixtures.workspace


def test_reuse_batch_in_site_order_and_reject_mismatched_leads(workspace: ScientificWorkspace) -> None:
    query = workspace.conditions(fixtures.QUERY)
    pool = query.search()
    other = query.search(candidate_limit=1)
    review = query.review(list(reversed(pool.hits)))
    before = len(workspace.store.events())
    subset = pool.filter(lambda h: h.observation_id in {"obs-1", "obs-4"})
    narrowed = review.for_leads(subset)
    assert [r.lead for r in narrowed] == list(subset)
    assert all(review.get(r.row_id) is r for r in narrowed)
    assert review.for_leads(pool).get(1) is review.get(1)
    assert not review.for_leads(pool.filter(lambda _: False))
    assert not review.select([])
    assert [r.row_id for r in review.select([3, 1])] == [3, 1]
    assert narrowed.artifact_ref == review.artifact_ref
    with pytest.raises(ValueError):
        narrowed.for_leads(pool)
    for wrong in (other, other.filter(lambda _: False), replace(pool, hits=(pool.get(1), pool.get(1))),
                  replace(pool, hits=(replace(pool.get(1), reaction_smiles="CC>>C"),))):
        with pytest.raises(ValueError):
            review.for_leads(wrong)
    for invalid in ([2, 2], [1, True], [0], [5], ["1"], "12", [1.0], {1}, [None]):
        with pytest.raises(ValueError):
            review.select(invalid)
    assert len(workspace.store.events()) == before


def test_exact_terms_and_agent_labels_preserve_multiplicity_and_other_rows(
    workspace: ScientificWorkspace,
) -> None:
    query = workspace.conditions(fixtures.QUERY)
    review = query.review(query.search())
    row = next(r for r in review if r.link_status == "linked")
    component = row.observation.report.components[0]
    named = replace(component, name="MeOH", name_basis="source")
    repeated = replace(named, stage_index=2)
    raw = replace(component, name="CO", raw_identifier="CO", identifier_type="smiles",
                  name_basis="raw_identifier")
    alternate = replace(named, name="Methanol")
    other_type = replace(named, identifier_type="name")

    def with_components(*parts):
        report = replace(row.observation.report, components=parts)
        return replace(row, observation=replace(row.observation, report=report))

    first = with_components(named, raw, repeated, other_type)
    second = replace(with_components(alternate), row_id=12)
    missing = next(r for r in review if not r.observation)
    selection = replace(review, rows=(missing, first, second))
    terms = selection.ingredients()
    assert len(terms) == 4 and terms.without_components == 1
    assert [t.name for t in terms] == ["MeOH", "CO", "MeOH", "Methanol"]
    entry = terms.get(1)
    assert entry.members.rows == (first,)
    assert [o.component_index for o in entry.occurrences] == [0, 2]
    assert entry.occurrences[1].component.stage_index == 2
    text = terms.preview(raw_only=True, columns=["raw_identifier"])
    assert "term_id | raw_identifier | flags" in text and "2 | CO | raw" in text and "MeOH" not in text
    assert "hidden named terms=3" in text and "rows without matching terms=2" in text
    names = terms.preview(named_only=True, columns=["name"], offset=1)
    assert "hidden raw terms=1" in names and "rows without matching terms=1" in names
    assert names.splitlines()[2:] == ["3 | MeOH | -", "4 | Methanol | -"]
    assert terms.get(4).members.rows == (second,)
    assert terms.preview().splitlines()[2].startswith("1 | MeOH | smiles | 1 | 2")
    for filters in ({"raw_only": True, "named_only": True}, {"named_only": 1}):
        with pytest.raises(ValueError):
            terms.preview(**filters)
    merged = terms.groups({1: "A", 4: "A"})
    assert merged.ungrouped_count == 1 and merged.get(1).rows == (missing,)
    assert merged.get(2).rows == (first, second)
    projected = merged.preview(grouped_only=True)
    assert "ungrouped rows hidden" in projected and projected.splitlines()[2].startswith("2 | ")
    coexist = terms.groups({1: "B", 2: "A", 3: "A", 4: "B"})
    assert [g.key for g in coexist] == [None, ("A", "B"), ("B",)]
    assert terms.get(1) == entry and first.observation.report.components == (named, raw, repeated, other_type)
    for bad in ({}, {1: " "}, {0: "tag"}, {True: "tag"}, {5: "tag"}, {1: None}):
        with pytest.raises(ValueError):
            terms.groups(bad)
    with pytest.raises(ValueError):
        terms.preview(raw_only=1)
    with pytest.raises(ValueError):
        merged.preview(grouped_only=1)


def test_named_marker_comparison_preserves_unassigned_and_repeated_source_evidence(
    workspace: ScientificWorkspace,
) -> None:
    q = workspace.conditions(fixtures.QUERY)
    review = q.review(q.search())
    before = len(workspace.store.events())
    first = next(row for row in review if row.lead.observation_id == "obs-1")
    other = next(row for row in review if row.lead.observation_id == "obs-2")
    report = first.observation.report
    component = report.components[0]
    raw = replace(component, name="CO", raw_identifier="CO", name_basis="raw_identifier")
    named = replace(component, name="Methanol", name_basis="registry")
    changed = replace(report, components=(raw, named, named))
    one = replace(first, observation=replace(first.observation, report=changed))
    two = replace(one, row_id=11, source_transfer_blocked=True)
    other_report = replace(other.observation.report, components=(raw,))
    unknown = replace(other, observation=replace(other.observation, report=other_report))
    subset = replace(review, rows=(unknown, two, one))

    terms = subset.ingredients()
    view = terms.preview(named_only=True, columns=["name", "rows", "refs", "occurrences"])
    assert "2 | Methanol | 2 | 1 | 4 | includes blocked" in view
    assert "rows without matching terms=1" in view
    groups = terms.groups({2: "chosen marker"})
    assert groups.ungrouped().rows == (unknown,)
    assert groups.get(2).rows == (two, one)
    assert groups.get(2).get(11).observation.report.components == (raw, named, named)
    summary = groups.preview(grouped_only=True, columns=["key", "n", "measured_ids", "adverse_ids"])
    assert "blocked=1" in summary and "zero=2" in summary and "11, " in summary
    assert "0 of 0" in review.select([]).ingredients().preview(named_only=True)
    assert len(workspace.store.events()) == before


def test_packet_reloads_verified_sources_and_cli_keeps_selected_order(
    workspace: ScientificWorkspace, capsys: pytest.CaptureFixture[str],
) -> None:
    q = workspace.conditions(fixtures.QUERY)
    pool = q.search()
    review = q.review(pool)
    before = len(workspace.store.events())
    original = next(row for row in review if row.link_status == "linked")
    original.observation.report.reference["raw_reference"] = "local change"
    ids = [original.row_id, next(row.row_id for row in review if row.link_status == "missing_observation")]
    packet = q.evidence(review.artifact_ref, ids)
    assert packet["records"][0]["citation"] != "local change"
    assert packet["records"][1]["source_transfer_blocked"]
    assert [item["row_id"] for item in packet["records"]] == ids
    for invalid in ([], [1, 1], [True], [False], ["1"], [0], [-1], [5], list(range(1, 12)), "1"):
        with pytest.raises(ValueError):
            q.evidence(review.artifact_ref, invalid)
    with pytest.raises(ValueError):
        workspace.conditions(fixtures.ANILINE).evidence(review.artifact_ref, [1])
    with pytest.raises(ValueError):
        q.evidence(pool.artifact_ref, [1])
    capsys.readouterr()
    args = ["condition-evidence", str(workspace.store.root)]
    assert main([*args, review.artifact_ref, *map(str, ids)]) == 0
    assert json.loads(capsys.readouterr().out) == packet
    assert main([*args, pool.artifact_ref, "1"]) == 1
    assert len(workspace.store.events()) == before


def test_mixed_positions_and_changed_lead_identity_fail_closed(workspace: ScientificWorkspace) -> None:
    q = workspace.conditions(fixtures.QUERY)
    pool = q.search()
    review = q.review(pool)
    for change in ({"position": -1}, {"position": False}, {"position": 1}, {"reaction_id": "wrong"}):
        saved = workspace.store.read_artifact(review.artifact_ref)
        saved["result"]["reviews"][0].update(change)
        forged = workspace.store.append("call", saved, evidence_refs=(pool.artifact_ref,))
        with pytest.raises(ValueError):
            q.evidence(forged.artifact_ref, [1])
