"""Review only recorded condition leads, keeping each original report and receipt."""

from dataclasses import asdict, replace
from pathlib import Path

import pytest

from chem_coworker.scientific_workspace import ScientificWorkspace
from chem_coworker.scientific_workspace.core.store import canonical_bytes
from condition_recommender import assess_reaction_recipe
from condition_recommender.generic_indexing import build_generic_index
from condition_recommender.shared_core_index import build_shared_core_index
from condition_recommender.sqlite_indexing import load_sqlite_generic_index, save_sqlite_generic_index
from condition_registry import ConditionComponentInput, build_resolved_recipe_from_inputs
from tests.chem_coworker import test_recipe_materials
from tests.chem_coworker.test_workspace_condition_queries import ANILINE, QUERY, SEARCH, _arylation
from tests.chem_coworker.test_workspace_reported_experiments import _workspace
from tests.condition_recommender.test_reported_experiments import assay, catalog, source_record
from tests.condition_recommender.test_shared_core_retrieval import record


REVIEW = "review_condition_leads"
indexes = test_recipe_materials.indexes


@pytest.fixture(scope="module")
def review_indexes(tmp_path_factory: pytest.TempPathFactory, indexes: dict[str, Path]) -> dict[str, Path]:
    directory = tmp_path_factory.mktemp("condition_reviews")
    recipe = build_resolved_recipe_from_inputs([
        ConditionComponentInput("CO", "solvent", identifier_type="smiles", source_role_hint="solvent",
                                amount=4, amount_unit="mL"),
    ], temperature_c=25, time_h=3)
    rows = []
    for i, (rxn, measured) in enumerate((
        (ANILINE, 0), (_arylation("Nc1cccnc1"), None),
        (_arylation("Nc1ccc(C)cn1"), 62), (QUERY, 45),
    ), 1):
        row = record(i, rxn)
        reported = source_record(
            row["observation_id"], reaction=rxn,
            outcomes=[] if measured is None else [assay(measured, rxn.split(">>")[1])],
            conditions={"components": [test_recipe_materials._component("solvent", ("smiles", "CO"), volume=4)]},
        )
        row.update(
            source=reported["source"], yield_pct=measured,
            outcome_status="missing" if measured is None else "usable",
            resolved_recipe=asdict(recipe), resolved_recipe_id=recipe.recipe_id,
            resolved_recipe_core_id=recipe.recipe_core_id,
        )
        rows.append(row)
    index, shared = directory / "conditions.sqlite", directory / "shared.sqlite"
    save_sqlite_generic_index(build_generic_index(rows), index)
    build_shared_core_index(load_sqlite_generic_index(index), shared)
    # One indexed observation lacks a catalog record. A different record blocks transfer.
    rows[3]["source"]["source_transfer_blocked"] = True
    evidence = catalog(directory, [rows[0], rows[1], rows[3]])
    return {**indexes, "condition_index": index, "shared_core_index": shared, "evidence_catalog": evidence}


@pytest.fixture
def workspace(tmp_path: Path, review_indexes: dict[str, Path]) -> ScientificWorkspace:
    return _workspace(tmp_path / "workspace", **review_indexes)


def test_review_links_adverse_and_unreported_records_to_source_and_stock(workspace: ScientificWorkspace) -> None:
    query = workspace.conditions(QUERY)
    pool = query.search()
    review = query.review(pool)
    assert review.search_ref == pool.artifact_ref and not review.candidate_truncated
    assert len(review) == len(pool) == 4 and tuple(row.lead for row in review) == pool.hits
    assert workspace.store.events()[-1].evidence_refs == (pool.artifact_ref,)
    by_id = {row.lead.observation_id: row for row in review}
    zero, unknown = by_id["obs-1"], by_id["obs-2"]
    assert zero.link_status == unknown.link_status == "linked"
    assert zero.lead.outcome == "zero_yield" and zero.lead.excluded_by_low_yield
    assert zero.brief()["yield_pct"] == 0 and zero.brief()["outcome_status"] == "measured"
    assert unknown.lead.outcome == "unreported" and unknown.brief()["yield_pct"] is None
    assert unknown.brief()["outcome_status"] == "unreported"
    obs = zero.observation
    assert obs.artifact_ref == review.artifact_ref and obs.observation_id == zero.lead.observation_id
    assert canonical_bytes(zero.compatibility) == canonical_bytes(assess_reaction_recipe(QUERY, obs.recipe))
    assert zero.brief()["compatibility"] == zero.compatibility["status"]
    brief = workspace.call_summary(review.artifact_ref)["result_summary"]
    assert brief["reviews_omitted"] == 1 and brief["reviewed_count"] == 4
    detail = workspace.call_summary(review.artifact_ref, detailed=True)["result_summary"]
    assert detail["link_counts"] == review.summary()["link_counts"]
    checks = workspace.materials().check_recipe(obs)
    assert checks.source_ref == review.artifact_ref and checks.observation_id == "obs-1"
    assert checks[0].component == obs.report.components[0] and checks[0].identity.smiles == "CO"
    assert checks[0].local.status == "matched"
    assert workspace.store.events()[-1].evidence_refs == (review.artifact_ref,)


def test_missing_and_blocked_sources_remain_distinct_on_full_review(workspace: ScientificWorkspace) -> None:
    query = workspace.conditions(QUERY)
    pool = query.search()
    event = workspace.run(REVIEW, {"source_ref": pool.artifact_ref})
    review = query.resume_review(event.artifact_ref)
    summary = review.summary()
    assert summary["pool_count"] == summary["reviewed_count"] == 4
    assert summary["link_counts"] == {"linked": 2, "missing_observation": 1, "source_blocked": 1}
    assert summary["missing_observation_ids"] == ["obs-3"]
    assert summary["experimental_feasibility"] == "not_established"
    missing, blocked = (next(row for row in review if row.lead.observation_id == oid)
                        for oid in ("obs-3", "obs-4"))
    assert missing.observation is None and "INDEXED_OBSERVATION_MISSING_FROM_CATALOG" in missing.warnings
    assert blocked.observation.source_transfer_blocked and blocked.observation.yield_pct == 45
    assert "SOURCE_EVIDENCE_REQUIRES_REVIEW" in blocked.warnings
    for row in (missing, blocked):
        assert row.source_transfer_blocked and row.compatibility is None
        assert row.brief()["compatibility"] == "not_checked"


def test_selections_keep_search_scope_order_and_resume_without_calls(
    workspace: ScientificWorkspace, monkeypatch: pytest.MonkeyPatch,
) -> None:
    query = workspace.conditions(QUERY)
    pool = query.search(candidate_limit=2)
    assert pool.candidate_truncated and len(pool) == 2
    selected = query.review(list(reversed(pool.hits)))
    assert [row.lead for row in selected] == list(reversed(pool.hits))
    assert selected.candidate_truncated
    assert workspace.store.read_artifact(selected.artifact_ref)["arguments"]["positions"] == [1, 0]
    one, = query.review(pool.hits[1])
    assert one.lead == pool.hits[1]
    empty = query.review(pool.filter(lambda _: False))
    assert not empty and empty.summary()["pool_count"] == 2 and empty.candidate_truncated
    replay = workspace.replay(selected.artifact_ref)
    assert workspace.store.read_artifact(replay.artifact_ref)["matches"]

    def reject_call(*args, **kwargs):
        pytest.fail("Reopening a saved review must not repeat a scientific call")

    monkeypatch.setattr(ScientificWorkspace, "run", reject_call)
    reopened = ScientificWorkspace(workspace.store.root)
    restored = reopened.conditions(QUERY).resume_review(selected.artifact_ref)
    assert restored.rows == selected.rows and restored.summary() == selected.summary()
    with pytest.raises(ValueError):
        reopened.conditions(ANILINE).resume_review(selected.artifact_ref)


def test_review_rejects_modified_mixed_or_unbound_leads(workspace: ScientificWorkspace) -> None:
    query = workspace.conditions(QUERY)
    pool = query.search()
    first, second = pool.hits[:2]
    different = query.search(candidate_limit=1)
    before = len(workspace.store.events())
    for selection in (
        [], [first, first], [second, different.hits[0]],
        replace(first, recipe_id="forged"), replace(first, yield_pct=99),
        replace(pool, hits=(replace(first, reaction_smiles="CC>>CC"),)),
    ):
        with pytest.raises(ValueError):
            query.review(selection)
    with pytest.raises(ValueError):
        workspace.conditions(ANILINE).review(pool)
    with pytest.raises(ValueError):
        query.resume_review(pool.artifact_ref)
    assert len(workspace.store.events()) == before


def test_observation_navigation_checks_graph_and_recipe_in_addition_to_ids(workspace: ScientificWorkspace) -> None:
    pool = workspace.conditions(QUERY).search()
    lead = next(hit for hit in pool if hit.observation_id == "obs-1")
    library = workspace.precedents()
    for changed in (replace(lead, reaction_smiles="O>>CC"), replace(lead, recipe_id="other")):
        with pytest.raises(ValueError, match="selection"):
            library.from_search(changed)
    hit, = library.from_search(lead)
    obs = hit.observation
    for changed in (replace(obs, reaction_smiles="O>>CC"), replace(obs, recipe_id="other")):
        with pytest.raises(ValueError, match="Conflicting"):
            hit._check_link(changed)


def test_operation_rejects_invalid_positions_and_untrusted_search_receipts(workspace: ScientificWorkspace) -> None:
    pool = workspace.conditions(QUERY).search()
    saved = workspace.store.read_artifact(pool.artifact_ref)
    copied = workspace.store.append("derived_file", {**saved, "origin": "agent_authored"})
    mismatch = workspace.store.append("call", {**saved, "arguments": {"reaction_smiles": ANILINE}})
    failed = workspace.run(SEARCH, {"reaction_smiles": QUERY, "candidate_limit": 0})
    assert workspace.store.read_artifact(failed.artifact_ref)["execution_status"] == "error"
    for positions in ([False], [0, 0], [-1], [len(pool)]):
        event = workspace.run(REVIEW, {"source_ref": pool.artifact_ref, "positions": positions})
        assert workspace.store.read_artifact(event.artifact_ref)["execution_status"] == "error"
    for source in (copied, mismatch, failed):
        event = workspace.run(REVIEW, {"source_ref": source.artifact_ref})
        assert workspace.store.read_artifact(event.artifact_ref)["execution_status"] == "error"
