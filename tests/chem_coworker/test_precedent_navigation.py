"""Direction, identity and evidence checks for navigating observed route branches."""

from dataclasses import replace
from pathlib import Path
import sqlite3

import pytest

from chem_coworker.scientific_workspace import InvestigationStore, ScientificWorkspace
from chem_coworker.scientific_workspace.core.baseline import (
    artifact_identity, code_manifest, environment_versions,
)
from chem_coworker.scientific_workspace.precedent_routes import neighbors
from chem_coworker.scientific_workspace.precedents import Observation
from tests.chem_coworker.test_workspace_route_examples import ROOT, _artifacts, _workspace


def _custom(tmp_path: Path, paths: dict[str, Path]) -> ScientificWorkspace:
    baseline = {
        "repository": str(ROOT), "code_files": code_manifest(ROOT),
        "environment": environment_versions(),
        "artifacts": {k: artifact_identity(v) for k, v in paths.items()},
    }
    InvestigationStore.create(tmp_path / "workspace", objective="Inspect graph joins", baseline=baseline)
    return ScientificWorkspace(tmp_path / "workspace")


def _get(workspace: ScientificWorkspace, oid: str = "obs-root") -> Observation:
    return workspace.precedents().get_observation(oid)


def test_branched_neighbors_are_graph_checked_in_one_recorded_batch(tmp_path: Path) -> None:
    workspace = _workspace(tmp_path)
    source = _get(workspace)
    page = source.upstream()
    assert page.status == "checked" and page.total == 1 and len(page) == 2
    assert {link.observation_id for link in page} == {"obs-methanol", "obs-ethyl_bromide"}
    assert all(link.status == "inferred_connectivity" and link.inferred for link in page)
    assert all(link.route_id == "US_TEST_0" and link.artifact_ref == page.artifact_ref for link in page)
    assert all(link.reaction_smiles and link.connectivity_scope for link in page)
    # This fixture has a scalar without a verified target measurement.
    assert all(link.observation.report and link.observation.yield_pct is None for link in page)
    assert all(link.source_transfer_blocked == link.observation.source_transfer_blocked for link in page)
    seed, routes, reports = workspace.store.events()
    assert routes.evidence_refs == (seed.artifact_ref,)
    assert reports.evidence_refs == (routes.artifact_ref,)
    assert all(link.observation_ref == reports.artifact_ref for link in page)
    assert page.observation_refs == (reports.artifact_ref,)
    assert workspace.store.read_artifact(routes.artifact_ref)["arguments"]["include_tree"]
    assert workspace.store.read_artifact(reports.artifact_ref)["operation"] == "read_precedent_observations"
    assert not source.downstream().links
    step, = _get(workspace, "obs-methanol").downstream()
    assert step.observation_id == source.observation_id


def test_route_pages_do_not_split_or_mix_branches(tmp_path: Path) -> None:
    workspace = _custom(tmp_path, _artifacts(tmp_path, duplicate=True))
    source = _get(workspace)
    first = source.upstream(limit=1)
    assert first.total == 2 and first.next_offset == 1 and len(first.links) == 2
    second = source.upstream(offset=first.next_offset, limit=1)
    assert second.offset == 1 and second.next_offset is None
    assert {link.route_id for link in first} == {"US_OTHER_1"}
    assert {link.route_id for link in second} == {"US_TEST_0"}
    assert first.artifact_ref != second.artifact_ref


def test_seed_and_neighbor_must_both_match_the_source_graph(tmp_path: Path) -> None:
    workspace = _custom(tmp_path, _artifacts(tmp_path, conflict=True))
    page = _get(workspace).upstream()
    assert page.status == "partial"
    valid, = [link for link in page if link.observation_id]
    assert valid.observation_id == "obs-methanol"
    failed, = [link for link in page if link.observation_id is None]
    assert failed.status == "reaction_graph_mismatch" and failed.reaction_smiles
    reverse = _get(workspace, "obs-ethyl_bromide").downstream()
    assert reverse.status == "unresolved" and not reverse.links
    assert reverse.warnings == ("US_TEST_0:seed_graph_mismatch",)


def test_ambiguous_member_is_a_route_lead_without_an_assigned_observation(tmp_path: Path) -> None:
    paths = _artifacts(tmp_path)
    with sqlite3.connect(paths["route_catalog"]) as db:
        db.execute("INSERT INTO step_observations VALUES (0,'methanol','obs-other')")
    workspace = _custom(tmp_path, paths)
    page = _get(workspace).upstream()
    ambiguous, = [link for link in page if link.status == "ambiguous"]
    assert ambiguous.observation_id is None and ambiguous.observation_ref is None
    assert page.status == "partial" and ambiguous.reaction_smiles
    reverse = _get(workspace, "obs-methanol").downstream()
    assert reverse.status == "unresolved" and not reverse.links
    assert reverse.warnings == ("US_TEST_0:ambiguous",)


@pytest.mark.parametrize("oid,reason", [
    ("obs-methanol", "ambiguous_membership"), ("obs-missing", "missing_observation"),
])
def test_nonunique_or_missing_observation_keeps_the_route_step(
    tmp_path: Path, oid: str, reason: str,
) -> None:
    paths = _artifacts(tmp_path)
    with sqlite3.connect(paths["route_catalog"]) as db:
        db.execute("UPDATE step_observations SET observation_id=? WHERE reaction_id='ethyl_bromide'", (oid,))
    page = _get(_custom(tmp_path, paths)).upstream()
    assert len(page) == 2
    withheld = [link for link in page if link.observation is None]
    assert len(withheld) == (2 if oid == "obs-methanol" else 1)
    assert all(link.status == reason and link.reaction_smiles for link in withheld)
    assert all(link.source_transfer_blocked is None for link in withheld)


def test_missing_catalog_or_supplemental_source_does_not_imply_no_neighbors(tmp_path: Path) -> None:
    paths = _artifacts(tmp_path)
    workspace = _custom(tmp_path, {"evidence_catalog": paths["evidence_catalog"]})
    source = _get(workspace)
    absent = source.upstream()
    assert absent.status == "catalog_unavailable" and absent.total is None
    assert absent.warnings == ("route_catalog",)
    supplemental = replace(source, primary_catalog=False).downstream()
    assert supplemental.status == "catalog_unavailable" and supplemental.total is None
    assert supplemental.warnings == ("supplemental_observation",)
    disputed = replace(source, report=None).upstream()
    assert disputed.status == "unresolved" and not disputed.links
    assert disputed.warnings == ("unverified_source_materials",)
    assert len(workspace.store.events()) == 1


def test_validate_paging_and_direction_before_calling_any_tool(tmp_path: Path) -> None:
    workspace = _workspace(tmp_path)
    source = _get(workspace)
    for direction, offset, limit in (
        ("invalid", 0, 10), ("upstream", False, 2), ("upstream", -1, 1),
        ("downstream", 0, 21), ("downstream", 0, True), ("downstream", 0, 0),
    ):
        with pytest.raises(ValueError):
            neighbors(workspace, source, direction, offset=offset, limit=limit)
    assert len(workspace.store.events()) == 1
