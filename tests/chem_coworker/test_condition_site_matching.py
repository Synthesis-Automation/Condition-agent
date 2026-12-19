"""Reopen saved condition pools and filter only at verified partner edit atoms."""

from dataclasses import replace
from pathlib import Path

import pytest

from chem_coworker.scientific_workspace import ScientificWorkspace
from condition_recommender.generic_indexing import build_generic_index
from condition_recommender.shared_core_index import build_shared_core_index
from condition_recommender.sqlite_indexing import load_sqlite_generic_index, save_sqlite_generic_index
from reactive_taxonomy.reaction_graph import ReactionComponentView, build_reaction_graph
from reactive_taxonomy.site_matching import match_partner_sites
from tests.chem_coworker.test_workspace_condition_queries import AMINOPYRIDINE, ANILINE, QUERY, ROOT
from tests.condition_recommender.test_exact_reaction_mapping import MAPPED, QUERY as UNMAPPED
from tests.condition_recommender.test_shared_core_retrieval import record


_ARYL_AMINE = "[c]-[NH2]"


def _workspace(tmp_path: Path, *reactions: str) -> ScientificWorkspace:
    rows = [record(i, rxn) for i, rxn in enumerate(reactions, 1)]
    index = tmp_path / "conditions.sqlite"
    shared = tmp_path / "cores.sqlite"
    save_sqlite_generic_index(build_generic_index(rows), index)
    build_shared_core_index(load_sqlite_generic_index(index), shared)
    return ScientificWorkspace.create(
        tmp_path / "workspace", objective="Compare partner motifs", repository=ROOT,
        artifacts={"condition_index": index, "shared_core_index": shared},
    )


def test_local_partition_and_restore_preserve_scope_without_searching(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    workspace = _workspace(tmp_path, QUERY, ANILINE)
    query = workspace.conditions(QUERY)
    pool = query.search()
    comparison = query.compare(ANILINE)
    assert pool.query_graph is query.graph and pool.query_graph_origin == "submitted"
    assert pool.mapping_recovery is None and len(pool) == 2
    before = len(workspace.store.events())

    def reject_call(*args, **kwargs):
        pytest.fail("A local partition or resume issued a scientific call")

    monkeypatch.setattr(ScientificWorkspace, "run", reject_call)
    amine, = (p for p in pool.query_graph.partners if p.smiles == "Nc1ccccn1")
    split = pool.at_site(amine, AMINOPYRIDINE)
    assert [r.observation_id for r in split.matched] == ["obs-1"]
    assert [r.observation_id for r in split.absent] == ["obs-2"]
    assert not split.unresolved
    for subset in (split.matched, split.absent, split.unresolved):
        assert subset.artifact_ref == pool.artifact_ref and subset.warnings == pool.warnings
        assert subset.candidate_count == pool.candidate_count
        assert subset.candidate_truncated == pool.candidate_truncated
    # Both reactants contain this bond, but only its second SMARTS atom was edited.
    assert pool.at_site(amine, _ARYL_AMINE, atom=0).absent == pool
    assert pool.at_site(amine, _ARYL_AMINE, atom=1).matched == pool
    reopened = ScientificWorkspace(workspace.store.root)
    assert reopened.conditions(QUERY).resume(split.matched.artifact_ref) == pool
    with pytest.raises(ValueError, match="different reaction"):
        reopened.conditions(ANILINE).resume(pool.artifact_ref)
    with pytest.raises(ValueError, match="completed"):
        query.resume(comparison.artifact_ref)
    with pytest.raises(ValueError, match="recorded"):
        query.resume("sha256:" + "0" * 64)
    assert len(workspace.store.events()) == before


def test_recovered_graph_has_its_own_component_and_atom_coordinates(tmp_path: Path) -> None:
    workspace = _workspace(tmp_path, MAPPED)
    query = workspace.conditions(UNMAPPED)
    assert query.graph.status == "unresolved" and not query.graph.partners
    pool = query.search()
    assert pool.mapping_recovery.status == "recovered"
    assert pool.mapping_recovery.sources[0].observation_id == "obs-1"
    assert pool.mapping_recovery.mapped_reaction_smiles == MAPPED
    assert pool.query_graph_origin == "recovered" and pool.query_graph.status == "resolved"
    assert pool.query_graph == build_reaction_graph(MAPPED)
    # The aminophenol occurs first in the input and second in the recovered mapping.
    amine, = (p for p in pool.query_graph.partners if p.component_index == 1)
    assert len(pool.at_site(amine, _ARYL_AMINE, atom=1).matched) == 1
    assert query.resume(pool.artifact_ref) == pool
    assert query.graph.status == "unresolved"


def test_missing_or_ambiguous_partner_is_distinct_from_absent_motif() -> None:
    query = build_reaction_graph(QUERY)
    amine, = (p for p in query.partners if p.smiles == "Nc1ccccn1")
    analogue = build_reaction_graph(ANILINE)
    spectator = ReactionComponentView(2, amine.smiles)
    off_site = replace(analogue, reactants=(*analogue.reactants, spectator))
    duplicate = replace(amine, component_index=2)
    ambiguous = replace(query, partners=(*query.partners, duplicate))
    missing = replace(query, partners=tuple(p for p in query.partners if p != amine))
    unresolved = replace(query, status="unresolved", partners=(), edits=())
    assert match_partner_sites(
        query, amine, AMINOPYRIDINE, [query, off_site, ambiguous, missing, unresolved],
    ) == ("matched", "absent", "unresolved", "unresolved", "unresolved")
    nonunique = replace(amine, unique_anchor=False)
    assert match_partner_sites(
        replace(query, partners=(nonunique,)), nonunique, AMINOPYRIDINE, [query],
    ) == ("unresolved",)


def test_invalid_site_selections_are_rejected_even_for_an_empty_pool() -> None:
    query = build_reaction_graph(QUERY)
    partner = query.partners[0]
    with pytest.raises(ValueError, match="partner"):
        match_partner_sites(query, replace(partner, component_index=123), _ARYL_AMINE, [])
    for atom in (-1, 2, 1.0, False, 2**65):
        with pytest.raises(ValueError, match="atom"):
            match_partner_sites(query, partner, _ARYL_AMINE, [], atom=atom)
    for invalid in ("", "  ", "[", "[C] extra"):
        with pytest.raises(ValueError, match="SMARTS"):
            match_partner_sites(query, partner, invalid, [])
