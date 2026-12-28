"""Controlled graph probes for the experimental transfer and consolidation rules."""
from dataclasses import asdict, replace
from operator import eq

import networkx as nx
import pytest

from core_retrosynthesis.generic_library import build_generic_library
from retro_poc.scope_benchmark import evaluate, summarize
from retro_poc.scope_gate import withhold
from retro_poc.scope_merge import consolidate, query_graph
from retro_poc.scope_profile import profile, outcome_status
from retro_poc.scope_rank import ScopeIndex, order
from retro_poc.scope_review import local_partners, queue, workload


def _bromination(tail: str) -> str:
    return f"[CH3:1]{tail}.Br[Br:2]>>[Br:2][CH2:1]{tail}"


PHENYL = "[c:3]1[cH:4][cH:5][cH:6][cH:7][cH:8]1"
BENZYL = _bromination(PHENYL)
ETHYL = _bromination("[CH3:3]")
KETONE = _bromination("[C:3](=[O:4])[CH3:5]")
QUERY_A = "[#6:1]-[#8&H0:2]-[#6:3]-[#6:4]>>[#35]-[#6:3]-[#6:4].[#8&H1:2]-[#6:1]"
QUERY_B = "[#6:1]-[#6:2]-[#8&H0:3]-[#6:4]>>[#6:1]-[#6:2]-[#35].[#8&H1:3]-[#6:4]"


def _same(a: str, b: str) -> bool:
    return nx.is_isomorphic(query_graph(a), query_graph(b), node_match=eq, edge_match=eq)


def test_graph_relabel_and_traversal() -> None:
    assert _same(QUERY_A, QUERY_B)
    assert _same(QUERY_A, QUERY_A.replace(":4]", ":99]"))
    assert not _same(QUERY_A, QUERY_B.replace("&H0", "&H1"))
    assert not _same(QUERY_A, QUERY_B.replace("]-[#35]", "]=[#35]"))
    assert not _same(QUERY_A, QUERY_B.replace(">>[#6:1]-[#6:2]", ">>[#6:2]-[#6:1]"))


@pytest.mark.parametrize("value", ["[C@:1]>>[C:1]", "[C:1][C:1]>>C", "[$(C=O)]>>O", "C"])
def test_unsupported_queries_remain_distinct(value: str) -> None:
    assert query_graph(value) is None


def test_replayed_merge_preserves_all_links() -> None:
    sources = {"a": "BrCc1ccccc1.Oc1ccccc1>>c1ccc(OCc2ccccc2)cc1", "b": "CCBr.Oc1ccccc1>>CCOc1ccccc1"}
    lib = build_generic_library([dict(reaction_smiles=r, reaction_id=k, reference_id=k)
                                 for k, r in sources.items()], levels=("L2",), admission_mode="data_driven")
    assert len(lib.templates) == 2
    evidence = {p.reaction_id: dict(precursors=p.precursor_smiles, product=p.product_smiles,
                                    reference=p.reference_id, templates=[t.template_id])
                for t in lib.templates for p in t.precedents}
    compact, aliases, report = consolidate(lib, evidence)
    assert len(compact.templates) == 1
    head = compact.templates[0]
    assert head.observation_support == head.independent_reference_support == 2
    assert {p.reaction_id for p in head.precedents} == {"a", "b"}
    assert report["displaced_links_replayed"] == 1
    assert set(aliases[head.template_id]) == {t.template_id for t in lib.templates}
    assert compact.completion_groups[0].template_ids == (head.template_id,)
    assert compact.retrieval_index is not None
    wrong = {k: dict(v, precursors="C") for k, v in evidence.items()}
    assert len(consolidate(lib, wrong)[0].templates) == 2
    mixed = replace(lib, templates=(lib.templates[0], replace(lib.templates[1], stereo_policy="relaxed")))
    assert len(consolidate(mixed, evidence)[0].templates) == 2


def test_same_edit_distinct_activation() -> None:
    benzyl, ethyl, ketone = map(profile, (BENZYL, ETHYL, KETONE))
    assert benzyl.center == ethyl.center == ketone.center
    assert len({benzyl.local, ethyl.local, ketone.local}) == 3
    assert "benzylic" in str(benzyl.local)
    assert "DOUBLE.O" in str(ketone.local)
    assert "beta-H" in str(ethyl.local)
    assert profile(ETHYL.replace(":2]", ":88]")) == ethyl
    assert profile("Br[Br:2].[CH3:1][CH3:3]>>[CH3:3][CH2:1][Br:2]") == ethyl


def test_ring_closure_is_not_two_components() -> None:
    ring = profile("Br[CH2:1][CH2:2][CH2:3][OH:4]>>[CH2:1]1[CH2:2][CH2:3][O:4]1")
    pair = profile("Br[CH2:1][CH3:2].[CH3:3][OH:4]>>[CH2:1]([CH3:2])[O:4][CH3:3]")
    assert (ring.contributors, pair.contributors) == (1, 2)


def test_directing_group_position_is_bound_to_edited_atom() -> None:
    ring = "[CH3:1][O:2][c:3]1[cH:4][cH:5][cH:6][cH:7][cH:8]1"
    reagent = "[CH3:9][C:10](=[O:11])Cl"
    results = []
    for position in (4, 5, 6):
        product = ring.replace(f"[cH:{position}]", f"[c:{position}]([C:10](=[O:11])[CH3:9])")
        results.append(profile(ring + "." + reagent + ">>" + product))
    assert len({v.local for v in results}) == 1
    assert len({v.positions for v in results}) == 3
    assert all(text in str(v.positions) for text, v in zip(("ortho", "meta", "para"), results))


@pytest.mark.parametrize("mapped", ["C>>CC", "[CH3:1][CH3:1]>>[CH3:1]", "[C:1]>>[O:1]",
                                     "[CH4:1]>>[CH4:1]", "[C:1]>>[C:1]C"])
def test_unresolved_mappings(mapped: str) -> None:
    assert profile(mapped) is None


def _candidate(mapped: str) -> dict:
    return dict(template_id="t", mapped=mapped, round_trip="verified_signature", compatibility="pass")


def test_outcome_ambiguity_and_missing_measurements() -> None:
    assert outcome_status({}) == "unmeasured"
    pair = [{"outcome_type": "reported_yield_pct", "value": v} for v in (0, 60)]
    assert outcome_status(dict(outcomes=pair)) == "conflicting"
    assert outcome_status(dict(outcomes=pair[:1])) == "nonpositive"
    assert outcome_status(dict(outcomes=pair[1:])) == "positive"


def test_scope_selection_and_reference_deduplication() -> None:
    rows = {rid: dict(profile=asdict(profile(rxn)), outcome=status)
            for rid, rxn, status in [("a", ETHYL, "unmeasured"), ("b", ETHYL, "positive"),
                                     ("c", KETONE, "conflicting"), ("d", BENZYL, "positive")]}
    evidence = {r: dict(templates=["t", "u"], reference="one", precursors="x",
                        source_transfer_blocked=r == "d") for r in rows}
    idx = ScopeIndex(evidence, rows, {"t": ["t", "u"]})
    direct = idx.assess(_candidate(ETHYL))
    assert direct["total"] == 4 and direct["profiled"] == 3
    assert direct["references"] == direct["positive_yields"] == direct["distinct_inputs"] == 1
    assert direct["examples"] == ["b", "a"]
    assert idx.assess(_candidate(KETONE))["status"] == "assay_caution"
    weak = idx.assess(_candidate(BENZYL))
    assert weak["status"] == "center"
    unresolved = idx.assess(_candidate("C>>C"))
    warning = idx.assess(dict(_candidate(ETHYL), compatibility="warn"))
    assert order([weak, unresolved, warning, direct], "positions") == [3, 1, 2, 0]
    assert order([weak, direct], "local", protect_first=True) == [0, 1]
    with pytest.raises(ValueError):
        idx.assess(dict(_candidate(ETHYL), template_id="unknown"))


def test_early_gate_only_excludes_known_center_conflicts() -> None:
    example = {"a": dict(templates=["t"], reference="one", precursors="x")}
    rows = {"a": dict(profile=asdict(profile(ETHYL)), outcome="unmeasured")}
    idx = ScopeIndex(example, rows, {})
    assert not withhold(BENZYL, {"t"}, idx)  # same atom state despite a local difference
    ring = "Br[CH2:1][CH2:2][CH2:3][OH:4]>>[CH2:1]1[CH2:2][CH2:3][O:4]1"
    assert withhold(ring, {"t"}, idx)
    assert not withhold(ring, {"t", "u"}, idx)
    assert not withhold("C>>C", {"t"}, idx)
    assert not withhold(ring, {"u"}, idx)


def test_visible_cards_do_not_backfill_or_erase_uncertainty() -> None:
    details = [dict(status="center", counts={"center": 1, "local": 0}) for _ in range(6)]
    details[1] = dict(status="unresolved")
    details[2] = dict(status="assay_caution")
    details[5] = dict(status="local", counts={"local": 1, "center": 1})
    assert queue(details, "local", False) == [1, 2]
    assert queue(details, "local", True) == [0, 1, 2]
    assert queue(details, "center", False) == [0, 1, 2, 3, 4]


def test_local_match_does_not_imply_both_partners_seen_together() -> None:
    examples = {rid: dict(templates=["t"], reference=rid, precursors=pair)
                for rid, pair in [("a", "C.N"), ("b", "O.CC"), ("c", "C.O")]}
    rows = {rid: dict(profile=asdict(profile(ETHYL)), outcome="unmeasured" if rid != "c" else "conflicting")
            for rid in examples}
    idx = ScopeIndex(examples, rows, {})
    summary = local_partners(idx, "t", ETHYL, "O.C")
    assert summary["exact_partner_occurrences"] == {"C": 1, "O": 1}
    assert summary["all_inputs_together"] == 0
    assert summary["observations"] == 2
    assert local_partners(idx, "t", "C>>C", "C") is None


def test_paired_suite_counts_empty_searches_and_lost_answers() -> None:
    case = dict(id="a", source="literature", target="CC", expected="O.C")
    hit = dict(target="CC", attempts=2, seconds=0.25, candidates=[dict(site="x", precursors="C.O")],
               details=[dict(status="unresolved")], orders=dict(original=[0]))
    miss = dict(target="CC", attempts=2, seconds=0.15, candidates=[], details=[], orders=dict(original=[]))
    stats = summarize([evaluate(case, dict(baseline=hit, compact=miss))])
    assert stats["metrics"]["compact.original"]["paired_vs_original"]["5"]["losses"] == 1
    assert stats["metrics"]["baseline.original"]["hits"]["5"] == 1
    assert workload([case], [hit])["local"]["hits"] == 1
    assert workload([case], [miss])["center"]["empty"] == 1
    with pytest.raises(ValueError):
        evaluate(case, dict(baseline=dict(hit, orders=dict(original=[0, 0]))))
