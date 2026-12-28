"""Conservative duplicate removal on the two-sided mapped query graph."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from dataclasses import replace
from operator import eq
from pathlib import Path
from typing import Any

import networkx as nx

from core_retrosynthesis.generic_library import (
    load_generic_library, save_generic_library, select_context_representatives,
)
from core_retrosynthesis.generic_models import GenericCoreTemplate, GenericTemplateLibrary
from core_retrosynthesis.generic_search import _apply
from core_retrosynthesis.retrieval_index import build_generic_retrieval_index
from reactive_taxonomy.chemistry.smarts_cache import compile_smarts

from .candidates import check_freeze
from .comparison import index_support
from .scope_search import LIB, pin, read

MERGE_VERSION = "scope_merge.v1"


def query_graph(smarts: str) -> nx.Graph | None:
    """Compare atom and bond predicates plus cross-side correspondence, ignoring map names.

    Restrict the experiment to plain non-stereo RDKit queries. Do not normalize
    complex predicates or assume a recursive SMARTS is captured by DescribeQuery.
    """
    if smarts.count(">>") != 1 or any(c in smarts for c in ("@", "/", "\\", "$", "|")):
        return None
    graph = nx.Graph()
    for side, part in enumerate(smarts.split(">>")):
        mol = compile_smarts(part, validate=False)
        if mol is None or not mol.GetNumAtoms():
            return None
        seen = set()
        for atom in mol.GetAtoms():
            key = (side, atom.GetIdx())
            graph.add_node(key, kind=(side, atom.DescribeQuery(), atom.GetIsAromatic()))
            number = atom.GetAtomMapNum()
            if number:
                if number in seen:
                    return None
                seen.add(number)
                tie = ("map", number)
                graph.add_node(tie, kind=(2,))
                graph.add_edge(key, tie, kind="identity")
        for bond in mol.GetBonds():
            graph.add_edge((side, bond.GetBeginAtomIdx()), (side, bond.GetEndAtomIdx()),
                           kind=(bond.DescribeQuery(), str(bond.GetBondType())))
    return graph


def group_templates(templates: tuple[GenericCoreTemplate, ...]) -> list[list[GenericCoreTemplate]]:
    """Bucket cheaply, confirm with exact labeled graph isomorphism."""
    buckets: dict[tuple, list[tuple[nx.Graph, list[GenericCoreTemplate]]]] = defaultdict(list)
    groups = []
    for t in sorted(templates, key=lambda x: (-x.observation_support, x.template_id)):
        graph = query_graph(t.reaction_smarts)
        if graph is None:
            groups.append([t])
            continue
        key = (t.operator_id, t.abstraction_level, t.compiler_engine, t.handle_signature,
               t.stereo_policy, t.transformation_kind,
               tuple(sorted((graph.nodes[i]["kind"], graph.degree[i]) for i in graph)))
        for rep, group in buckets[key]:
            if nx.is_isomorphic(rep, graph, node_match=eq, edge_match=eq):
                group.append(t)
                break
        else:
            group = [t]
            buckets[key].append((graph, group))
            groups.append(group)
    return groups


def _replay(a: GenericCoreTemplate, b: GenericCoreTemplate, ids: list[str],
            evidence: dict[str, Any]) -> bool:
    """Require identical outcome sets including the source for every displaced row."""
    for rid in ids:
        row = evidence[rid]
        left, right = [
            {precursors for precursors, _ in _apply(t.reaction_smarts, row["product"])}
            for t in (a, b)
        ]
        if row["precursors"] not in right or left != right:
            return False
    return True


def consolidate(lib: GenericTemplateLibrary, evidence: dict[str, Any]) -> tuple[
    GenericTemplateLibrary, dict[str, list[str]], dict[str, Any],
]:
    """Maintain the original template as group representative and preserve all links."""
    index = index_support(evidence)
    if set(index) != {t.template_id for t in lib.templates}:
        raise ValueError("Support table differs from executable library")
    grouped = group_templates(lib.templates)
    aliases = {}
    keep = []
    rejected = 0
    replayed = 0
    for head, *rest in grouped:
        same = [head]
        for other in rest:
            ids = index[other.template_id]
            if _replay(head, other, ids, evidence):
                same.append(other)
                replayed += len(ids)
            else:
                rejected += 1
                keep.append(other)
        if len(same) == 1:
            keep.append(head)
            continue
        members = [t.template_id for t in same]
        aliases[head.template_id] = members
        links = {rid for tid in members for rid in index[tid]}
        refs = {evidence[rid]["reference"] or rid for rid in links}
        keep.append(replace(
            head, observation_support=len(links), independent_reference_support=len(refs),
            precedents=select_context_representatives((p for t in same for p in t.precedents), 8),
        ))
    keep.sort(key=lambda t: t.template_id)
    retained = {t.template_id: t for t in keep}
    completions = []
    for group in lib.completion_groups:
        members = [retained[k] for k in group.template_ids if k in retained]
        if not members:
            raise ValueError("Consolidation lost an entire handle group")
        completions.append(replace(
            group, template_ids=tuple(t.template_id for t in members),
            realization_ids=tuple(sorted({t.realization_id for t in members})),
        ))
    realizations: dict[str, set[str]] = defaultdict(set)
    for t in keep:
        realizations[t.operator_id].add(t.realization_id)
    operators = tuple(replace(op, realization_ids=tuple(sorted(realizations[op.operator_id])))
                      for op in lib.operators)
    result = replace(lib, templates=tuple(keep), completion_groups=tuple(completions),
                     operators=operators, retrieval_index=None,
                     definition={**lib.definition, "development_merge": MERGE_VERSION})
    result = replace(result, retrieval_index=build_generic_retrieval_index(result))
    report = dict(version=MERGE_VERSION, original=len(lib.templates), graph_groups=len(grouped),
                  kept=len(keep), merged_groups=len(aliases), replay_refused=rejected,
                  displaced_links_replayed=replayed, before=dict(Counter(t.abstraction_level for t in lib.templates)),
                  after=dict(Counter(t.abstraction_level for t in keep)))
    return result, aliases, report


def main() -> None:
    """Write an isolated development library under the new study."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    check_freeze(args.original)
    if args.original.resolve() == args.root.resolve() or (args.root / LIB).exists():
        raise ValueError("Use a new study directory")
    lib = load_generic_library(args.original / LIB)
    compact, aliases, report = consolidate(lib, read(args.original / "evidence.json"))
    args.root.mkdir(parents=True, exist_ok=True)
    pin(args.root / "aliases.json", aliases)
    pin(args.root / "merge.json", report)
    save_generic_library(compact, args.root / LIB)
    print(report)


if __name__ == "__main__":
    main()
