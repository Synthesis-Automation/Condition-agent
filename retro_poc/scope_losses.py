"""Post-selection diagnostic. Only use after grading. Reads the answers."""
from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path
from typing import Any

from core_retrosynthesis.chemistry import maximum_similarity
from core_retrosynthesis.generic_compiler import template_source_verified
from core_retrosynthesis.generic_library import load_generic_library
from core_retrosynthesis.generic_search import _apply

from .panel import save
from .scope_search import LIB, read


def diagnose(original: Path, root: Path) -> dict[str, Any]:
    """Force the original query's representative on every earlier top-five hit."""
    evaluation = read(root / "evaluation.json")
    baseline = read(root / "baseline/ranking.json")["rows"]
    split = len(read(original / "targets.json"))
    aliases = read(root / "aliases.json")
    representative = {tid: head for head, members in aliases.items() for tid in members}
    initial = {t.template_id: t for t in load_generic_library(original / LIB).templates}
    compact = load_generic_library(root / LIB)
    by_id = {t.template_id: t for t in compact.templates}
    results = {}
    for panel in ("development", "replication"):
        details = []
        counts: Counter[str] = Counter()
        for i, (row, predicted) in enumerate(zip(evaluation, baseline, strict=True)):
            if (i < split) != (panel == "development"):
                continue
            ranks = row["metrics"]
            rank = ranks["baseline.original"]["rank"]
            if not rank or rank > 5:
                continue
            counts["original_hits"] += 1
            query = predicted["candidates"][rank - 1]
            target = predicted["target"]
            old = initial[query["template_id"]]
            t = by_id[representative.get(old.template_id, old.template_id)]
            generated = dict(_apply(t.reaction_smarts, target))
            recovered = query["precursors"] in generated
            if recovered:
                counts["generated"] += 1
            now = ranks["compact.original"]["rank"]
            if now and now <= 5:
                continue
            counts["lost"] += 1
            counts["still_top_ten" if now else "off_list"] += 1
            counts["generates_lost"] += int(recovered)
            counts["passes_source_check"] += int(template_source_verified(t, compact))
            counts["in_merged_group"] += int(t.template_id in aliases)
            counts["changed_query_id"] += int(t.template_id != old.template_id)
            scores = [maximum_similarity(target, (p.product_smiles for p in template.precedents))
                      for template in (old, t)]
            counts["lower_product_similarity"] += int(scores[0] > scores[1])
            counts["earlier_verification_stop"] += int(
                row["costs"]["compact"]["attempts"] < row["costs"]["baseline"]["attempts"])
            details.append(dict(id=row["id"], was=rank, now=now, query=old.template_id,
                                representative=t.template_id, generated=recovered,
                                best_product_similarity=scores,
                                retained_before=[p.reaction_id for p in old.precedents],
                                retained_after=[p.reaction_id for p in t.precedents]))
        results[panel] = dict(counts=dict(counts), details=details)
    save(root / "losses.json", results)
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    for name, result in diagnose(args.original, args.root).items():
        print(name, result["counts"])
