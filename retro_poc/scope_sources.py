"""Restore mapped training examples and candidate graphs for the earlier frozen panel."""
from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

from condition_recommender.corpus_io import file_sha256
from core_retrosynthesis.chemistry import canonical_smiles, contributing_reactants
from core_retrosynthesis.generic_library import load_generic_library
from core_retrosynthesis.generic_search import _apply
from core_retrosynthesis.mapping import materialize_atom_mapping

from .assays import add_assays
from .candidates import check_freeze
from .early import _witnesses
from .scope_search import LIB, pin, read
from .support import TemplateSupport


def matches(mapped: str, product: str, precursors: str) -> bool:
    """Compare both sides against recorded contributors with stereochemistry."""
    if mapped.count(">>") != 1:
        return False
    left, right = mapped.split(">>")
    return canonical_smiles(right) == product and contributing_reactants(left, right) == precursors


def restore(original: Path, root: Path) -> None:
    """Look up only training IDs and reject discrepancies with the frozen fold."""
    check_freeze(original)
    if file_sha256(original / "cases.json") != read(original / "search.json")["cases_sha256"]:
        raise ValueError("Earlier proposals changed")
    evidence = read(original / "evidence.json")
    add_assays(original, evidence)
    pool = _witnesses(original)
    catalog = TemplateSupport(support_db=original / "support.sqlite3").catalog
    restored = {}
    counts: Counter[str] = Counter()
    for rid, row in evidence.items():
        if row.get("source_transfer_blocked"):
            counts["blocked"] += 1
            continue
        if rid in pool:
            p = pool[rid]
            if p.reference_id != row["reference"]:
                raise ValueError(f"Different source for {rid}")
            mapped = p.mapped_reaction_smiles
            counts["stored"] += 1
        else:
            raw = catalog.observation(row["observation_id"], fields=["reaction_smiles"])
            rebuilt = materialize_atom_mapping(raw["reaction_smiles"])
            if not rebuilt:
                counts["unresolved"] += 1
                continue
            mapped = rebuilt.reaction_smiles
            counts["rebuilt"] += 1
        if not matches(mapped, row["product"], row["precursors"]):
            raise ValueError(f"Mismatched structures for {rid}")
        restored[rid] = mapped
        if len(restored) % 5000 == 0:
            print(len(restored), flush=True)
    pin(root / "mapped.json", restored)
    pin(root / "source_counts.json", dict(counts))
    print(counts, flush=True)


def restore_cases(original: Path, root: Path) -> None:
    """Reproduce the deterministic correspondence used by the unfocused ladder."""
    lib = load_generic_library(original / LIB)
    by_id = {t.template_id: t for t in lib.templates}
    restored: list[list[str]] = []
    for case in read(original / "cases.json"):
        target = canonical_smiles(case["target"])
        mappings = []
        for candidate in case["candidates"]:
            t = by_id[candidate["template_id"]]
            mapped = dict(_apply(t.reaction_smarts, target))[candidate["precursors"]]
            if not matches(mapped, target, candidate["precursors"]):
                raise ValueError("Frozen search mapping mismatch")
            mappings.append(mapped)
        restored.append(mappings)
    pin(root / "original_maps.json", restored)
    print("Replayed", sum(map(len, restored)), "earlier proposals")


def main() -> None:
    """Prepare study-local mapping evidence."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    restore(args.original, args.root)
    restore_cases(args.original, args.root)


if __name__ == "__main__":
    main()
