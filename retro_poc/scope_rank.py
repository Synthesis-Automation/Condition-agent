"""Training-only applicability index and evidence-first shortlist for the pilot."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

from condition_recommender.corpus_io import file_sha256

from .assays import add_assays
from .candidates import check_freeze
from .comparison import eligible
from .panel import save
from .scope_profile import PROFILE_VERSION, Profile, outcome_status, profile
from .scope_search import pin, read

DEPTHS = ("topology", "center", "local", "positions")
RULE = "scope_order.v1"


@dataclass(frozen=True)
class Example:
    """One verified training link at the selected depth."""

    rid: str
    reference: str
    precursors: str
    outcome: str


def build_profiles(original: Path, root: Path) -> None:
    """Compile a sidecar for all mapped training records, independent of targets."""
    check_freeze(original)
    mapped = read(root / "mapped.json")
    evidence = read(original / "evidence.json")
    add_assays(original, evidence)
    rows = {}
    counts: Counter[str] = Counter()
    for rid, meta in evidence.items():
        status = outcome_status(meta)
        value = profile(mapped[rid]) if rid in mapped and not meta["source_transfer_blocked"] else None
        counts[status if value else "unresolved"] += 1
        rows[rid] = dict(profile=asdict(value) if value else None, outcome=status)
        if len(rows) % 5000 == 0:
            print(len(rows), flush=True)
    save(root / "profiles.json", rows)
    save(root / "profile_audit.json", dict(
        version=PROFILE_VERSION, training=file_sha256(original / "freeze.json"),
        compiler=file_sha256(Path(__file__).with_name("scope_profile.py")),
        mappings=file_sha256(root / "mapped.json"), counts=dict(counts),
        profiles=file_sha256(root / "profiles.json"),
    ))
    print(counts)


class ScopeIndex:
    """Retain correlated features from individual observations within equivalent templates."""

    def __init__(self, evidence: dict[str, Any], rows: dict[str, Any],
                 aliases: dict[str, list[str]]) -> None:
        reverse = {tid: head for head, members in aliases.items() for tid in members}
        if (len(reverse) != sum(map(len, aliases.values()))
                or any(reverse.get(head) != head for head in aliases)):
            raise ValueError("Invalid template groups")
        if rows.keys() != evidence.keys():
            raise ValueError("Profile collection differs from training fold")
        self.reverse = reverse
        self.examples: dict[str, Example] = {}
        self.totals: Counter[str] = Counter()
        self.measurable: Counter[str] = Counter()
        self.bins: dict[tuple, list[str]] = defaultdict(list)
        for rid, meta in sorted(evidence.items()):
            row = rows[rid]
            value = row["profile"]
            descriptor = Profile(**{k: tuple(v) if isinstance(v, list) else v
                                    for k, v in value.items()}) if value else None
            self.examples[rid] = Example(rid, meta["reference"], meta["precursors"], row["outcome"])
            for head in {reverse.get(t, t) for t in meta["templates"]}:
                self.totals[head] += 1
                if descriptor and not meta.get("source_transfer_blocked"):
                    self.measurable[head] += 1
                    for depth in DEPTHS:
                        self.bins[head, depth, descriptor.key(depth)].append(rid)

    def assess(self, candidate: dict[str, Any]) -> dict[str, Any]:
        """Report direct, broader and absent support with outcome and provenance."""
        tid = candidate["template_id"]
        head = self.reverse.get(tid, tid)
        if head not in self.totals:
            raise ValueError("Unknown template")
        q = profile(candidate["mapped"])
        info = dict(group=head, total=self.totals[head], profiled=self.measurable[head],
                    eligible=eligible(candidate), query=asdict(q) if q else None)
        if not q or not self.measurable[head]:
            return dict(**info, status="unresolved", counts={}, examples=[])
        counts = {}
        matched: list[Example] = []
        rejected = []
        status = "different_topology"
        for depth in DEPTHS:
            ids = self.bins.get((head, depth, q.key(depth)), [])
            direct = [self.examples[rid] for rid in ids]
            usable = [e for e in direct if e.outcome in ("positive", "unmeasured")]
            counts[depth] = len(usable)
            if usable:
                matched = usable
                status = depth
            if direct:
                rejected = [e.rid for e in direct if e.outcome not in ("positive", "unmeasured")]
                if not usable:
                    status = "assay_caution"
                    matched = []
        selected = sorted(matched, key=lambda e: (e.outcome != "positive", e.rid))
        return dict(**info, status=status, counts=counts, assay_cautions=rejected[:3],
                    examples=[e.rid for e in selected[:3]],
                    references=len({e.reference for e in matched if e.reference}),
                    distinct_inputs=len({e.precursors for e in matched}),
                    positive_yields=sum(e.outcome == "positive" for e in matched))


def order(details: list[dict[str, Any]], depth: str, *, protect_first: bool = False) -> list[int]:
    """Stable partition only. Do not drop unobserved chemistry or promote warnings."""
    result = list(range(len(details)))
    if depth not in DEPTHS:
        raise ValueError(depth)
    slots = [i for i in result if (not protect_first or i)
             and details[i]["eligible"] and details[i]["status"] != "unresolved"]
    ranked = sorted(slots, key=lambda i: not (
        details[i]["counts"][depth] and details[i]["status"] != "assay_caution"
    ))
    for pos, index in zip(slots, ranked, strict=True):
        result[pos] = index
    return result


def load_index(original: Path, root: Path) -> ScopeIndex:
    """Verify profile and link bindings before use."""
    audit = read(root / "profile_audit.json")
    if (audit["training"] != file_sha256(original / "freeze.json")
            or audit["compiler"] != file_sha256(Path(__file__).with_name("scope_profile.py"))
            or audit["mappings"] != file_sha256(root / "mapped.json")
            or audit["profiles"] != file_sha256(root / "profiles.json")):
        raise ValueError("Profile inputs changed")
    evidence = read(original / "evidence.json")
    add_assays(original, evidence)
    return ScopeIndex(evidence, read(root / "profiles.json"), read(root / "aliases.json"))


def rank(original: Path, root: Path, arm: str) -> None:
    """Compute all rankings without inspecting reported precursor labels."""
    check_freeze(original)
    index = load_index(original, root)
    earlier = read(original / "targets.json")
    targets = [row["target"] for row in earlier + read(root / "replication.json")["cases"]]
    inputs = root / arm
    manifest = read(inputs / "freeze.json")
    rows = []
    if arm == "baseline":
        if file_sha256(original / "cases.json") != read(original / "search.json")["cases_sha256"]:
            raise ValueError("Earlier candidate mismatch")
        for case, maps in zip(read(original / "cases.json"), read(root / "original_maps.json"), strict=True):
            candidates = [dict(c, mapped=m) for c, m in zip(case["candidates"], maps, strict=True)]
            rows.append(dict(target=case["target"], candidates=candidates, attempts=case["attempts"],
                             seconds=case["seconds"]))
    for i in range(len(rows), len(targets)):
        path = inputs / f"{i:04d}.json"
        if file_sha256(path) != manifest[path.name]:
            raise ValueError("Prediction changed")
        rows.append(read(path))
    for target, row in zip(targets, rows, strict=True):
        if row["target"] != target:
            raise ValueError("Unexpected target")
        details = [index.assess(c) for c in row["candidates"]]
        row["details"] = details
        row["orders"] = dict(original=list(range(len(details))), protected=order(details, "positions",
                             protect_first=True), **{depth: order(details, depth) for depth in DEPTHS})
    pin(inputs / "ranking.json", dict(version=RULE, rows=rows, compiler=file_sha256(Path(__file__)),
                                     aliases=file_sha256(root / "aliases.json"),
                                     profiles=file_sha256(root / "profile_audit.json")))


def main() -> None:
    """Build the training index or score a frozen prediction collection."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("root", type=Path)
    parser.add_argument("step", choices=("build", "baseline", "compact"))
    args = parser.parse_args()
    if args.step == "build":
        build_profiles(args.original, args.root)
    else:
        rank(args.original, args.root, args.step)


if __name__ == "__main__":
    main()
