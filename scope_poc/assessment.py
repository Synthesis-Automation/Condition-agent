"""Traceable exact observations and conditional, one-partner-at-a-time transfer evidence."""

from __future__ import annotations

import json
import sqlite3
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from functools import lru_cache
from pathlib import Path

import orjson
from rdkit import Chem

from .context import features, similarity, structure
from .graph import environment
from .index import VERSION
from .screens import SWING
from .step import Proposal, analyze


@dataclass(frozen=True)
class Policy:
    """Descriptive cutoffs for the development study, never chemistry gates."""

    version: str
    reported_yield_threshold_pct: int
    minimum_variable_structures: int
    max_examples_per_category: int

    def __post_init__(self) -> None:
        if self.version != "scope_review.v1" or not 1 <= self.reported_yield_threshold_pct <= 100:
            raise ValueError("Invalid scope policy")
        if min(self.minimum_variable_structures, self.max_examples_per_category) < 1:
            raise ValueError("Invalid evidence limits")


POLICY = Policy(
    **json.loads(Path(__file__).with_name("review.v1.json").read_text(encoding="utf-8"))
)


@lru_cache(maxsize=100000)
def product_key(smiles: str) -> str:
    """Exclude stereochemical and isotopic variants of a held-out target too."""
    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles), isomericSmiles=False)


@dataclass(frozen=True)
class Holdout:
    """One exclusion set for all queries in a panel, including direct experiments."""

    products: frozenset[str] = frozenset()
    references: frozenset[str] = frozenset()
    reaction_ids: frozenset[str] = frozenset()

    def excludes(self, row: dict) -> bool:
        """Prevent access to source records from any evaluation reference or product."""
        return (
            row["reference"] in self.references
            or row["reaction_id"] in self.reaction_ids
            or bool(self.products and product_key(row["reaction"].split(">")[-1]) in self.products)
        )


def outcome(values: list[float | None], measure: str) -> str:
    """Keep faint, absent, missing and conflicting signals distinct."""
    ys = [v for v in values if v is not None and 0 <= v <= 100]
    if not ys:
        return "missing"
    if min(ys) == 0 and max(ys) > 0:
        return "conflicting"
    if max(ys) == 0:
        return "zero"
    if measure == "uv_area_yield_pct":
        return "uv_detected"
    if min(ys) < POLICY.reported_yield_threshold_pct <= max(ys) or max(ys) - min(ys) >= SWING:
        return "conflicting"
    return "positive" if min(ys) >= POLICY.reported_yield_threshold_pct else "low"


def _protocol(row: dict) -> tuple:
    return row["source"], row["reference"], row["series"], row["recipe"], row["measure"]


def _direct(rows: list[dict]) -> dict:
    by_recipe = defaultdict(list)
    for r in rows:
        by_recipe[_protocol(r)].append(r)
    groups = []
    for _, batch in sorted(by_recipe.items()):
        r = batch[0]
        values = [x for member in batch for x in member["values"]]
        groups.append(
            dict(
                source=r["source"],
                reference=r["reference"],
                series=r["series"],
                recipe=r["recipe"],
                description=r["description"],
                measure=r["measure"],
                status=outcome(values, r["measure"]),
                values=values,
                ids=[i for member in batch for i in member["ids"]],
                reaction_ids=[m["reaction_id"] for m in batch if m["reaction_id"]],
                quality=sorted({m["quality"] for m in batch}),
            )
        )
    counts = Counter(r["status"] for r in groups)
    cautions = []
    if counts["conflicting"]:
        cautions.append("Replicate records disagree within a listed protocol.")
    if counts["zero"] and (counts["positive"] or counts["low"] or counts["uv_detected"]):
        cautions.append(
            "Zero and nonzero readings occur in different records. Compare the protocols and assays."
        )
    if counts["low"]:
        cautions.append("Low positive yield is recorded for the proposed pair.")
    if counts["zero"]:
        cautions.append("A recorded zero applies to that experiment only.")
    if any(r["measure"] == "uv_area_yield_pct" for r in groups):
        cautions.append("UV area is a separate signal. HiTEA sources can overlap.")
    return dict(
        records=len(rows),
        protocols=len(groups),
        counts=dict(counts),
        observations=groups,
        cautions=cautions,
    )


def _axis(
    rows: list[tuple[str, dict]], fixed: str, query: str, exact: list[dict]
) -> tuple[dict, set]:
    """Evaluate other molecules tested at the same fixed site and edit pattern."""
    cells = defaultdict(list)
    for other, r in rows:
        if structure(other) == structure(query):
            continue
        cells[other, r["reaction"], _protocol(r)].append(r)
    examples = defaultdict(list)
    positive = defaultdict(set)
    alternatives = defaultdict(list)
    tested = defaultdict(list)
    for r in exact:
        if r["sites"] and fixed in r["sites"] and query in r["sites"]:
            tested[_protocol(r)].append(r["ids"])
    paired = []
    counts = Counter()
    for (other, _, _), readings in cells.items():
        r = readings[0]
        if len(readings) > 1:
            r = dict(
                r,
                values=[y for item in readings for y in item["values"]],
                ids=[i for item in readings for i in item["ids"]],
                reaction_ids=[item["reaction_id"] for item in readings],
            )
        same_skeleton = product_key(structure(other)) == product_key(structure(query))
        ok = not same_skeleton and features(other) == features(query)
        if same_skeleton:
            r = dict(r, context_warning="Same connectivity, different stereo or isotope")
        status = outcome(r["values"], r["measure"])
        counts[status if ok else "context_differs"] += 1
        if ok and status == "positive":
            positive[_protocol(r)].add(product_key(structure(other)))
        if ok and status in ("zero", "low", "positive"):
            alternatives[_protocol(r)].append((other, r, status))
        if _protocol(r) in tested:
            paired.append((other, r, status))
        if not ok:
            bucket = "context_differs"
        elif status in ("zero", "conflicting", "low"):
            bucket = "counterexample"
        else:
            bucket = status
        examples[bucket].append((other, r, status))
    sample = {}
    for bucket, pool in examples.items():
        chosen = sorted(pool, key=lambda p: (-similarity(query, p[0]), p[0], p[1]["ids"]))
        sample[bucket] = [
            dict(
                **r,
                variable=other,
                status=status,
                query_only=sorted((Counter(features(query)) - Counter(features(other))).elements()),
                source_only=sorted(
                    (Counter(features(other)) - Counter(features(query))).elements()
                ),
            )
            for other, r, status in chosen[: POLICY.max_examples_per_category]
        ]
    support = {
        key for key, items in positive.items() if len(items) >= POLICY.minimum_variable_structures
    }
    paired.sort(key=lambda t: (-similarity(query, t[0]), t[0], t[1]["ids"]))
    controls = [
        dict(
            **r,
            variable=other,
            status=status,
            matched_to=tested[_protocol(r)],
            query_only=sorted((Counter(features(query)) - Counter(features(other))).elements()),
            source_only=sorted((Counter(features(other)) - Counter(features(query))).elements()),
        )
        for other, r, status in paired[: POLICY.max_examples_per_category]
    ]
    pairs = []
    for data in alternatives.values():
        good = sorted(
            (x for x in data if x[2] == "positive"), key=lambda x: -similarity(query, x[0])
        )
        poor = sorted(
            (x for x in data if x[2] != "positive"), key=lambda x: -similarity(query, x[0])
        )
        for high, h, _ in good:
            low = next((x for x in poor if structure(x[0]) != structure(high)), None)
            if low:
                pairs.append(
                    (
                        min(similarity(query, high), similarity(query, low[0])),
                        dict(
                            positive=dict(h, variable=high), adverse=dict(low[1], variable=low[0])
                        ),
                    )
                )
                break
    report = dict(
        fixed=fixed,
        variable=query,
        features=features(query),
        counts=dict(counts),
        favourable_structures=len(set().union(*positive.values())),
        repeated_protocols=len(support),
        examples=sample,
        same_protocol_controls=controls,
        matched_contrast=max(pairs, key=lambda x: x[0])[1] if pairs else None,
    )
    return report, support


class ScopeReview:
    """Read an explicit snapshot. No automatic fallback to other releases or online data."""

    def __init__(self, path: Path, *, holdout: Holdout = Holdout()) -> None:
        self.db = sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)
        self.holdout = holdout
        self.metadata = orjson.loads(self.db.execute("SELECT payload FROM metadata").fetchone()[0])
        if self.metadata["version"] != VERSION:
            self.db.close()
            raise ValueError("Wrong scope index version")

    def __enter__(self) -> ScopeReview:
        return self

    def __exit__(self, *args: object) -> None:
        self.db.close()

    def review(
        self, reaction: str, *, mapped: str | None = None, recipe: str | None = None
    ) -> dict:
        """Assess a proposed forward step, optionally for a single source recipe ID."""
        return self.evaluate(analyze(reaction, mapped), recipe=recipe)

    def _other_sites(
        self, proposal: Proposal, recipe: str | None, selected: list[dict]
    ) -> list[dict]:
        """Find the same full inputs and edit at a different anchored atom, retaining source context."""
        inputs = proposal.reaction.split(">>")[0]
        protocols = {_protocol(r) for r in selected}
        rows = []
        # A B-tree range over the canonical input prefix avoids wildcard matching of ring labels.
        for (raw,) in self.db.execute(
            "SELECT payload FROM observations WHERE reaction>=? AND reaction<? AND reaction!=?",
            (inputs + ">>", inputs + ">?", proposal.reaction),
        ):
            r = orjson.loads(raw)
            if (
                not r["sites"]
                or sorted(r["sites"]) == sorted(proposal.sites)
                or tuple(r["edits"]) != tuple(proposal.edits)
                or self.holdout.excludes(r)
                or (recipe is not None and r["recipe"] != recipe)
            ):
                continue
            rows.append(
                dict(
                    r,
                    same_listed_protocol=_protocol(r) in protocols,
                    status=outcome(r["values"], r["measure"]),
                )
            )
        return rows

    def evaluate(self, p: Proposal, *, recipe: str | None = None) -> dict:
        """Compare a checked graph with measured records. Return support, never a veto."""
        direct = []
        axes = []
        protocols = []
        notes = []
        valid = (
            bool(p.reaction)
            and not p.status.startswith("mapping_")
            and p.status != "target_already_in_inputs"
        )
        if valid:
            for (raw,) in self.db.execute(
                "SELECT payload FROM observations WHERE reaction=?", (p.reaction,)
            ):
                r = orjson.loads(raw)
                if not self.holdout.excludes(r):
                    direct.append(r)
        selected = [r for r in direct if recipe is None or recipe == r["recipe"]]
        exact = _direct(selected)
        exact["other_recipe_records"] = len(direct) - exact["records"]
        notes.extend(exact["cautions"])
        other_sites = []
        if p.status == "replayed":
            other_sites = self._other_sites(p, recipe, selected)
            if other_sites:
                notes.append(
                    "The same inputs have records at a different site. These may be separate experiments or ambiguous assignments. No product ratio is implied."
                )
            for fixed, query in (p.sites, p.sites[::-1]):
                rows = []
                for other, raw in self.db.execute(
                    "SELECT other,payload FROM partners JOIN observations ON observations.id=partners.record "
                    "WHERE fixed=? AND edits=? AND reaction!=?",
                    (fixed, "|".join(p.edits), p.reaction),
                ):
                    r = orjson.loads(raw)
                    if self.holdout.excludes(r) or (recipe is not None and r["recipe"] != recipe):
                        continue
                    rows.append((other, r))
                report, support = _axis(rows, fixed, query, selected)
                axes.append(report)
                protocols.append(support)
        else:
            notes.append(f"No analogue transfer for this graph ({p.status}).")
        counts = exact["counts"]
        shared = (
            sorted(set.intersection(*protocols)) if protocols and len(set(p.sites)) == 2 else []
        )
        adverse = any("counterexample" in a["examples"] for a in axes)
        if adverse:
            notes.append(
                "Comparable analogues include a low yield, zero or conflicting measurement."
            )
        if any(a["counts"].get("context_differs") for a in axes):
            notes.append("Examples with different site environments are shown separately.")
        if not exact["records"]:
            notes.append(
                "No matching experiment here. Separate partner observations do not test this pair."
            )
        tier = "unresolved"
        if p.status == "replayed":
            tier = "unknown"
            if counts.get("zero") or counts.get("conflicting") or counts.get("low"):
                tier = "direct_caution"
            elif counts.get("positive"):
                tier = "direct_positive"
            elif exact["records"]:
                tier = "direct_other"
            elif adverse:
                tier = "analogue_caution"
            elif shared:
                tier = "both_sides"
            elif any(
                a["favourable_structures"] >= POLICY.minimum_variable_structures for a in axes
            ):
                tier = "one_side"
        association = None
        if (
            p.status == "replayed"
            and self.holdout == Holdout()
            and "broken:Br-C:SINGLE>NONE" in p.edits
            and "formed:C-N:NONE>SINGLE" in p.edits
            and "hydrogen_change:N-H:SINGLE>NONE" in p.edits
        ):
            for site in p.sites:
                context = environment(site)
                if (
                    context.get("adjacent_Br")
                    and context["aromatic"]
                    and context.get("branched_neighbor")
                ):
                    association = self.metadata.get("aryl_cn_association")
        return dict(
            version=POLICY.version,
            proposal=asdict(p),
            recipe=recipe,
            tier=tier,
            exact=exact,
            other_sites=other_sites,
            environmental_association=association,
            axes=axes,
            shared_protocols=shared,
            cautions=notes,
        )
