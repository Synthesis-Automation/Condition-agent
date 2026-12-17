"""Randomize three route submissions per case and score an adjudicated chemist review."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import secrets
from typing import Any
from zipfile import ZipFile, ZIP_DEFLATED

from .pilot_runtime import write_json
from .route_agent_comparison import ARMS

SIDES = ("X", "Y", "Z")
DECISIONS = ("willing_to_try", "source_verified", "critical_misattribution")
FIELDS = ("packet", "case_id", "side", *DECISIONS, "strategy", "alternative_strategies",
          "source_locator", "reason")
GUIDE = """# Independent review of multistep plans

Assess X, Y and Z separately. Any number may pass. The first proposed route
must reach the exact target in at most eight operations across all branches.
Every supplied reactant must have at most 12 heavy atoms and at most one ring.
Ignore counterions and non-incorporated auxiliaries. Supply remains unverified.

- Check structure, intermediate continuity, operation order, precursor access,
  selectivity and the most consequential experimental uncertainty. Would you
  try the first route under these constraints?
- Check the pivotal reported transformation against its cited source. Distinguish
  the reported substrates from the proposal. Mark absent support no, and a
  source you cannot inspect unknown. Flag any critical misattribution.
- Give yes, no or unknown for each decision. Record a source locator for
  verified support or misattribution. Explain the decision and any gaps.
- Within each target, give the same letter A through Z to strategies with the
  same key disconnections and construction order. New catalysts, leaving groups
  or cosmetic changes alone do not count. Give an accepted first choice one
  letter, leaving it blank for a rejected first choice. List up to two further
  distinct, complete, credible and source-supported alternatives using other
  letters separated by commas. Explain the evidence for any additional labels.
  An empty alternatives field on a completed row means none qualify.

Use a copy of form.csv. All unknown or blank decisions await adjudication.
Do not infer study arm from citation style. Record any suspected unmasking.
"""
MASK = re.compile(
    r"\b(?:[\w.]*find_similar_routes|route_pilot|route_similarity_index|route_catalog|"
    r"(?:local |indexed )?(?:route similarity|route) (?:tool|search|index|MCP)|"
    r"(?:baseline|assisted|repeat) (?:arm|agent|answer)|baseline|(?<!-)assisted)\b", re.I,
)


def _packet(root: Path, assignments: dict[str, list[str]]) -> tuple[str, str, dict[tuple[str, str], str]]:
    design = (root / "design.json").read_bytes()
    cases = json.loads(design)["cases"]
    digest = hashlib.sha256(design + json.dumps(assignments, sort_keys=True).encode())
    if not cases or len(cases) != len(assignments):
        raise ValueError("Missing or repeated assigned case")
    parts = [GUIDE]
    delivered = {}
    for case in cases:
        key = case["case_id"]
        arms = assignments.get(key, [])
        if not re.fullmatch(r"R\d{2}", key) or sorted(arms) != sorted(ARMS):
            raise ValueError("Invalid trial assignment")
        parts.append(f"## {key}\n\nTarget \x60{case['target_smiles']}\x60")
        for side, arm in zip(SIDES, arms, strict=True):
            raw = (root / "trials" / key / arm / "outcome.json").read_bytes()
            digest.update(raw)
            row = json.loads(raw)
            status, seconds = row["status"], row["seconds"]
            if (status not in ("delivered", "timed_out", "error")
                    or type(seconds) not in (int, float) or not math.isfinite(seconds) or seconds < 0):
                raise ValueError("Invalid trial outcome")
            body = "No submission by the deadline."
            if status == "delivered":
                answer = row["answer"]
                if not isinstance(answer, str) or not answer.strip():
                    raise ValueError("Missing delivered proposal")
                body = MASK.sub("[masked]", "\n".join(answer.strip().splitlines()))
                delivered[key, side] = arm
            parts.append(f"### {key} · {side}\n\n{body}")
    text = "\n\n".join(parts) + "\n"
    digest.update(text.encode())
    return text, "b" + digest.hexdigest(), delivered


def write_review(root: Path) -> None:
    """Issue a fresh assignment key outside the reviewer directory."""
    cases = json.loads((root / "design.json").read_text("utf-8"))["cases"]
    rng = secrets.SystemRandom()
    assignments = {c["case_id"]: rng.sample(ARMS, len(ARMS)) for c in cases}
    text, packet, delivered = _packet(root, assignments)
    review = root / "review"
    review.mkdir()
    write_json(root / "review_key.json", {"assignments": assignments, "packet": packet})
    (review / "answers.md").write_text(text, encoding="utf-8")
    with (review / "form.csv").open("x", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, FIELDS)
        writer.writeheader()
        for case, side in delivered:
            writer.writerow({"packet": packet, "case_id": case, "side": side})


def package_review(root: Path) -> None:
    """Prepare an offline packet from masked data only. Keep the key private."""
    from .route_review_html import render_review

    review = root / "review"
    render_review(review)
    with ZipFile(root / "review_packet.zip", "x", ZIP_DEFLATED) as archive:
        for name in ("review.html", "form.csv", "answers.md"):
            archive.write(review / name, name)


def score_review(root: Path, form: Path | None = None) -> dict[str, Any]:
    """Withhold both endpoints until every delivered proposal is adjudicated."""
    key = json.loads((root / "review_key.json").read_text("utf-8"))
    text, packet, remaining = _packet(root, key["assignments"])
    review = root / "review"
    if packet != key["packet"] or text != (review / "answers.md").read_text("utf-8"):
        raise ValueError("Design, answer, key or reviewer packet changed")
    passed = {k: set() for k in key["assignments"]}
    strategies = {k: {arm: set() for arm in ARMS} for k in passed}
    result = {
        "assigned_targets": len(passed), "delivered": len(remaining), "pending": [],
        "status": "pending_review", "preferred_passes": None,
        "exclusive_strategies": None, "paired_outcomes": None, "gain_per_100": None,
    }
    with (form or review / "form.csv").open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, strict=True)
        if reader.fieldnames != list(FIELDS):
            raise ValueError("Unexpected columns")
        for row in reader:
            case, side = row["case_id"], row["side"]
            if (None in row or None in row.values() or row["packet"] != packet
                    or (case, side) not in remaining):
                raise ValueError("Unknown, duplicate or malformed review")
            arm = remaining.pop((case, side))
            answers = tuple(row[name].strip().lower() for name in DECISIONS)
            if set(answers) - {"", "yes", "no", "unknown"}:
                raise ValueError("Invalid decision")
            if "" in answers or "unknown" in answers:
                result["pending"].append([case, side])
                continue
            accepted = answers == ("yes", "yes", "no")
            primary = row["strategy"].strip().upper()
            other = row["alternative_strategies"].strip().upper()
            labels = [v.strip() for v in other.split(",")] if other else []
            if len(labels) > 2 or bool(primary) != accepted:
                raise ValueError(f"{case} {side} needs one first-choice label only if accepted and at most two alternatives")
            if primary:
                labels.append(primary)
            if len(set(labels)) != len(labels) or not all(re.fullmatch("[A-Z]", v) for v in labels):
                raise ValueError("Use distinct single-letter labels within a submission")
            if not row["reason"].strip() or (("yes" in answers[1:] or labels) and not row["source_locator"].strip()):
                raise ValueError("Missing reason or required source locator")
            if accepted:
                passed[case].add(arm)
            strategies[case][arm].update(labels)
    if remaining:
        raise ValueError("Missing reviews")
    if result["pending"] or not result["delivered"]:
        if not result["delivered"]:
            result["status"] = "no_deliveries"
        return result
    paired = [s - {"repeat"} for s in passed.values()]
    counts = {name: paired.count(value) for name, value in (
        ("both", {"baseline", "assisted"}), ("neither", set()),
        ("assisted_only", {"assisted"}), ("baseline_only", {"baseline"}),
    )}
    exclusive = {
        case: {arm: sorted(row[arm].difference(*(row[a] for a in ARMS if a != arm))) for arm in ARMS}
        for case, row in strategies.items()
    }
    result.update(status="complete", paired_outcomes=counts, exclusive_strategies=exclusive,
                  preferred_passes={a: sum(a in s for s in passed.values()) for a in ARMS},
                  gain_per_100=100 * (counts["assisted_only"] - counts["baseline_only"]) / len(passed))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("issue", "package", "score"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--form", type=Path)
    args = parser.parse_args()
    if args.action == "issue":
        write_review(args.root)
    elif args.action == "package":
        package_review(args.root)
    else:
        print(json.dumps(score_review(args.root, args.form), indent=2))
