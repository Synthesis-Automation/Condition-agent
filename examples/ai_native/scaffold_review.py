"""Prepare masked paired proposals and score an independent chemist's form."""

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


ARMS = ("baseline", "assisted")
DECISIONS = ("willing_to_try", "source_verified", "critical_misattribution")
FIELDS = ("packet", "case_id", "side", *DECISIONS, "source_locator", "reason")
LABELS = re.compile(
    r"\b(?:[\w.]*find_scaffold_constructions|fragment_index(?:\.sqlite)?|"
    r"(?:local |indexed )?(?:scaffold(?:[- ]construction)?|fragment) (?:tool|search|index|MCP)|"
    r"(?:baseline|assisted) (?:arm|agent|answer)|baseline|(?<!-)assisted)\b",
    re.IGNORECASE,
)
GUIDE = """# Independent review of scaffold construction proposals

Work on your own copy of `form.csv`. Keep the packet, case and side identifiers.
Each target has up to two proposals. Missing submissions have no review row.
Judge each proposal independently. Both may pass and both may fail.

1. Check the target, connectivity, precursor identities, selectivity and the key
   construction in the proposed one or two steps. Would you try it first?
2. Locate the strongest source. Check which bonds actually changed, the
   substrate differences and whether the answer overstates transfer. A product
   mention alone cannot verify the proposed transformation.
3. Give your final `willing_to_try`, `source_verified` and `critical_misattribution`
   as **yes**, **no** or **unknown**. An absent supporting source earns **no**
   for verification. A source you could not inspect stays **unknown**.
   Record a source locator for a verified source or critical misattribution.
   Explain your decision in `reason`, including any unsupported claims.

Blank and unknown decisions await adjudication. Source styles may suggest
how an answer was produced. Report suspected unmasking in the reason field.
"""


def _packet(root: Path, assignments: list[dict]) -> tuple[str, str, dict[tuple[str, str], str]]:
    """Bind the reviewer copy to the coordinator's assignments and frozen outcomes."""
    digest = hashlib.sha256(json.dumps(assignments, sort_keys=True).encode())
    sections = [GUIDE]
    delivered = {}
    seen = set()
    for entry in assignments:
        case, target, left = entry["case_id"], entry["target_smiles"], entry["left"]
        if (not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_-]*", case)
                or case.casefold() in seen or left not in ARMS or not target.strip()):
            raise ValueError(f"Invalid or duplicate review assignment for {case}")
        seen.add(case.casefold())
        sections.append(f"## {case}\n\nTarget `{target}`")
        for side, arm in zip(("left", "right"), ARMS if left == ARMS[0] else ARMS[::-1]):
            data = (root / "trials" / case / arm / "outcome.json").read_bytes()
            digest.update(data)
            outcome = json.loads(data)
            status, seconds, answer = outcome["status"], outcome["seconds"], outcome["answer"]
            if (status not in ("delivered", "timed_out", "error")
                    or type(seconds) not in (int, float)
                    or not math.isfinite(seconds) or seconds < 0):
                raise ValueError(f"Invalid trial outcome for {case} {arm}")
            text = "No submission by the deadline."
            if status == "delivered":
                if not isinstance(answer, str) or not answer.strip():
                    raise ValueError(f"Missing delivered answer for {case} {arm}")
                text = LABELS.sub("[masked]", "\n".join(answer.strip().splitlines()))
                delivered[case, side] = arm
            sections.append(f"### {case} · {side.title()}\n\n{text}")
    if not seen:
        raise ValueError("A review packet requires at least one pair")
    return "\n\n".join(sections) + "\n", digest.hexdigest(), delivered


def _packet_id(trial_digest: str, review_text: str) -> str:
    """Bind the issued text even if instructions or masking change after review."""
    return "r" + hashlib.sha256((trial_digest + review_text).encode()).hexdigest()


def write_review(root: Path, cases: list[dict]) -> None:
    """Write a fresh packet. Share only review/ and retain the key privately."""
    assignments = [
        {"case_id": c["case_id"], "target_smiles": c["target_smiles"], "left": secrets.choice(ARMS)}
        for c in cases
    ]
    text, trial_digest, delivered = _packet(root, assignments)
    packet = _packet_id(trial_digest, text)
    review, key = root / "review", root / "review_key.json"
    if key.exists():
        raise FileExistsError(key)
    review.mkdir()
    with key.open("x", encoding="utf-8") as handle:
        json.dump({"packet": packet, "assignments": assignments}, handle, indent=2)
    (review / "answers.md").write_text(text, encoding="utf-8")
    with (review / "form.csv").open("x", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, FIELDS)
        writer.writeheader()
        for case, side in delivered:
            writer.writerow({"packet": packet, "case_id": case, "side": side})


def score_review(root: Path, form: Path | None = None) -> dict[str, Any]:
    """Report timely verified acceptances per assigned pair after full adjudication."""
    key = json.loads((root / "review_key.json").read_text("utf-8"))
    review = root / "review"
    _, trial_digest, delivered = _packet(root, key["assignments"])
    packet = _packet_id(trial_digest, (review / "answers.md").read_text("utf-8"))
    if packet != key["packet"]:
        raise ValueError("Review packet, key or trial results changed")
    accepted = {c["case_id"]: set() for c in key["assignments"]}
    pending = []
    remaining = delivered.copy()
    with (form or review / "form.csv").open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, strict=True)
        if reader.fieldnames != list(FIELDS):
            raise ValueError("Unexpected review form columns")
        for row in reader:
            pair = row["case_id"], row["side"]
            if (row["packet"] != packet or pair not in remaining
                    or None in row or None in row.values()):
                raise ValueError(f"Unexpected, duplicate or malformed review row {pair}")
            arm = remaining.pop(pair)
            answers = tuple(row[name].strip().lower() for name in DECISIONS)
            if any(value not in ("", "unknown", "yes", "no") for value in answers):
                raise ValueError(f"Invalid decision for {pair}")
            if "" in answers or "unknown" in answers:
                pending.append(pair)
                continue
            if not row["reason"].strip() or (
                "yes" in answers[1:] and not row["source_locator"].strip()
            ):
                raise ValueError(f"Missing reason or required source locator for {pair}")
            if answers == ("yes", "yes", "no"):
                accepted[pair[0]].add(arm)
    if remaining:
        raise ValueError("Review rows missing for delivered answers")
    total = len(accepted)
    report = {
        "status": "pending_review" if pending else "complete" if delivered else "no_deliveries",
        "assigned_pairs": total,
        "delivered": {arm: list(delivered.values()).count(arm) for arm in ARMS},
        "remaining_answers": pending, "pairs": None, "effect_per_100": None,
    }
    if not pending and delivered:
        groups = list(accepted.values())
        counts = {"both": groups.count(set(ARMS)), "neither": groups.count(set())}
        counts.update({f"{arm}_only": groups.count({arm}) for arm in ARMS})
        report["pairs"] = counts
        report["effect_per_100"] = 100 * (counts["assisted_only"] - counts["baseline_only"]) / total
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--form", type=Path, help="Adjudicated copy of review/form.csv")
    args = parser.parse_args()
    print(json.dumps(score_review(args.root, args.form), indent=2))
