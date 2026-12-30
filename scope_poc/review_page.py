"""Package complete local review records and RDKit depictions in an offline page."""

from __future__ import annotations

import argparse
import json
from copy import deepcopy
from pathlib import Path

from .review import LABELS
from .viewer import drawing


def render(reports: list[dict], destination: Path) -> None:
    """Render one or more complete scope reviews, with no external requests."""
    pictures = {}
    pages = []
    for review in reports:
        if review["schema"] != "step_scope_review.v1":
            raise ValueError("Wrong review schema")
        if "scope" in review:
            row = dict(pool="step", scope=review["scope"])
            candidates = [row]
        else:
            candidates = review["candidates"]
        if not candidates:
            raise ValueError("No candidates in this search")
        rows = deepcopy(candidates)
        for c in rows:
            scope = c["scope"]
            before, _, after = scope["proposal"]["reaction"].split(">")
            if before == after or not before or not after:
                raise ValueError("No valid reaction to draw")
            c["inputs"] = scope["proposal"]["sites"] or before.split(".")
            c["target"] = after
            others = [r["reaction"].split(">>")[1] for r in scope["other_sites"]]
            for key in [*c["inputs"], after, *others]:
                if key not in pictures:
                    pictures[key] = drawing(key)
            for axis in scope["axes"]:
                items = [r for group in axis["examples"].values() for r in group]
                items += axis["same_protocol_controls"]
                items += list((axis["matched_contrast"] or {}).values())
                for r in items:
                    key = r["variable"]
                    if key not in pictures:
                        pictures[key] = drawing(key)
        pages.append(
            dict(
                rows=rows,
                ref=review.get("source_ref"),
                warnings=review.get("search_warnings", []),
                policy=review["policy"],
                snapshot=review["snapshot"],
            )
        )
    data = json.dumps(dict(pages=pages, pictures=pictures, labels=LABELS)).replace("<", r"\u003c")
    html = Path(__file__).with_name("review_page.html").read_text(encoding="utf-8")
    destination.write_text(html.replace("__PAYLOAD__", data), encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    parser.add_argument("inputs", nargs="+", type=Path)
    args = parser.parse_args()
    render([json.loads(p.read_text(encoding="utf-8")) for p in args.inputs], args.destination)
