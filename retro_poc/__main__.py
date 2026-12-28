"""Run or inspect the single-step development pilot from the repository root."""

from __future__ import annotations

import argparse
from dataclasses import asdict
from itertools import islice
import json
from pathlib import Path
from typing import Any

from .support import TemplateSupport


def main() -> None:
    """Expose each stage independently for inspection and replay."""
    parser = argparse.ArgumentParser(description=__doc__)
    steps = parser.add_subparsers(dest="action", required=True)
    view = steps.add_parser("support", help="Inspect full-release or training-only template sources")
    view.add_argument("template")
    view.add_argument("--training", type=Path)
    view.add_argument("--limit", type=int, default=5)
    for action, description in {
        "prepare": "Build a training-only pilot in a new directory",
        "audit": "Check catalog IDs and retain source measurements",
        "generate": "Generate fixed candidate lists from products",
        "expand": "Repeat search with an additional closer training example",
        "expanded-results": "Score the separate expanded candidate lists",
        "compare": "Compare ranking arms on the saved candidates",
        "report": "Render the offline review",
        "packets": "Make masked, paired review packets",
        "grade": "Check and grade complete responses",
        "suggest": "Inspect proposals and evidence for a new molecule",
    }.items():
        step = steps.add_parser(action, help=description)
        step.add_argument("folder", type=Path)
        if action in ("generate", "expand"):
            step.add_argument("--workers", type=int, default=1)
        if action == "compare":
            step.add_argument("--replay", action="store_true", help="Use the audited external replay")
        if action in ("packets", "grade"):
            step.add_argument("--repeat", action="store_true", help="Use the three follow-up blocks")
        if action == "suggest":
            step.add_argument("target")
    args = parser.parse_args()
    result: Any = None
    if args.action == "support":
        if args.limit < 0:
            parser.error("--limit must be nonnegative")
        db = TemplateSupport(support_db=args.training / "support.sqlite3" if args.training else None)
        links = db.links(args.template)
        result = {
            "database": str(db.path),
            "links": len(links),
            "preview": [asdict(r) for r in islice(db.records(args.template), args.limit)],
        }
    elif args.action == "prepare":
        from .panel import prepare
        prepare(args.folder)
    elif args.action == "audit":
        from .assays import audit
        result = audit(args.folder)
    elif args.action == "generate":
        from .candidates import generate
        generate(args.folder, args.workers)
    elif args.action == "expand":
        from .early import run_early
        run_early(args.folder, args.workers)
    elif args.action == "expanded-results":
        from .expanded_results import compare_expanded
        result = compare_expanded(args.folder)
    elif args.action == "compare":
        from .benchmark import evaluate
        result = evaluate(args.folder, replay=args.replay)
    elif args.action == "report":
        from .report import render
        result = str(render(args.folder))
    elif args.action == "packets":
        from .agent_review import packets, repeats
        if args.repeat:
            repeats(args.folder)
        else:
            packets(args.folder)
    elif args.action == "grade":
        from .agent_review import grade, grade_repeats
        result = grade_repeats(args.folder) if args.repeat else grade(args.folder)
    elif args.action == "suggest":
        from .inspect_step import suggest
        result = suggest(args.folder, args.target)
    if result is not None:
        print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
