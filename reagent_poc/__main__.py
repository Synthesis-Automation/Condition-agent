"""Command line access to the Pd ligand pilot."""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from .catalog import load_catalog, structural_neighbors
from .screens import LigandReport, available_contexts, compare_ligands
from .source import DEFAULT_SOURCE, fetch_source


def _report_json(report: LigandReport, include_wells: bool) -> dict:
    result = asdict(report)
    if include_wells:
        return result
    for row in result["comparisons"]:
        example = row.pop("evidence")[0]
        row["example"] = {
            "experiment": example["experiment"],
            "plate": example["plate"],
            "anchor_coordinates": [w["coordinate"] for w in example["anchor"]],
            "candidate_coordinates": [w["coordinate"] for w in example["candidate"]],
        }
    return result


def main() -> None:
    """Run a local query or explicitly download the pinned source."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--source", type=Path, default=DEFAULT_SOURCE, help="Roche v2.1 Parquet path"
    )
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("fetch", help="Fetch and verify the pinned Roche dataset")
    commands.add_parser(
        "panel", help="List seed ligands, registry IDs and exact precatalysts"
    )
    for action in ("neighbors", "contexts", "compare"):
        sub = commands.add_parser(action)
        sub.add_argument("ligand", help="Panel ligand name or stable CAS ID")
        if action == "compare":
            sub.add_argument(
                "--reaction", help="Limit comparison to one source reaction label"
            )
            sub.add_argument(
                "--partners", nargs=2, required=True, metavar=("FG_A", "FG_B")
            )
            sub.add_argument("--form", help="Exact panel form, e.g. Pd(crotyl)Cl")
            sub.add_argument(
                "--evidence",
                action="store_true",
                help="Include every matched well and background",
            )
    args = parser.parse_args()
    try:
        if args.command == "fetch":
            print(fetch_source(args.source))
            return
        if args.command == "panel":
            result = asdict(load_catalog())
        elif args.command == "neighbors":
            result = [asdict(item) for item in structural_neighbors(args.ligand)]
        elif args.command == "contexts":
            counts = available_contexts(args.ligand, args.source)
            result = [
                {**asdict(context), "anchor_wells": count}
                for context, count in sorted(
                    counts.items(), key=lambda x: (-x[1], x[0].reaction, x[0].partners)
                )
            ]
        else:
            partners = tuple(sorted(value.strip() for value in args.partners))
            reactions = [args.reaction]
            if args.reaction is None:
                contexts = available_contexts(args.ligand, args.source)
                reactions = sorted(
                    c.reaction for c in contexts if c.partners == partners
                )
            reports = [
                _report_json(
                    compare_ligands(
                        args.ligand,
                        reaction=reaction,
                        partners=partners,
                        form=args.form,
                        path=args.source,
                    ),
                    args.evidence,
                )
                for reaction in reactions
            ]
            result = reports[0] if args.reaction is not None else reports
        print(json.dumps(result, indent=2, ensure_ascii=True, allow_nan=False))
    except (ValueError, OSError) as exc:
        parser.exit(2, f"{exc}\n")


if __name__ == "__main__":
    main()
