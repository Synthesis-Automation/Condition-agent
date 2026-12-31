"""Resolve reagents, review evidence, browse products and compare Pd screens."""

import argparse
import json
import sys
from dataclasses import asdict
from datetime import date
from pathlib import Path
from tempfile import NamedTemporaryFile

from condition_registry import IdentityResolver, make_name_decision, read_name_decisions

from .audit import audit_roche, ligand_observation
from .catalog import load_catalog
from .hte import (
    DEFAULT_MINIMUM_EXPERIMENTS,
    OBJECTIVES,
    SOURCING,
    design_panel,
    panel_contexts,
)
from .hte_csv import panel_csv, reaction_panel_csv
from .reaction_panel import reaction_panel
from .library import ReagentLibrary, source_marker
from .precedents import reported_uses
from .products import FORMS, PRODUCTS_PATH, product_changes
from .screens import LigandReport, available_contexts, compare_ligands
from .similarity import ROLES, SORTS, SimilarityEngine
from .source import DEFAULT_SOURCE, fetch_source


def _save(path: Path, text: str) -> None:
    """Replace a validated destination only after writing a complete file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, delete=False) as stream:
        temporary = Path(stream.name)
    try:
        temporary.write_text(text, encoding="utf-8")
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def _record(args: argparse.Namespace) -> dict:
    if source_marker(args.scope, args.label):
        raise ValueError("A source control or missing label cannot become an alias")
    record = make_name_decision(
        scope=args.scope,
        label=args.label,
        substance_id=args.substance_id,
        verdict=args.verdict,
        reviewer=args.reviewer,
        reviewed_on=date.today().isoformat(),
        evidence=args.evidence,
    )
    path = args.reviews
    existing = read_name_decisions(path) if path.exists() else ()
    resolver = IdentityResolver((*existing, record))
    result = resolver.resolve(args.label, scope=args.scope)
    if args.verdict == "accept" and result.substance_id != args.substance_id:
        raise ValueError(
            "This decision contradicts existing evidence. Review the identity."
        )
    if record not in existing:
        _save(
            path,
            "".join(
                json.dumps(asdict(row), ensure_ascii=False) + "\n"
                for row in (*existing, record)
            ),
        )
    return asdict(record)


def _batch(library: ReagentLibrary, path: str) -> None:
    stream = sys.stdin if path == "-" else open(path, encoding="utf-8-sig")
    try:
        for line_no, line in enumerate(stream, 1):
            if not line.strip():
                continue
            try:
                data = json.loads(line)
                if not isinstance(data, dict) or not any(
                    key in data for key in ("query", "cas", "smiles", "mfcd")
                ):
                    raise ValueError(
                        "Expected an object with query, cas, smiles or mfcd"
                    )
                for key, value in data.items():
                    if not isinstance(value, bool if key == "stock" else str):
                        raise ValueError(f"Invalid value for {key}")
                report = library.lookup(**data)
                print(json.dumps(asdict(report), allow_nan=False))
            except (TypeError, ValueError) as exc:
                raise ValueError(f"Bad input at line {line_no}: {exc}") from exc
    finally:
        if stream is not sys.stdin:
            stream.close()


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
    diff = commands.add_parser(
        "changes", help="Review only added, changed or absent listings"
    )
    diff.add_argument("previous", type=Path)
    diff.add_argument("current", type=Path)
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--reviews", type=Path, help="Source-specific decisions JSONL")
    common.add_argument("--catalog", type=Path, default=PRODUCTS_PATH)
    common.add_argument(
        "--published",
        action="store_true",
        help="Use locally reviewed mappings and products",
    )
    lookup = commands.add_parser(
        "lookup", parents=[common], help="Inspect chemical and supplier evidence"
    )
    lookup.add_argument(
        "query", nargs="?", default="", help="Name, ID, CAS or product code"
    )
    lookup.add_argument("--scope", default="", help="Versioned source, e.g. roche-v2.1")
    lookup.add_argument(
        "--supplier", default="", help="Treat query as this supplier's code"
    )
    lookup.add_argument("--cas", default="")
    lookup.add_argument("--smiles", default="")
    lookup.add_argument(
        "--mfcd", default="", help="Exact MDL identifier, e.g. MFCD00012453"
    )
    lookup.add_argument("--ligand", help="Co-reported ligand label for a catalyst")
    lookup.add_argument(
        "--stock", action="store_true", help="Check offline graph indexes"
    )
    browse = commands.add_parser(
        "products", parents=[common], help="Browse dated listings"
    )
    browse.add_argument("text", nargs="?", default="")
    browse.add_argument("--supplier", default="")
    browse.add_argument("--form", choices=FORMS, default="")
    browse.add_argument("--role", default="")
    search = commands.add_parser(
        "search",
        parents=[common],
        help="Find registry candidates by alias or possible role",
    )
    search.add_argument("text", nargs="?", default="")
    search.add_argument("--role", default="")
    search.add_argument("--limit", type=int, default=20)
    search.add_argument("--offset", type=int, default=0)
    search.add_argument(
        "--stock",
        action="store_true",
        help="Annotate with local and supplier graph evidence",
    )
    batch = commands.add_parser(
        "batch", parents=[common], help="Lookup JSONL requests in order"
    )
    batch.add_argument("path", help="File or - for stdin")
    audit = commands.add_parser(
        "audit", parents=[common], help="Audit Roche names and supplier coverage"
    )
    audit.add_argument(
        "--output", type=Path, help="Save full JSON report including review flags"
    )
    record = commands.add_parser(
        "record", help="Save a reviewed exact label in one source"
    )
    record.add_argument("verdict", choices=("accept", "reject"))
    record.add_argument("label")
    record.add_argument("substance_id")
    record.add_argument("--scope", required=True)
    record.add_argument("--reviews", type=Path, required=True)
    record.add_argument("--reviewer", required=True)
    record.add_argument("--evidence", required=True)
    commands.add_parser("fetch", help="Fetch and verify the pinned Roche dataset")
    commands.add_parser(
        "panel", help="List seed ligands, registry IDs and exact precatalysts"
    )
    transfer = commands.add_parser(
        "reaction-panel", help="Propose a panel supported by matching reaction edits"
    )
    transfer.add_argument("query", help="Resolved reference or preformed complex")
    transfer.add_argument("--reaction-smiles", required=True)
    transfer.add_argument("--role", choices=ROLES, default="")
    transfer.add_argument("--precursor", default="")
    transfer.add_argument("--budget", type=int, default=4)
    transfer.add_argument(
        "--frequency-fallback", action="store_true",
        help="Fill open wells by general use, labelled separately from matching precedents",
    )
    transfer.add_argument("--sourcing", choices=SOURCING, default="all")
    transfer.add_argument("--exclude", action="append", default=[])
    transfer.add_argument("--csv", type=Path)
    uses = commands.add_parser(
        "precedents", help="Inspect original condition records for one published identity"
    )
    uses.add_argument("query", help="Resolved material name or registry ID")
    uses.add_argument("--reactant", default="", help="Exact reactant SMILES")
    uses.add_argument("--limit", type=int, default=3, help="Examples per corpus")
    neighbors = commands.add_parser(
        "neighbors",
        parents=[common],
        help="Compare alternatives within a supported reagent role",
    )
    neighbors.add_argument("query", help="Name, ID or CAS number")
    neighbors.add_argument("--scope", default="")
    neighbors.add_argument("--role", choices=ROLES, default="")
    neighbors.add_argument("--sort", choices=SORTS, default="structure")
    neighbors.add_argument("--limit", type=int, default=10)
    neighbors.add_argument("--linked-only", action="store_true")
    neighbors.add_argument(
        "--no-screen", action="store_true", help="Skip the Roche index"
    )
    neighbors.add_argument(
        "--minimum-experiments",
        type=int,
        help="Minimum matched ELNs for outcome sort (default 3)",
    )
    hte = commands.add_parser(
        "hte",
        parents=[common],
        help="Propose a one-factor HTE panel including its reference",
    )
    discovery = commands.add_parser(
        "hte-contexts",
        parents=[common],
        help="List reported HTE partner pairs and catalyst systems",
    )
    for command in (hte, discovery):
        command.add_argument("query", help="Resolved reagent or preformed complex")
        command.add_argument("--scope", default="")
        command.add_argument("--role", choices=ROLES, default="")
        command.add_argument(
            "--precursor", default="", help="Exact mapped form for a ligand"
        )
        command.add_argument(
            "--reaction-smiles",
            default="",
            help="Restrict evidence to compatible reacting handles",
        )
    hte.add_argument(
        "--budget", type=int, default=8, help="Total wells including reference"
    )
    hte.add_argument(
        "--reaction", default="", help="Reported reaction label from hte-contexts"
    )
    hte.add_argument(
        "--partners", nargs=2, default=(), help="Both reported partner labels"
    )
    hte.add_argument(
        "--catalyst", default="", help="Reported fixed catalyst for a base, solvent, coupling reagent or additive"
    )
    hte.add_argument(
        "--ligand", default="", help="Ligand label reported with the fixed catalyst"
    )
    hte.add_argument("--sourcing", choices=SOURCING, default="all")
    hte.add_argument(
        "--objective",
        choices=OBJECTIVES,
        default="balanced",
        help="Balance the panel (default), favor historical LC area gains, or maximize diversity",
    )
    hte.add_argument(
        "--minimum-experiments",
        type=int,
        default=DEFAULT_MINIMUM_EXPERIMENTS,
        help="Minimum matched experiments for matched or higher-area picks only",
    )
    hte.add_argument("--no-screen", action="store_true", help="Skip the Roche index")
    hte.add_argument(
        "--exclude",
        action="append",
        default=[],
        help="Repeat to exclude more substances",
    )
    hte.add_argument(
        "--csv", type=Path, help="Save a review CSV alongside JSON on stdout"
    )
    for action in ("contexts", "compare"):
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
        if args.command == "reaction-panel":
            proposal = reaction_panel(
                args.query, args.reaction_smiles, role=args.role, precursor=args.precursor,
                frequency_fallback=args.frequency_fallback,
                budget=args.budget, sourcing=args.sourcing, exclude=tuple(args.exclude),
            )
            if args.csv:
                if args.csv.suffix.lower() != ".csv" or args.csv.exists():
                    raise ValueError("Provide a new .csv file for the reaction panel.")
                args.csv.parent.mkdir(parents=True, exist_ok=True)
                with args.csv.open("x", encoding="utf-8-sig", newline="") as output:
                    output.write(reaction_panel_csv(proposal))
            result = asdict(proposal)
        elif args.command == "precedents":
            result = asdict(reported_uses(args.query, reactant=args.reactant, limit=args.limit))
        elif args.command == "record":
            result = _record(args)
        elif args.command == "changes":
            result = [asdict(c) for c in product_changes(args.previous, args.current)]
        elif args.command in (
            "lookup",
            "batch",
            "products",
            "search",
            "audit",
            "neighbors",
            "hte",
            "hte-contexts",
        ):
            board = None
            if args.published:
                from .enrich import CatalogStore

                if args.reviews or args.catalog != PRODUCTS_PATH:
                    raise ValueError(
                        "Choose either --published or explicit catalog and decision files"
                    )
                board = CatalogStore().current()
                if board is None:
                    raise ValueError("Run python -m reagent_poc.enrich build first.")
            library = (
                board.library
                if board
                else ReagentLibrary(products=args.catalog, reviews=args.reviews)
            )
            if args.command in ("hte", "hte-contexts", "neighbors"):
                engine = SimilarityEngine(
                    library,
                    board=board,
                    source=None if getattr(args, "no_screen", False) else args.source,
                )
            if args.command == "hte-contexts":
                result = asdict(
                    panel_contexts(
                        args.query,
                        engine=engine,
                        role=args.role,
                        scope=args.scope,
                        precursor=args.precursor,
                        reaction_smiles=args.reaction_smiles,
                    )
                )
            elif args.command == "hte":
                panel = design_panel(
                    args.query,
                    engine=engine,
                    role=args.role,
                    scope=args.scope,
                    budget=args.budget,
                    objective=args.objective,
                    precursor=args.precursor,
                    sourcing=args.sourcing,
                    minimum_experiments=args.minimum_experiments,
                    exclude=tuple(args.exclude),
                    reaction_smiles=args.reaction_smiles,
                    reaction=args.reaction,
                    partners=tuple(args.partners),
                    catalyst=args.catalyst,
                    ligand=args.ligand,
                )
                if args.csv:
                    if args.csv.suffix.lower() != ".csv" or args.csv.exists():
                        raise ValueError("Provide a new .csv file for the HTE review.")
                    args.csv.parent.mkdir(parents=True, exist_ok=True)
                    with args.csv.open("x", encoding="utf-8-sig", newline="") as output:
                        output.write(panel_csv(panel))
                result = asdict(panel)
            elif args.command == "neighbors":
                result = asdict(
                    engine.neighbors(
                        args.query,
                        role=args.role,
                        scope=args.scope,
                        sort=args.sort,
                        linked_only=args.linked_only,
                        limit=args.limit,
                        minimum_experiments=args.minimum_experiments,
                    )
                )
            elif args.command == "lookup":
                report = library.lookup(
                    args.query,
                    scope=args.scope,
                    cas=args.cas,
                    smiles=args.smiles,
                    mfcd=args.mfcd,
                    supplier=args.supplier,
                    stock=args.stock,
                )
                result = asdict(report)
                if board and report.identity.substance_id:
                    result["supplier_leads"] = board.offers(
                        report.identity.substance_id
                    )
                    result["pending_products"] = board.pending_products(
                        report.identity.substance_id
                    )
                if args.ligand:
                    ligand = library.lookup(args.ligand, scope=args.scope)
                    result["ligand_observation"] = asdict(
                        ligand_observation(report, ligand)
                    )
            elif args.command == "batch":
                _batch(library, args.path)
                return
            elif args.command == "search":
                result = [
                    asdict(item)
                    for item in library.search(
                        args.text,
                        role=args.role,
                        limit=args.limit,
                        offset=args.offset,
                        stock=args.stock,
                    )
                ]
            elif args.command == "products":
                result = [
                    asdict(item)
                    for item in library.products(
                        args.text,
                        supplier=args.supplier,
                        form=args.form,
                        role=args.role,
                    )
                ]
            else:
                result = audit_roche(library, args.source)
                if args.output:
                    if args.output.exists():
                        previous = json.loads(args.output.read_text("utf-8"))
                        if (
                            not isinstance(previous, dict)
                            or previous.get("schema_version")
                            != result["schema_version"]
                        ):
                            raise ValueError("Output exists and is not a reagent audit")
                    _save(args.output, json.dumps(result, indent=2))
                    result["output"] = str(args.output)
                rows = result.pop("rows")
                result["priority_reviews"] = sum(
                    row["priority"] and row["needs_review"] for row in rows
                )
                result["review_count"] = sum(row["needs_review"] for row in rows)
                result["paired_labels"] = len(result.pop("ligand_observations"))
        elif args.command == "panel":
            result = asdict(load_catalog())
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
