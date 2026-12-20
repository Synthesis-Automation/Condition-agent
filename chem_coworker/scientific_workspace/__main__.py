"""Run recorded scientific operations with JSON request files."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Sequence

from .core.store import canonical_bytes
from .paths import REPOSITORY_ROOT
from .workspace import ScientificWorkspace


def main(argv: Sequence[str] | None = None) -> int:
    """Create, inspect, invoke, annotate, and replay scientific investigations."""
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    create = sub.add_parser("init")
    create.add_argument("workspace")
    create.add_argument("--objective", required=True)
    create.add_argument("--repository", default=str(REPOSITORY_ROOT))
    create.add_argument("--artifacts", help="JSON file mapping artifact names to local paths")
    for name in ("help", "catalog", "summary", "describe", "call-summary", "preview", "condition-evidence",
                 "capabilities", "run",
                 "run-python", "show", "replay", "note", "attach", "status", "fetch-source",
                 "inspect-source", "capture-source"):
        command = sub.add_parser(name)
        command.add_argument("workspace")
        if name == "help":
            command.add_argument("names", nargs="*", help="Workspace helpers or scientific operations")
        elif name == "catalog":
            command.add_argument("--operation", action="append", default=[])
        elif name == "preview":
            command.add_argument("reference")
            command.add_argument("--columns", nargs="+")
            command.add_argument("--offset", type=int, default=0)
            command.add_argument("--limit", type=int, default=10)
        elif name == "condition-evidence":
            command.add_argument("reference", help="Saved condition review reference")
            command.add_argument("row_ids", type=int, nargs="+", help="One-based original review IDs")
        elif name == "call-summary":
            command.add_argument("reference")
            command.add_argument("--detailed", action="store_true")
        elif name == "capture-source":
            command.add_argument("file", help="UTF-8 text or JSON export inside the investigation")
            command.add_argument("--url", required=True)
            command.add_argument("--title")
            command.add_argument("--locator")
            command.add_argument("--reference-id")
            command.add_argument("--text-path", help="JSON list of literal keys/indices; [] for a JSON string")
        elif name == "run":
            command.add_argument("operation")
            command.add_argument("--input", required=True, help="JSON object with operation arguments")
        elif name == "fetch-source":
            command.add_argument("url")
            command.add_argument("--title")
            command.add_argument("--retry-network", action="store_true", help="Retry after a known permission change")
            command.add_argument("--reference-id", help="Agent-attributed corpus publication identity")
        elif name == "inspect-source":
            command.add_argument("reference")
            command.add_argument("--query")
            command.add_argument("--offset", type=int, default=0)
            command.add_argument("--limit", type=int, default=4000)
        elif name == "run-python":
            command.add_argument("script", help="Python file relative to the investigation")
            command.add_argument("--input", required=True, help="JSON parameters file")
            command.add_argument("--evidence", action="append", default=[])
            command.add_argument("--timeout", type=int, default=60)
        elif name in {"show", "replay"}:
            command.add_argument("reference")
            if name == "show":
                command.add_argument("--full", action="store_true", help="Explicit full artifact export")
                command.add_argument("--path", default="[]", help="JSON list of literal keys/indices")
                command.add_argument("--offset", type=int, default=0)
                command.add_argument("--limit", type=int, default=5)
        elif name == "note":
            command.add_argument("kind", choices=("hypothesis", "decision", "question", "limitation", "review"))
            command.add_argument("--text", required=True)
            command.add_argument("--evidence", action="append", default=[])
        elif name == "attach":
            command.add_argument("file")
            command.add_argument("--description", required=True)
            command.add_argument("--evidence", action="append", default=[])
        elif name == "status":
            command.add_argument("status")
            command.add_argument("--reason", required=True)
    args = parser.parse_args(argv)
    try:
        if args.command == "init":
            paths = json.loads(Path(args.artifacts).read_text("utf-8")) if args.artifacts else {}
            workspace = ScientificWorkspace.create(
                args.workspace, objective=args.objective, repository=args.repository, artifacts=paths,
            )
            result = workspace.store.summary()
        else:
            workspace = ScientificWorkspace(args.workspace)
            if args.command == "preview":
                print(workspace.preview(args.reference, columns=args.columns, limit=args.limit, offset=args.offset))
                return 0
            if args.command == "condition-evidence":
                saved = workspace.store.read_artifact(args.reference)
                if (not isinstance(saved, dict) or saved.get("operation") != "review_condition_leads"
                        or saved.get("execution_status") != "completed"):
                    raise ValueError("Provide a completed condition review reference")
                query = workspace.conditions(saved["result"]["reaction_smiles"])
                result = query.evidence(args.reference, args.row_ids)
            elif args.command == "help":
                result = workspace.help(args.names or None)
            elif args.command == "catalog":
                result = workspace.operations.catalog()
                if args.operation:
                    for name in args.operation:
                        workspace.operations.definition(name)
                    result = [item for item in result if item["name"] in args.operation]
            elif args.command == "summary":
                result = workspace.store.summary()
            elif args.command == "describe":
                result = workspace.describe()
            elif args.command == "call-summary":
                result = workspace.call_summary(args.reference, detailed=args.detailed)
            elif args.command == "capture-source":
                event = workspace.capture_source_file(
                    args.file, url=args.url, title=args.title, locator=args.locator,
                    reference_id=args.reference_id,
                    text_path=json.loads(args.text_path) if args.text_path is not None else None,
                )
                result = workspace.call_summary(event)
            elif args.command == "capabilities":
                result = workspace.capabilities()
            elif args.command == "fetch-source":
                event = workspace.fetch_source(args.url, title=args.title, retry_network=args.retry_network,
                                               reference_id=args.reference_id)
                value = workspace.store.read_artifact(event.artifact_ref)
                result = {"event": event, "retrieval_status": value["retrieval_status"],
                          "extraction_status": value["extraction"]["status"], "error": value.get("error")}
                print(canonical_bytes(result).decode("utf-8"))
                return 0 if value["retrieval_status"] == "completed" else 1
            elif args.command == "inspect-source":
                result = workspace.inspect_source(args.reference, query=args.query, offset=args.offset, limit=args.limit)
            elif args.command == "show":
                if args.full and (args.path != "[]" or args.offset or args.limit != 5):
                    raise ValueError("Choose --full or paged inspection arguments")
                result = (workspace.store.read_artifact(args.reference) if args.full else
                          workspace.inspect_artifact(args.reference, path=json.loads(args.path),
                                                     offset=args.offset, limit=args.limit))
            elif args.command == "run":
                event = workspace.run(args.operation, json.loads(Path(args.input).read_text("utf-8")))
                result = workspace.call_summary(event)
                print(canonical_bytes(result).decode("utf-8"))
                return 0 if result["execution_status"] == "completed" else 1
            elif args.command == "run-python":
                event = workspace.run_python(args.script, json.loads(Path(args.input).read_text("utf-8")),
                                             evidence_refs=tuple(args.evidence), timeout_seconds=args.timeout)
                result = workspace.call_summary(event)
                print(canonical_bytes(result).decode("utf-8"))
                return 0 if result["execution_status"] == "completed" else 1
            elif args.command == "replay":
                event = workspace.replay(args.reference)
                result = workspace.store.read_artifact(event.artifact_ref)
                print(canonical_bytes({"event": event, "matches": result["matches"]}).decode("utf-8"))
                return 0 if result["matches"] else 1
            elif args.command == "note":
                result = workspace.store.note(args.kind, args.text, evidence_refs=tuple(args.evidence))
            elif args.command == "attach":
                result = workspace.store.attach_file(args.file, description=args.description, evidence_refs=tuple(args.evidence))
            else:
                result = workspace.store.set_status(args.status, args.reason)
        print(canonical_bytes(result).decode("utf-8"))
        return 0
    except (OSError, ValueError, TypeError, RuntimeError) as exc:
        print(canonical_bytes({"error": str(exc), "error_type": type(exc).__name__}).decode("utf-8"))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
