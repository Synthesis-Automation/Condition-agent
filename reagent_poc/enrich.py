"""Build, inspect and curate a local catalog. No network activity is initiated."""

from __future__ import annotations

import argparse
from contextlib import closing
import json
from pathlib import Path
import sqlite3
from tempfile import NamedTemporaryFile
from threading import RLock

from .breadth import build_breadth
from .demand import DATA
from .pipeline import (
    HOME,
    PROPOSALS,
    benchmark_panel,
    compile_catalog,
    digest,
    encode,
    reported_digest,
)
from .workbench import ReviewBoard
from .verification import EVIDENCE


class StaleReview(ValueError):
    """The catalog or decisions changed since this item was displayed."""


class CatalogStore:
    """Atomically publish snapshots and append review events to a local database."""

    def __init__(self, home: Path = HOME) -> None:
        self.path = home / "reagent_workbench.sqlite"
        self._board: ReviewBoard | None = None
        self._lock = RLock()

    def _open(self, mode: str) -> sqlite3.Connection:
        return sqlite3.connect(
            self.path.resolve().as_uri() + "?mode=" + mode, uri=True, timeout=15
        )

    @staticmethod
    def _events(db: sqlite3.Connection) -> dict[str, dict]:
        return {
            key: json.loads(payload)
            for key, payload in db.execute(
                "SELECT task, payload FROM decisions ORDER BY seq"
            )
        }

    def _read(self, db: sqlite3.Connection) -> ReviewBoard:
        version, change = db.execute(
            "SELECT version, COALESCE((SELECT MAX(seq) FROM decisions), 0) FROM publication"
        ).fetchone()
        revision = f"{version}.{change}"
        if self._board is None or self._board.revision != revision:
            snapshot = json.loads(
                db.execute("SELECT payload FROM publication").fetchone()[0]
            )
            self._board = ReviewBoard(snapshot, revision, self._events(db))
        return self._board

    def current(self) -> ReviewBoard | None:
        """Read a consistent view, reloading after local publication or another review."""
        if not self.path.is_file() or not self.path.stat().st_size:
            return None
        with self._lock, closing(self._open("ro")) as db:
            db.execute("BEGIN")
            return self._read(db)

    def publish(self, snapshot: dict) -> ReviewBoard:
        """Replace only the compiled snapshot. Keep the decision history on rebuild."""
        payload = encode(snapshot)
        version = digest(snapshot)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with self._lock, closing(self._open("rwc")) as db, db:
            db.execute("BEGIN IMMEDIATE")
            db.execute(
                "CREATE TABLE IF NOT EXISTS publication(version TEXT PRIMARY KEY, payload TEXT NOT NULL)"
            )
            db.execute(
                "CREATE TABLE IF NOT EXISTS decisions("
                "seq INTEGER PRIMARY KEY, task TEXT NOT NULL, payload TEXT NOT NULL)"
            )
            db.execute("DELETE FROM publication")
            db.execute("INSERT INTO publication VALUES (?, ?)", (version, payload))
            # Validate the complete projection inside the transaction. A bad
            # import must leave the previous version and reviews available.
            return self._read(db)

    def decide(self, *, revision: str, **fields: object) -> dict:
        """Validate within a write transaction and reject stale edits from another tab."""
        if not self.path.is_file():
            raise ValueError("Build the catalog before submitting a review.")
        with self._lock, closing(self._open("rw")) as db, db:
            db.execute("BEGIN IMMEDIATE")
            previous = self._read(db)
            if revision != previous.revision:
                raise StaleReview(
                    "The catalog changed. Reload the review queue and check the evidence."
                )
            event = previous.validate(**fields)
            event["revision"] = revision
            db.execute(
                "INSERT INTO decisions(task, payload) VALUES (?, ?)",
                (event["id"], encode(event)),
            )
            self._board = None
            board = self._read(db)
            return {
                "revision": board.revision,
                "state": {
                    "accept": "accepted",
                    "reject": "rejected",
                    "correct": "corrected",
                }[event["verdict"]],
            }

    def frozen_panel(self) -> dict | None:
        """Reuse membership across definition refreshes, even if a rebuild is required."""
        if not self.path.is_file() or not self.path.stat().st_size:
            return None
        with closing(self._open("ro")) as db:
            if not db.execute(
                "SELECT 1 FROM sqlite_master WHERE name='publication'"
            ).fetchone():
                return None
            return json.loads(
                db.execute("SELECT payload FROM publication").fetchone()[0]
            )["panel"]

    def mapped_ids(self) -> tuple[str, ...]:
        """Include new alias targets in the next supplier pass without altering panel selection."""
        if not self.path.is_file() or not self.path.stat().st_size:
            return ()
        with closing(self._open("ro")) as db:
            if not db.execute(
                "SELECT 1 FROM sqlite_master WHERE name='decisions'"
            ).fetchone():
                return ()
            return tuple(
                sorted(
                    {
                        e["substance_id"]
                        for e in self._events(db).values()
                        if e.get("mapping")
                    }
                )
            )


def build(
    home: Path = HOME,
    *,
    demand: Path | None = None,
    portfolio: Path | None = None,
    proposals: Path | None = PROPOSALS,
    evidence: Path = EVIDENCE,
    size: int = 300,
    refreeze: bool = False,
) -> ReviewBoard:
    """Compile and publish the selected source data. Network retrieval is separate."""
    store = CatalogStore(home)
    source = demand or home / "demand.json"
    if not source.is_file():
        raise ValueError("Missing demand.json. Run python -m reagent_poc.demand first.")
    data = json.loads(source.read_text("utf-8-sig"))
    panel = None
    if not refreeze:
        panel = store.frozen_panel() or benchmark_panel(reported_digest(data), size)
    snapshot = compile_catalog(
        data,
        panel=panel,
        size=size,
        portfolio=portfolio,
        proposals=proposals,
        evidence=evidence,
        supplemental_ids=store.mapped_ids(),
    )
    return store.publish(snapshot)


def _check_path(output: Path, previous: Path | None = None) -> None:
    if output.suffix.lower() != ".json":
        raise ValueError("Choose a JSON file for the report")
    if output.exists() and (previous is None or not output.samefile(previous)):
        raise ValueError("Choose a new report path")


def _write_report(output: Path, data: dict) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    temp = None
    try:
        with NamedTemporaryFile(
            "w", encoding="utf-8", dir=output.parent, delete=False
        ) as handle:
            temp = Path(handle.name)
            handle.write(encode(data) + "\n")
        temp.replace(output)
    finally:
        if temp is not None:
            temp.unlink(missing_ok=True)


def export_breadth(
    board: ReviewBoard,
    *,
    output: Path,
    previous: Path | None = None,
    references: Path | None = None,
    record_data: Path | None = None,
    roles: bool = False,
) -> dict:
    """Write a local queue atomically and return compact counts for the terminal."""
    _check_path(output, previous)
    prior = json.loads(previous.read_text(encoding="utf-8-sig")) if previous else None
    data = build_breadth(
        board, references=references, previous=prior, record_data=record_data, roles=roles,
    )
    _write_report(output, data)
    summary = {
        **{k: data[k] for k in (
            "schema_version", "catalog_revision", "all", "core", "task_counts",
            "candidate_groups", "with_reference",
        )},
        "changes": {k: len(v) for k, v in data["changes"].items()},
        "reference_audit": {
            k: v for k, v in data["reference_audit"].items() if k != "checks"
        },
        "output": str(output),
    }
    if roles:
        summary["role_coverage"] = data["role_coverage"]["all"]
    if record_data is not None:
        summary["record_totals"] = data["record_coverage"]["totals"]
        if roles:
            summary["record_roles"] = data["record_coverage"]["role_counts"]
    return summary


def main() -> None:
    """Publish a catalog or inspect local coverage and evidence for the next review."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--home", type=Path, default=HOME)
    commands = parser.add_subparsers(dest="action", required=True)
    rebuild = commands.add_parser("build")
    rebuild.add_argument("--demand", type=Path)
    rebuild.add_argument("--portfolio", type=Path)
    rebuild.add_argument("--proposals", type=Path, default=PROPOSALS)
    rebuild.add_argument("--evidence", type=Path, default=EVIDENCE)
    rebuild.add_argument("--size", type=int, default=300)
    rebuild.add_argument(
        "--refreeze", action="store_true", help="Replace the existing evaluation panel"
    )
    commands.add_parser("coverage")
    breadth = commands.add_parser("breadth", help="Export common material review tasks")
    breadth.add_argument("--output", type=Path, required=True)
    breadth.add_argument("--previous", type=Path, help="Compare with a prior breadth report")
    breadth.add_argument("--references", type=Path, help="Local CAS and MDL search evidence in JSONL")
    breadth.add_argument(
        "--roles", action="store_true",
        help="Audit unique, ambiguous and conflicting role choices for graph-bearing identities",
    )
    breadth.add_argument(
        "--records", type=Path, nargs="?", const=DATA, dest="record_data", metavar="DATA_DIR",
        help="Replay original wells and observations to measure complete records and task impact",
    )
    contributors = commands.add_parser(
        "contributors", help="Compare contributing reactants with reported conditions"
    )
    contributors.add_argument("--output", type=Path, required=True)
    contributors.add_argument("--data", type=Path, default=DATA)
    contributors.add_argument(
        "--substance-id", action="append", dest="substance_ids", default=[],
        help="Inspect a registry ID instead of the default panel. Repeat for several IDs.",
    )
    queue = commands.add_parser("queue")
    for flag in ("scope", "role", "kind", "text"):
        queue.add_argument("--" + flag, default="")
    queue.add_argument("--state", default="pending")
    queue.add_argument("--offset", type=int, default=0)
    queue.add_argument("--limit", type=int, default=20)
    options = vars(parser.parse_args())
    action = options.pop("action")
    home = options.pop("home")
    try:
        board = (
            build(home, **options)
            if action == "build"
            else CatalogStore(home).current()
        )
        if board is None:
            raise ValueError("Run python -m reagent_poc.enrich build first.")
        if action == "breadth":
            result = export_breadth(board, **options)
        elif action == "contributors":
            from .contributors import build_contributors

            output = options["output"]
            _check_path(output)
            report = build_contributors(
                board, data=options["data"], substance_ids=tuple(options["substance_ids"])
            )
            _write_report(output, report)
            result = {
                "schema_version": report["schema_version"], "catalog_revision": board.revision,
                "summary": report["summary"], "output": str(output),
            }
        else:
            result = board.queue(**options) if action == "queue" else board.coverage()
    except (ValueError, KeyError, TypeError, OSError, sqlite3.Error) as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
