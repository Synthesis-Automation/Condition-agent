"""Identity gaps use reported substances and source counts, before pagination."""

from collections import Counter
from pathlib import Path

from reagent_poc.library import ROCHE_SCOPE
from reagent_poc.pipeline import compile_catalog
from reagent_poc.workbench import ReviewBoard


def _row(
    label: str,
    uses: int,
    parents: int = 1,
    *,
    scope: str = "demo",
    role: str = "reported",
    kind: str = "name",
) -> dict:
    return dict(
        scope=scope,
        corpus="fixture",
        role=role,
        occurrences=uses,
        parents=parents,
        examples=[],
        identifiers=[{"identifier_type": kind, "value": label}],
    )


def _board(tmp_path: Path, *rows: dict) -> ReviewBoard:
    totals = Counter()
    for row in rows:
        totals[row["scope"]] += row["occurrences"]
    demand = dict(
        schema_version="reagent_demand.v1",
        sources={s: {"occurrences": n} for s, n in totals.items()},
        rows=list(rows),
    )
    snapshot = compile_catalog(demand, portfolio=tmp_path / "absent")
    return ReviewBoard(snapshot, "fixture", {})


def test_gaps_include_unresolved_identities_and_exclude_product_work(
    tmp_path: Path,
) -> None:
    marker = _row("no ligand", 80, scope=ROCHE_SCOPE)
    marker["identifiers"].append({"identifier_type": "smiles", "value": "CCO"})
    conflict = _row("EtOH", 15)
    conflict["identifiers"].append({"identifier_type": "smiles", "value": "CO"})
    board = _board(
        tmp_path,
        marker,
        _row("Missing", 70, scope=ROCHE_SCOPE),
        _row("Octanoic acid, TMEDA", 60, scope=ROCHE_SCOPE),
        _row("EtOH", 50),
        _row("XPhos", 40),
        dict(_row("Demo supplemental", 30), supplemental=True),
        _row("Demo missing, TMEDA", 20, scope=ROCHE_SCOPE),
        conflict,
        _row("BINAP", 10),
        _row("Demo unregistered", 5),
    )
    gaps = board.queue(kind="gaps", state="")["items"]
    assert [(r["label"], r["status"]) for r in gaps] == [
        ("Demo missing, TMEDA", "partial"),
        ("EtOH", "conflict"),
        ("BINAP", "ambiguous"),
        ("Demo unregistered", "unresolved"),
    ]
    assert all(not r["substance_id"] for r in gaps)
    assert board.queue(kind="product", text="EtOH")["total"] == 1
    assert board.queue(kind="gaps", scope=ROCHE_SCOPE)["total"] == 1


def test_gaps_do_not_assemble_salts_from_separate_charged_claims(
    tmp_path: Path,
) -> None:
    ions = _row("[K+]", 100, kind="smiles")
    ions["identifiers"].append({"identifier_type": "smiles", "value": "[Cl-]"})
    salt = "[NH3+]CCCCCF.[Cl-]"
    board = _board(
        tmp_path,
        ions,
        _row("[Na+]", 99, kind="smiles"),
        _row("O=C([O-])[O-]", 80, kind="smiles"),
        _row(salt, 2, kind="smiles"),
    )
    assert board.queue(kind="identifier")["total"] == 4
    (gap,) = board.queue(kind="gaps")["items"]
    assert gap["label"] == salt and not gap["substance_id"]


def test_gaps_pick_most_used_matching_row_then_sort_distinct_tasks(
    tmp_path: Path,
) -> None:
    board = _board(
        tmp_path,
        _row("Demo shared", 16, 15, role="Base"),
        _row("Demo shared", 40, 2, role="Ligand"),
        _row("Demo equal A", 20, 3),
        _row("Demo equal B", 20, 3),
        _row("Demo more parents", 20, 4),
    )
    page = board.queue(kind="gaps", limit=2)
    assert page["total"] == 4
    assert [(r["label"], r["occurrences"]) for r in page["items"]] == [
        ("Demo shared", 40),
        ("Demo more parents", 20),
    ]
    tied = board.queue(kind="gaps", offset=2, limit=2)["items"]
    assert [r["id"] for r in tied] == sorted(r["id"] for r in tied)
    assert {r["label"] for r in tied} == {"Demo equal A", "Demo equal B"}
    (base,) = board.queue(kind="gaps", role="Base", text="SHARED")["items"]
    assert base["id"] == page["items"][0]["id"]
    assert base["occurrences"] == 16
    # The standard queue still prefers independent parent support.
    assert board.queue(kind="name", text="shared")["items"][0]["role"] == "Base"


def test_gaps_respect_decisions_and_never_reopen_resolved_aliases(
    tmp_path: Path,
) -> None:
    board = _board(tmp_path, _row("Demo correction", 9), _row("Demo rejected", 3))
    correction, rejection = board.queue(kind="gaps")["items"]
    evidence = dict(reviewer="Fixture", evidence="Demo source")
    decisions = {
        correction["id"]: board.validate(
            id=correction["id"],
            verdict="correct",
            substance_id="cas:64-17-5",
            **evidence,
        ),
        rejection["id"]: board.validate(
            id=rejection["id"], verdict="reject", **evidence
        ),
    }
    replay = ReviewBoard(board.snapshot, "next", decisions)
    assert replay.queue(kind="gaps")["total"] == 0
    assert replay.queue(kind="gaps", state="corrected")["total"] == 0
    assert replay.queue(kind="gaps", state="rejected")["total"] == 1
    assert replay.queue(kind="gaps", state="")["items"][0]["id"] == rejection["id"]
