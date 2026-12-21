"""Prepare disjoint agent packets, then independently score returned indices."""

import argparse
import json
from pathlib import Path

from xtb_poc import aryl_bromides

_ARMS = ("rdkit", "precedents", "quantum")
_PRIMARY = "C-C (C-B cleavage)"
_QUESTION = """For each substrate in queries.jsonl, choose which aromatic C–Br carbon
was substituted in a reported Pd-containing cross-coupling with an arylboron
partner. There are exactly two inequivalent aryl bromides. No conditions or
observed product are supplied. Indices start at zero in RDKit on these SMILES.
Use chemical judgment and Python/RDKit as you see fit. You may use only the
files supplied in this packet and permitted tools, no other sources.
Give one best carbon index per ID even if uncertain. Include confidence
(low, medium or high) and one short reason per case. Write answers.jsonl,
one JSON object per line with id, carbon_index, confidence and reason. Save
any scripts used in this packet. No access to other packets or outcomes."""


def _read(path: Path) -> list[dict]:
    return [json.loads(row) for row in path.read_text("utf-8").splitlines()]


def _panel(run: Path) -> list[dict]:
    return sorted(
        (r for r in _read(run / "panel/labels.jsonl") if r["stratum"] == _PRIMARY),
        key=lambda r: r["id"],
    )


def _split(run: Path, reverse: bool, repeat: bool) -> tuple[Path, list[dict], list[dict]]:
    records = _panel(run)
    if reverse:
        records.reverse()
    n = len(records) - len(records) // 2 if reverse else len(records) // 2
    folder = run / "repeat" if repeat else run
    return folder / ("reverse" if reverse else "trial"), records[:n], records[n:]


def _packets(test: list[dict], library: list[dict]) -> tuple[list[dict], list[dict]]:
    excluded = {o["reference"] for r in test for o in r["observations"]}
    queries = [{k: r[k] for k in ("id", "smiles")} for r in test]
    examples = []
    for r in library:
        refs = [
            o["ref"]
            for o in r["observations"]
            if o["stratum"] == _PRIMARY and o["reference"] and o["reference"] not in excluded
        ]
        if refs:
            examples.append(dict(smiles=r["smiles"], carbon_index=r["carbon_index"], refs=refs))
    return queries, examples


def prepare(run: Path, reverse: bool = False, repeat: bool = False) -> None:
    """Split by structure hash. Suppress any library entry sharing a test citation."""
    root, test, library = _split(run, reverse, repeat)
    queries, examples = _packets(test, library)
    for arm in _ARMS:
        folder = root / arm
        folder.mkdir(parents=True, exist_ok=False)
        question = _QUESTION
        files = {"queries": queries}
        if arm != "rdkit":
            files["examples"] = examples
            question += (
                "\nYou have examples.jsonl giving comparable reported substitutions on"
                " other substrates, with zero-based carbon indices and source refs."
            )
        if arm == "quantum":
            question += (
                "\nYou may also call the xtb_poc Python API for these structures."
                " See xtb_poc/README.md only through the End of tool guide marker"
                " for instructions, or inspect the Python functions."
            )
        for name, rows in files.items():
            (folder / f"{name}.jsonl").write_text(
                "".join(json.dumps(r) + "\n" for r in rows), "utf-8"
            )
        (folder / "task.txt").write_text(question, "utf-8")
    print(len(queries), "queries,", len(examples), "non-overlapping example substrates")


def score(run: Path, reverse: bool = False, repeat: bool = False, *, save: bool = True) -> dict:
    """Check all submitted IDs, site membership and confidence before scoring."""
    root, test, library = _split(run, reverse, repeat)
    queries, examples = _packets(test, library)
    key = {r["id"]: r for r in test}
    outcomes = {}
    for arm in _ARMS:
        folder = root / arm
        if _read(folder / "queries.jsonl") != queries:
            raise ValueError(f"{arm} query set changed")
        if arm == "rdkit":
            if (folder / "examples.jsonl").exists():
                raise ValueError("Unexpected examples in the RDKit control")
        elif _read(folder / "examples.jsonl") != examples:
            raise ValueError(f"{arm} example set changed")
        rows = _read(folder / "answers.jsonl")
        if len(rows) != len(test) or {r["id"] for r in rows} != set(key):
            raise ValueError(f"{arm} answer IDs disagree with packet")
        matches = {}
        for r in rows:
            expected = key[r["id"]]
            if (
                type(r.get("carbon_index")) is not int
                or r["carbon_index"] not in {s.carbon for s in aryl_bromides(expected["smiles"])}
                or r["confidence"] not in {"low", "medium", "high"}
                or not r["reason"]
            ):
                raise ValueError(f"Bad answer for {arm}: {r['id']}")
            matches[r["id"]] = r["carbon_index"] == expected["carbon_index"]
        outcomes[arm] = matches
    result = {
        "total": len(key),
        "examples": len(examples),
        "matched": {a: sum(v.values()) for a, v in outcomes.items()},
        "by_id": outcomes,
    }
    for a, b in zip(_ARMS, _ARMS[1:]):
        result[f"{a}_to_{b}"] = {
            "gains": [i for i in key if outcomes[b][i] and not outcomes[a][i]],
            "losses": [i for i in key if outcomes[a][i] and not outcomes[b][i]],
        }
    if save:
        (root / "scores.json").write_text(json.dumps(result, indent=2), "utf-8")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=("prepare", "score"))
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--reverse", action="store_true", help="Swap the query and library halves.")
    parser.add_argument(
        "--repeat", action="store_true", help="Use a fresh set of identical packets."
    )
    args = parser.parse_args()
    if args.step == "prepare":
        prepare(args.run, args.reverse, args.repeat)
    else:
        print(score(args.run, args.reverse, args.repeat)["matched"])
