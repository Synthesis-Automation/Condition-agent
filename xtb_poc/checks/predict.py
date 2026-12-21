"""Freeze guesses from substrate-only inputs. This module has no database access."""

import argparse
import hashlib
import json
import re
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict
from pathlib import Path

from xtb_poc import CalculationError, aryl_bromides, calculate, compare, picks
from xtb_poc.engine import executable
from xtb_poc.sites import PROTOCOL


def _one(row: dict, raw: Path, seed: int) -> dict:
    start = time.monotonic()
    sites = aryl_bromides(row["smiles"])
    if len(sites) != 2 or sites[0].symmetry_class == sites[1].symmetry_class:
        raise ValueError(f"Expected two distinct aryl bromides for {row['id']}")
    folder = raw / row["id"]
    try:
        calc = calculate(row["smiles"], seed=seed, save=folder)
        sites = compare(calc)
        (folder / "result.json").write_text(json.dumps(asdict(calc), allow_nan=False), "utf-8")
        status = "ok"
    except CalculationError as exc:
        status = str(exc)
    return dict(
        id=row["id"],
        sites=list(map(asdict, sites)),
        picks=picks(sites),
        status=status,
        elapsed_s=round(time.monotonic() - start, 3),
    )


def predict(inputs: Path, out: Path, jobs: int = 2, seed: int = 42) -> None:
    """Run each substrate once, keeping the raw evidence and hashes."""
    data = inputs.read_bytes()
    rows = [json.loads(line) for line in data.splitlines()]
    if (
        not rows
        or len({r["id"] for r in rows}) != len(rows)
        or any(
            set(r) != {"id", "smiles"} or not re.fullmatch(r"[a-f0-9]{16}", r["id"]) for r in rows
        )
    ):
        raise ValueError("Expected distinct substrate IDs and SMILES only.")
    tool = executable()
    raw = out / "calculations"
    raw.mkdir(parents=True, exist_ok=False)
    target = out / "predictions.jsonl"
    start = time.monotonic()
    with target.open("x", encoding="utf-8") as file, ThreadPoolExecutor(jobs) as pool:
        for i, result in enumerate(pool.map(lambda row: _one(row, raw, seed), rows), 1):
            print(json.dumps(result, allow_nan=False), file=file, flush=True)
            print(i, result["id"], result["status"], flush=True)
    manifest = dict(
        protocol=PROTOCOL,
        seed=seed,
        count=len(rows),
        input_sha256=hashlib.sha256(data).hexdigest(),
        predictions_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),
        executable_sha256=hashlib.sha256(tool.read_bytes()).hexdigest(),
        elapsed_s=round(time.monotonic() - start, 3),
    )
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2), "utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--jobs", default=2, type=int)
    parser.add_argument("--seed", default=42, type=int)
    args = parser.parse_args()
    predict(args.inputs, args.out, args.jobs, args.seed)
