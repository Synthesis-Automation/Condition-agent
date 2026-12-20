"""Compare pilot queries to a raw scan. Bond checks audit indexing of cached edits,
not the validity of the underlying atom mapping or any chemical recommendation.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from contextlib import closing
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import sqlite3
from time import perf_counter
from typing import Any
import zlib

from rdkit import Chem, rdBase

from reactive_taxonomy.chemistry.smarts_cache import compile_smarts

DATA = Path(__file__).resolve().parents[1] / "data"
REACTANT = "OB(O)c1ccccc1"
PRODUCT = "O=C(Nc1ccccc1)c1ccccc1"
INGREDIENTS = ("14221-01-3", "Pd(OAc)2", "pd(oac)2")
AROMATIC = "c1ccccc1"


def _side(value: str) -> Chem.Mol | None:
    """Parse each ordinary SMILES side as a unit, independently of the index."""
    if "|" in value:
        raise ValueError("This audit panel is limited to samples without CXSMILES")
    if not value.isascii() or not value.isprintable() or re.search(r"[\s*~]", value):
        return None
    mol = Chem.MolFromSmiles(value) if all(value.split(".")) else None
    if mol is None or mol.HasProp("_Name"):
        return None
    for atom in mol.GetAtoms():
        if not atom.GetAtomicNum():
            return None
        atom.SetAtomMapNum(0)
    return mol


def _bonds(cache: sqlite3.Connection, smiles: str) -> set[tuple[str, str, str]]:
    row = cache.execute("SELECT payload FROM graphs WHERE smiles=?", (smiles,)).fetchone()
    if row is None:
        raise ValueError("Incomplete graph cache")
    graph = json.loads(zlib.decompress(row[0]))
    if graph["status"] != "resolved":
        return set()
    atoms = graph["atoms"]
    pairs = set()
    for edit in graph["edits"]:
        if edit["edit_type"] in ("formed", "broken") and edit["atom_2"] is not None:
            a, b = sorted(atoms[edit[key]]["element"] for key in ("atom_1", "atom_2"))
            pairs.add((edit["edit_type"], a, b))
    return pairs


def _scan(sample: Path, cache: sqlite3.Connection) -> tuple[dict[str, set[str]], str, int]:
    hits: dict[str, set[str]] = defaultdict(set)
    references: dict[str, list[str]] = defaultdict(list)
    aromatic = compile_smarts(AROMATIC, validate=True)
    n = 0
    with gzip.open(sample, "rb") as source, rdBase.BlockLogs():
        for n, line in enumerate(source, 1):
            row = json.loads(line)
            oid = row["observation_id"]
            hits["all"].add(oid)
            ref = row["source"]["reference"]
            if ref:
                references[ref].append(oid)
            for component in row["conditions"]["components"]:
                for identifier in component["identifiers"]:
                    value = str(identifier.get("value") or "").strip()
                    if value in INGREDIENTS:
                        hits[value].add(oid)

            smiles = str(row["reaction"]["reaction_smiles"] or "")
            fields = re.split(r"(?<!-)>", smiles)
            if len(fields) == 3:
                for side, value, target in (
                    ("reactant", fields[0], REACTANT), ("product", fields[2], PRODUCT)
                ):
                    mol = _side(value)
                    if mol is None:
                        continue
                    if target in Chem.MolToSmiles(mol).split("."):
                        hits[side].add(oid)
                    if side == "reactant" and mol.HasSubstructMatch(aromatic):
                        hits["aromatic"].add(oid)
            edits = _bonds(cache, smiles)
            if ("formed", "C", "N") in edits:
                hits["formed_C-N"].add(oid)
            if ("formed", "C", "C") in edits:
                hits["formed_C-C"].add(oid)
            if ("broken", "Br", "C") in edits:
                hits["broken_C-Br"].add(oid)
    # Probe the most frequent nonempty exact reference, breaking ties in sample order.
    reference = max(references, key=lambda ref: len(references[ref]), default="")
    hits["reference"] = set(references[reference])
    hits["both_C-N_C-Br"] = hits["formed_C-N"] & hits["broken_C-Br"]
    return hits, reference, n


def _elapsed(start: float) -> float:
    return round(1000 * (perf_counter() - start), 3)


def _compare(result: Any, expected: set[str], start: float) -> dict[str, Any]:
    size = len(result)
    lookup_ms = _elapsed(start)
    start = perf_counter()
    ids = [row.observation_id for row in result]
    iteration_ms = _elapsed(start)
    actual = set(ids)
    return {
        "expected": len(expected), "len": size, "iterated": len(ids),
        "overlap": len(actual & expected), "missing": len(expected - actual),
        "extra": len(actual - expected), "duplicates": len(ids) - len(actual),
        "lookup_ms": lookup_ms, "iteration_ms": iteration_ms,
        "ok": actual == expected and size == len(ids) == len(actual),
    }


def _count(result: Any, expected: set[str], limit: int = 5000) -> dict[str, Any]:
    start = perf_counter()
    ingredients, references = Counter(), Counter()
    ids = []
    for obs in result[:limit]:
        ids.append(obs.observation_id)
        ingredients.update(obs.ingredients)
        if obs.reference:
            references[obs.reference] += 1
    return {
        "iteration_ms": _elapsed(start), "rows": len(ids),
        "ingredient_mentions": ingredients.total(), "distinct_ingredients": len(ingredients),
        "with_reference": references.total(), "distinct_references": len(references),
        "ordered_id_sha256": sha256("\n".join(ids).encode()).hexdigest(),
        "ok": len(ids) == len(set(ids)) == limit and set(ids) <= expected,
    }


def main() -> None:
    """Check all memberships, write only aggregate results and fail on discrepancies."""
    from .. import Database

    sample = DATA / "sample.jsonl.gz"
    manifest = json.loads((DATA / "sample_manifest.json").read_bytes())
    digest = sha256(sample.read_bytes()).hexdigest()
    if digest != manifest["sha256"]:
        raise ValueError("Sample checksum mismatch")
    start = perf_counter()
    with closing(sqlite3.connect((DATA / "graphs.sqlite").as_uri() + "?mode=ro", uri=True)) as cache:
        chemistry = dict(cache.execute("SELECT key,value FROM meta"))["chemistry"]
        hits, reference, n = _scan(sample, cache)
    if n != manifest["row_count"] or len(hits["all"]) != n or not reference:
        raise ValueError("Incomplete sample")
    report = {
        "schema_version": "precedent_audit.v1", "sample_sha256": digest, "rows": n,
        "rdkit": rdBase.rdkitVersion, "chemistry": chemistry, "scan_ms": _elapsed(start),
    }
    queries = {
        "all": {},
        "reactant": {"reactant": REACTANT}, "product": {"product": PRODUCT},
        **{v: {"ingredient": v} for v in INGREDIENTS},
        "reference": {"reference": reference},
        "formed_C-N": {"formed_bond": "C-N"}, "formed_C-C": {"formed_bond": "C-C"},
        "broken_C-Br": {"broken_bond": "C-Br"},
        "both_C-N_C-Br": {"formed_bond": "C-N", "broken_bond": "C-Br"},
        "aromatic": {"smarts": AROMATIC, "side": "reactant"},
    }
    checks = {}
    with Database() as db:
        if db.metadata["sample_sha256"] != digest or db.metadata["chemistry"] != chemistry:
            raise ValueError("Audit inputs do not match pilot snapshot")
        for key, filters in queries.items():
            query = db.substructure if key == "aromatic" else db.reactions
            len(query(**filters))  # Warm up lookup and count before timing.
            start = perf_counter()
            result = query(**filters)
            checks[key] = _compare(result, hits[key], start)
            if key == "aromatic":
                report["first_5000"] = _count(result, hits[key])
    report["checks"] = checks
    report["ok"] = (all(c["ok"] for c in checks.values()) and report["first_5000"]["ok"]
                    and len(hits["aromatic"]) > 5000)
    output = DATA / "audit.json"
    output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(output)
    if not report["ok"]:
        raise SystemExit("Audit failed. Inspect aggregate differences in audit.json.")


if __name__ == "__main__":
    main()
