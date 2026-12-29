"""Identify same-reference series using the existing reaction core and anchored molecules."""

from __future__ import annotations

import argparse
import json
import sqlite3
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from pathlib import Path
from statistics import median

import orjson
import zstandard
from rdkit import Chem

from .graph import molecule, site


def _check(mol: Chem.Mol, state: dict) -> int:
    index = state["atom_index"]
    if index < 0 or index >= mol.GetNumAtoms():
        raise ValueError("Atom index")
    atom = mol.GetAtomWithIdx(index)
    if (
        atom.GetSymbol(),
        atom.GetFormalCharge(),
        atom.GetTotalNumHs(),
        atom.GetIsAromatic(),
        atom.GetDegree(),
        atom.GetIsotope(),
    ) != tuple(
        state[k]
        for k in (
            "element",
            "formal_charge",
            "total_hydrogens",
            "aromatic",
            "heavy_atom_degree",
            "isotope",
        )
    ):
        raise ValueError("Atom state")
    return index


def endpoints(rxn: str, tokens: list[str], transitions: list[dict]) -> tuple[tuple, tuple]:
    """Accept only two retained centers on separate precursors joined in the product."""
    a, _, b = rxn.split(">")
    reactants, products = a.split("."), b.split(".")
    retained = [
        (x["before_state"], x["after_state"])
        for x in transitions
        if x["before_state"] and x["after_state"]
    ]
    if (
        len(retained) != 2
        or len({x["component_index"] for x, _ in retained}) != 2
        or len({y["component_index"] for _, y in retained}) != 1
        or any(t["before_state"] is None for t in transitions)
    ):
        raise ValueError("Topology")
    product = molecule(products[retained[0][1]["component_index"]])
    anchors, atoms = [], []
    for before, after in retained:
        mol = molecule(reactants[before["component_index"]])
        if before["element"] != after["element"]:
            raise ValueError("Element")
        anchor = site(mol, _check(mol, before))
        atoms.append(_check(product, after))
        states = tuple(
            tuple(
                s[k]
                for k in (
                    "element",
                    "aromatic",
                    "hybridization",
                    "formal_charge",
                    "total_hydrogens",
                )
            )
            for s in (before, after)
        )
        anchors.append((states, anchor))
    if atoms[0] == atoms[1]:
        raise ValueError("Duplicate center")
    bond = product.GetBondBetweenAtoms(*atoms)
    if not bond or not any(
        t.startswith("formed:") and t.endswith(">" + str(bond.GetBondType())) for t in tokens
    ):
        raise ValueError("Bond")
    return tuple(sorted(anchors))


def _project(job: tuple) -> Counter:
    path, root, block, jobs = job
    db = sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)
    db.execute("PRAGMA cache_size=-64000")
    dictionary = db.execute("SELECT payload FROM compression_dictionary").fetchone()[0]
    decoder = zstandard.ZstdDecompressor(dict_data=zstandard.ZstdCompressionDict(dictionary))

    def resolve(value: dict | list) -> dict | list:
        if isinstance(value, dict) and "$reaction_object" in value:
            payload = db.execute(
                "SELECT payload FROM objects WHERE id=?", (value["$reaction_object"],)
            ).fetchone()[0]
            return orjson.loads(decoder.decompress(payload))
        return value

    stats = Counter()
    with (root / f"part{block}.jsonl").open("wb") as stream:
        for record in jobs:
            core = resolve({"$reaction_object": record["core"]})
            tokens = sorted(core["edit_tokens"])
            if (
                core["event_count"] != 1
                or sum(t.startswith("formed:") for t in tokens) != 1
                or any(not t.startswith(("formed:", "broken:", "hydrogen_change:")) for t in tokens)
            ):
                stats["other_edit"] += 1
                continue
            try:
                transitions = [resolve(x) for x in resolve(core["atom_transitions"])]
                anchors = endpoints(record["rxn"], tokens, transitions)
            except (ValueError, IndexError) as exc:
                stats[str(exc)[:40]] += 1
                continue
            stats["accepted"] += 1
            stream.write(
                orjson.dumps(
                    dict(record, anchors=anchors, edits=tokens, quality=core["quality"]["status"])
                )
                + b"\n"
            )
    return stats


def summarize(records: list[dict]) -> tuple[dict, list[dict]]:
    """One unit per fixed anchored partner, series, full recipe and edit signature."""
    groups = defaultdict(lambda: defaultdict(list))
    for r in records:
        x, y = r["anchors"]
        for (f, fixed), (v, variable) in ((x, y), (y, x)):
            key = (
                r["src"],
                r["ref"],
                r["series"],
                r["recipe"],
                tuple(r["edits"]),
                str(f),
                str(v),
                fixed["marked"],
            )
            groups[key][variable["smiles"]].append((variable["marked"], r))
    counts = Counter()
    rows, refs, series = set(), set(), set()
    examples = []
    for key, entries in groups.items():
        valid = []
        for smiles, values in entries.items():
            if len(set(m for m, r in values)) > 1:
                counts["ambiguous_variable_sites"] += 1
                continue
            data = {r["obs"]: r for _, r in values}
            ys = [r["y"] for r in data.values() if r["y"] is not None and 0 <= r["y"] <= 100]
            conflict = bool(ys) and max(ys) - min(ys) >= 20
            valid.append(
                dict(
                    smiles=smiles,
                    marked=values[0][0],
                    observations=sorted(data),
                    y=median(ys) if ys else None,
                    conflict=conflict,
                    timed=all(r["timed"] for r in data.values()),
                    quality=sorted({r["quality"] for r in data.values()}),
                )
            )
        if len(valid) < 2:
            continue
        n = len(valid)
        rows.update(obs for v in valid for obs in v["observations"])
        refs.add(key[1])
        series.add(key[2])
        counts["fixed_partner_series"] += 1
        counts["series_3plus"] += int(n >= 3)
        counts["timed"] += int(all(v["timed"] for v in valid))
        counts["pairs"] += n * (n - 1) // 2
        measured = [v for v in valid if v["y"] is not None and not v["conflict"]]
        counts["pairs_measured"] += len(measured) * (len(measured) - 1) // 2
        counts["measured_series"] += int(len(measured) >= 2)
        counts["measured_3plus"] += int(len(measured) >= 3)
        counts["timed_measured_3plus"] += int(
            len(measured) >= 3 and all(v["timed"] for v in measured)
        )
        counts["measured_swing20"] += sum(
            abs(a["y"] - b["y"]) >= 20 for a, b in combinations(measured, 2)
        )
        examples.append(
            dict(
                ref=key[1],
                series=key[2],
                recipe=key[3],
                edits=key[4],
                fixed=key[-1],
                members=sorted(valid, key=lambda x: x["smiles"]),
            )
        )
    counts.update(observations=len(rows), references=len(refs), distinct_series_ids=len(series))
    return dict(counts), examples


def run(path: Path, root: Path, workers: int = 3) -> None:
    """Read graph objects only for repeated publication and recipe strata."""
    census = sqlite3.connect(root / "census.sqlite")
    census.row_factory = sqlite3.Row
    selected = [
        dict(r)
        for r in census.execute("""
        SELECT * FROM records JOIN
        (SELECT src, ref, series, recipe FROM records GROUP BY series, recipe, src, ref
         HAVING count(distinct rxn)>1) USING (series, recipe, src, ref)
        ORDER BY core, obs""")
    ]
    print("Candidates", len(selected), flush=True)
    jobs = [(path, root, i, selected[i::workers]) for i in range(workers)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        stats = sum(pool.map(_project, jobs), Counter())
    records = []
    for _, _, i, _ in jobs:
        with (root / f"part{i}.jsonl").open("rb") as stream:
            records.extend(orjson.loads(line) for line in stream)
    report = dict(projection=stats, sources={})
    out = []
    for src in sorted({r["src"] for r in selected}):
        rr = sorted((r for r in records if r["src"] == src), key=lambda r: r["obs"])
        counts, examples = summarize(rr)
        counts["accepted"] = len(rr)
        counts["candidate_rows"] = sum(r["src"] == src for r in selected)
        report["sources"][src] = counts
        out.extend(dict(x, source=src) for x in examples)
    (root / "series.json").write_bytes(orjson.dumps(out))
    (root / "inventory.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("root", type=Path)
    run(**vars(parser.parse_args()))
