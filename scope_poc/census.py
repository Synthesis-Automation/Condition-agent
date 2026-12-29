"""Read the compact catalog once. Keep references to the original graph objects."""

from __future__ import annotations

import argparse
import json
import sqlite3
from collections import Counter
from pathlib import Path

import orjson
import zstandard


def extract(path: Path, root: Path) -> None:
    """Inventory all rows before narrowing to complete recipe series with a trusted core."""
    db = sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)
    dictionary = db.execute("SELECT payload FROM compression_dictionary").fetchone()[0]
    decoder = zstandard.ZstdDecompressor(dict_data=zstandard.ZstdCompressionDict(dictionary))
    counts = Counter()
    dest = sqlite3.connect(root / "census.sqlite")
    dest.execute(
        "CREATE TABLE records (obs TEXT, rid TEXT, src TEXT, ref TEXT, "
        "series TEXT, recipe TEXT, rxn TEXT, core TEXT, y REAL, timed INT)"
    )
    with dest:
        for i, (payload,) in enumerate(db.execute("SELECT payload FROM observations"), 1):
            row = orjson.loads(decoder.decompress(payload))
            src = row["source_dataset"]
            counts[src, "total"] += 1
            if i % 200000 == 0:
                print(i, flush=True)
            series = row.get("reference_condition_series_id")
            if not series or not row.get("reference_id"):
                continue
            counts[src, "with_series"] += 1
            if row.get("condition_status") != "resolved_complete" or not row.get(
                "resolved_recipe_id"
            ):
                continue
            counts[src, "complete"] += 1
            if (
                row.get("core_eligibility") != "trusted_core"
                or row.get("chemistry_status") != "verified"
            ):
                continue
            core = row["reaction_core"]["$reaction_object"]
            timed = all(row.get(k) is not None for k in ("time_h", "temperature_c"))
            counts[src, "eligible"] += 1
            dest.execute(
                "INSERT INTO records VALUES (?,?,?,?,?,?,?,?,?,?)",
                (
                    row["observation_id"],
                    row["reaction_id"],
                    src,
                    row["reference_id"],
                    series,
                    row["resolved_recipe_id"],
                    row["reaction_smiles"],
                    core,
                    row.get("yield_pct"),
                    timed,
                ),
            )
        dest.execute("CREATE INDEX series_idx ON records (series,recipe)")
    dest.close()
    db.close()
    data = {s: {k: v for (t, k), v in counts.items() if s == t} for s, _ in counts}
    (root / "census.json").write_text(json.dumps(data, indent=2), encoding="utf-8")
    print(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("root", type=Path)
    extract(**vars(parser.parse_args()))
