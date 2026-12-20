"""Synthetic controls for the independent observation scan and query audit."""

from contextlib import closing
import gzip
import json
from pathlib import Path
import sqlite3
from time import perf_counter
from types import SimpleNamespace
import zlib

import pytest

from precedent_poc.checks.audit import PRODUCT, REACTANT, _bonds, _compare, _count, _scan


def test_scan_observations(tmp_path: Path) -> None:
    """Keep distinct source rows, discard invalid sides and ignore unresolved edits."""
    sample = tmp_path / "source.jsonl.gz"
    mapped = "N.[OH:1]B(O)c1ccccc1>>[O:2]=C(Nc1ccccc1)c1ccccc1"
    reactions = [mapped, mapped, f"{REACTANT}.*>>{PRODUCT}", f"{REACTANT}>X>bad>>"]
    lines = []
    with closing(sqlite3.connect(":memory:")) as cache:
        cache.execute("CREATE TABLE graphs(smiles TEXT PRIMARY KEY, payload BLOB)")
        for i, smiles in enumerate(reactions):
            identifiers = [{"value": "Pd(OAc)2"}, {"value": " 14221-01-3 "}]
            row = {
                "observation_id": str(i), "reaction": {"reaction_smiles": smiles},
                "source": {"reference": "Example" if i < 2 else "example"},
                "conditions": {"components": [{"identifiers": identifiers}] if i == 2 else []},
            }
            lines.append(json.dumps(row).encode() + b"\n")
            graph = {
                "status": "resolved" if i < 2 else "ambiguous",
                "atoms": [{"element": e} for e in ("N", "C", "C", "Br")],
                "edits": [
                    {"edit_type": "formed", "atom_1": 0, "atom_2": 1},
                    {"edit_type": "formed", "atom_1": 1, "atom_2": 2},
                    {"edit_type": "broken", "atom_1": 3, "atom_2": 2},
                    {"edit_type": "hydrogen_change", "atom_1": 0, "atom_2": None},
                ],
            }
            cache.execute("INSERT OR IGNORE INTO graphs VALUES (?,?)",
                          (smiles, zlib.compress(json.dumps(graph).encode())))
        sample.write_bytes(gzip.compress(b"".join(lines)))
        hits, ref, total = _scan(sample, cache)
        with pytest.raises(ValueError, match="Incomplete graph cache"):
            _bonds(cache, "absent")
    assert total == 4 and ref == "Example"
    assert hits["all"] == {"0", "1", "2", "3"}
    assert hits["Pd(OAc)2"] == hits["14221-01-3"] == {"2"}
    assert not hits["pd(oac)2"]
    assert hits["product"] == {"0", "1", "2"}
    for key in ("reactant", "aromatic", "reference", "formed_C-N", "formed_C-C",
                "broken_C-Br", "both_C-N_C-Br"):
        assert hits[key] == {"0", "1"}


def test_audit_compares_ids_and_counts_locally() -> None:
    """Catch missing, extra and duplicate IDs even if cardinalities appear to agree."""
    a = SimpleNamespace(observation_id="a", ingredients=("x", "y"), reference="r")
    b = SimpleNamespace(observation_id="b", ingredients=("x",), reference="")
    expected = {"a", "b"}
    assert _compare([a, b], expected, perf_counter())["ok"]
    diff = _compare([a, a, b], {"a", "c"}, perf_counter())
    assert not diff["ok"] and diff["overlap"] == 1
    assert diff["extra"] == diff["missing"] == diff["duplicates"] == 1
    summary = _count([a, b, b], expected, limit=2)
    assert summary["ok"] and summary["rows"] == 2
    assert summary["ingredient_mentions"] == 3 and summary["distinct_ingredients"] == 2
    assert summary["with_reference"] == summary["distinct_references"] == 1
    assert not _count([a, a], expected, limit=2)["ok"]
