"""Independent graph scan and complete identifier parity for both retention-study queries."""

from __future__ import annotations

from collections import Counter
import json

from .. import Database
from .exhaustive import _LITERATURE, _scan
from .paired import _hash, _read
from .refine_controls import _profiles
from .retention import OUT, PANEL
from .scale import OUT as SCALE
from .scale_trials import _freeze
from .site_check import LEVELS, _questions


def scan() -> None:
    """Compare every public selection, including zeros, to one full graph traversal."""
    panel = _read(PANEL)
    config = _read(OUT / "lock.json")
    questions = _questions(panel)
    with Database(SCALE / "precedents.sqlite") as db:
        if db.metadata != config["database"]:
            raise ValueError("Database changed during the study")
        all_rows = db.reactions(source=_LITERATURE)
        if len(all_rows) != 100_000:
            raise ValueError("Incomplete source")
        summary, hits = _scan(all_rows, questions)
        print("Full scan", summary["observations"], "observations", flush=True)
        result = {}
        records = []
        for q in questions:
            key = q.key
            spec = panel["queries"][key]
            expected = spec["carbonyl"]
            source = hits[key]
            pool = db.reactions(source=_LITERATURE, formed_bond=q.bond)
            broad = pool.at_site(spec["broad"])
            ids = {r.observation_id for r in broad}
            if len(broad) != len(ids) or ids != source.keys():
                raise ValueError(f"{key} broad query disagrees with direct scan")
            accepted = set()
            counts = Counter()
            for row in broad:
                oid = row.observation_id
                levels = source[oid].direct
                contexts = []
                if expected is not None:
                    by_context = _profiles(row.graph, q)
                    if set().union(*by_context.values()) != set(levels):
                        raise ValueError("Original match did not reproduce")
                    contexts = sorted(by_context)
                    levels = tuple(
                        v for v in LEVELS if v in by_context.get(expected, set())
                    )
                if levels:
                    accepted.add(oid)
                single = row.stage_count == 1 and bool(row.reference.strip())
                counts.update(
                    broad=1,
                    controlled=int(bool(levels)),
                    single_broad=int(single),
                    single_controlled=int(single and bool(levels)),
                    detail=int("either_detail" in levels),
                    both=int("joint" in levels),
                )
                records.append(
                    dict(
                        case=key,
                        id=oid,
                        ref=row.ref,
                        broad=source[oid].direct,
                        controlled=levels,
                        contexts=contexts,
                        stages=row.stage_count,
                        has_conditions=bool(row.ingredients),
                        cited=bool(row.reference.strip()),
                    )
                )
            checked = (
                pool.at_site(spec["controlled"]) if expected is not None else broad
            )
            if (
                len(checked) != len(accepted)
                or {r.observation_id for r in checked} != accepted
            ):
                raise ValueError(f"{key} constrained query disagrees with direct scan")
            result[key] = {
                k: counts[k]
                for k in (
                    "broad",
                    "controlled",
                    "single_broad",
                    "single_controlled",
                    "detail",
                    "both",
                )
            }
            print(key, result[key], flush=True)
    records.sort(key=lambda r: (r["case"], r["id"]))
    output = OUT / "hits.jsonl"
    content = b"".join(
        (json.dumps(r, separators=(",", ":")) + "\n").encode() for r in records
    )
    if output.exists() and output.read_bytes() != content:
        raise ValueError("Evidence changed")
    if not output.exists():
        output.write_bytes(content)
    _freeze(
        OUT / "reference.json",
        dict(
            schema_version="retention_reference.v1",
            panel=_hash(PANEL),
            database=config["database"],
            hits=_hash(output),
            observations=summary["observations"],
            unresolved=summary["unresolved_observations"],
            cases=result,
            parity=True,
        ),
    )


if __name__ == "__main__":
    scan()
