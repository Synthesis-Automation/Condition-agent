"""Short display handles for the default views of recorded precedent rows."""

from __future__ import annotations

import re
from collections.abc import Sequence
from itertools import count
from typing import Any


def compact_ids(
    rows: list[dict[str, Any]], default: list[str], notes: list[str], columns: Sequence[str] | None,
) -> None:
    """Shorten only recognized corpus digests on temporary default-preview rows.

    Work on the entire selection before paging. A shared source does not imply
    a repeated observation, and separate matches must retain their own row IDs.
    """
    show_source = isinstance(columns, Sequence) and "source" in columns
    if columns is not None and not show_source:
        return
    first: dict[str, int] = {}
    has_short_id = False
    for row in rows:
        obs = row["observation_id"]
        if show_source or not obs:
            continue
        if not re.fullmatch(r"S?OBS1:[0-9a-f]{64}", obs):
            has_short_id = True
            continue
        first_id = first.setdefault(obs, row["id"])
        if first_id != row["id"]:
            row["flags"] = f"same observation as row {first_id}, {row['flags']}".rstrip(", ")
        row["observation_id"] = "…"
    if first and not has_short_id:
        default.remove("observation_id")

    labels: dict[str, str] = {}
    if show_source or "reference_id" in default:
        refs = {row["reference_id"] for row in rows}
        names = (f"S{i}" for i in count(1) if f"S{i}" not in refs)
        for row in rows:
            ref = row["reference_id"]
            if ref and ref not in labels and re.fullmatch(r"REF1:[0-9a-f]{64}", ref):
                labels[ref] = next(names)
            row["source"] = labels.get(ref, ref)
        if labels:
            if not show_source:
                default[default.index("reference_id")] = "source"
            notes.append("S# local to this selection")
    if first or labels:
        notes.append("Full IDs via .get(id) or explicit ID columns")
