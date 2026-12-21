"""Retain individual observations separately from a reader's tentative groups.

One public report describes one experiment as read. Its reference identifies
that report. Chemical equivalence and independent replication require review.
Local references remain bound to one read-only observation snapshot.
"""

from __future__ import annotations

from collections.abc import Iterator, Mapping
from dataclasses import dataclass
from hashlib import sha256
from itertools import islice
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any

from reactive_taxonomy.reaction_graph import ReactionGraph

from .database import Database, _labels, _short

_SCHEMA = "precedent_poc.experiments.v1"


def _encode(data: object) -> str:
    return json.dumps(
        data, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False
    )


@dataclass(frozen=True, slots=True, repr=False)
class Experiment:
    """A detached observation or public transcription. Blank fields are unknown.

    For local rows, conditions is a display of the original labels. Inspect
    raw["conditions"] for all identifiers, amounts, roles and stage information.
    Graph and atom correspondence are only available for local observations.
    """

    ref: str
    source: str
    locator: str
    evidence: str
    conditions: str
    reaction: str
    center: str
    uncertainty: str
    _raw: str
    observation_id: str | None = None
    sample_sha256: str | None = None
    stage_count: int | None = None
    graph: ReactionGraph | None = None

    def __repr__(self) -> str:
        return f"Experiment({self.ref!r}, {_short(self.conditions or self.evidence, 72)!r})"

    @property
    def raw(self) -> dict[str, Any]:
        """Return a fresh copy of the complete intermediate row or original report."""
        return json.loads(self._raw)

    def _entry(self) -> dict[str, Any]:
        if self.graph is None:
            return {"ref": self.ref, "report": self.raw}
        # Keep corpus rows in the local database. Detect changed raw or graph data
        # even if a rebuilt index still names the same source sample.
        payload = _encode([self.raw, self.graph.to_dict()])
        return {
            "ref": self.ref,
            "sample_sha256": self.sample_sha256,
            "observation_id": self.observation_id,
            "sha256": sha256(payload.encode()).hexdigest(),
        }


class Experiments(Mapping[str, Experiment]):
    """An ordered book of immutable evidence. Use book[ref] for full detail."""

    def __init__(self) -> None:
        self._items: dict[str, Experiment] = {}
        self._groups: dict[str, tuple[str, ...]] = {}
        self._sample: str | None = None

    def __getitem__(self, ref: str) -> Experiment:
        return self._items[ref]

    def __iter__(self) -> Iterator[str]:
        return iter(self._items)

    def __len__(self) -> int:
        return len(self._items)

    def _keep(self, item: Experiment) -> str:
        if self._items.setdefault(item.ref, item) != item:
            raise ValueError(f"Different evidence under the same reference: {item.ref}")
        return item.ref

    def local(self, db: Database, ref: str) -> str:
        """Keep a database row by verified short ref or full ID. Return its short ref."""
        sample = db.metadata["sample_sha256"]
        if self._sample is not None and sample != self._sample:
            raise ValueError("Use one local sample per book.")
        row = db.get(ref)
        raw = row.raw
        conditions = raw["conditions"]
        if (
            raw["observation_id"] != row.observation_id
            or (raw["source"]["reference"] or "") != row.reference
            or str(raw["reaction"]["reaction_smiles"] or "") != row.reaction_smiles
            or tuple(_labels(conditions)[0]) != row.ingredients
        ):
            raise ValueError("Indexed observation and original record disagree.")
        graph = row.graph
        center = ", ".join(
            edit.edit_type
            + " "
            + edit.atom_1.element
            + ("-" + edit.atom_2.element if edit.atom_2 else "")
            for edit in graph.edits
        )
        warnings = [
            *raw.get("warnings", []),
            *conditions.get("warnings", []),
            *graph.warnings,
        ]
        procedure = conditions.get("procedure_text") or raw.get("raw_fields", {}).get(
            "experimental_procedure"
        )
        item = Experiment(
            ref=row.ref,
            source=row.reference,
            locator=raw["source"].get("source_record_id") or "",
            evidence=procedure or "",
            conditions=" | ".join(row.ingredients),
            reaction=row.reaction_smiles,
            center=center,
            uncertainty=", ".join(dict.fromkeys(warnings)),
            _raw=_encode(raw),
            observation_id=row.observation_id,
            sample_sha256=sample,
            stage_count=row.stage_count,
            graph=graph,
        )
        self._sample = sample
        return self._keep(item)

    def report(
        self,
        *,
        source: str,
        locator: str,
        evidence: str,
        conditions: str = "",
        reaction: str = "",
        center: str = "",
        uncertainty: str = "",
    ) -> str:
        """Record one cited experiment as read, without inferred or proposed details.

        Pass locator="" if unavailable. Only identical transcriptions share a ref.
        """
        fields = dict(
            source=source,
            locator=locator,
            evidence=evidence,
            conditions=conditions,
            reaction=reaction,
            center=center,
            uncertainty=uncertainty,
        )
        if not all(isinstance(value, str) for value in fields.values()):
            raise TypeError("Report fields must be strings.")
        if not source.strip() or not evidence.strip():
            raise ValueError("A report needs a source and evidence.")
        raw = _encode(fields)
        ref = "p" + sha256(raw.encode()).hexdigest()[:16]
        return self._keep(Experiment(ref=ref, _raw=raw, **fields))

    def preview(self, limit: int = 5) -> list[dict[str, str | int | None]]:
        """Show compact conditions with registry display names for unambiguous IDs.

        Resolution only applies to the displayed local rows. The original labels
        remain available in book[ref].conditions, even after saving and reopening.
        """
        if not 0 <= limit <= 20:
            raise ValueError("Preview limit must be 0–20. Iterate for larger analyses.")
        rows = []
        for item in islice(self.values(), limit):
            display = item.conditions
            if item.graph is not None:
                names, _ = _labels(item.raw["conditions"], resolve=True)
                display = " | ".join(names)
            row: dict[str, str | int | None] = {
                "ref": item.ref,
                "locator": _short(item.locator, 48),
                "conditions": _short(display, 92) or None,
            }
            if item.center:
                row["center"] = _short(item.center, 72)
            if item.graph is None:
                row["evidence"] = _short(item.evidence, 92)
            else:
                row["graph"] = item.graph.status
                row["stages"] = item.stage_count
            if item.uncertainty:
                row["caution"] = _short(item.uncertainty, 64)
            rows.append(row)
        return rows

    def assign(self, label: str, *refs: str) -> None:
        """Add refs to a tentative group. A report may inform multiple groups."""
        if not isinstance(label, str) or not label.strip() or not refs:
            raise ValueError("Provide a group label and at least one reference.")
        for ref in refs:
            if ref not in self:
                raise KeyError(ref)
        self._groups[label] = tuple(
            dict.fromkeys((*self._groups.get(label, ()), *refs))
        )

    @property
    def groups(self) -> dict[str, tuple[str, ...]]:
        """Return a snapshot of group memberships, with no transfer of evidence."""
        return self._groups.copy()

    def save(self, path: str | Path) -> None:
        """Save reports, checked local pointers and groups as a single JSON file."""
        target = Path(path)
        data = {
            "schema": _SCHEMA,
            "entries": [x._entry() for x in self.values()],
            "groups": self._groups,
        }
        with TemporaryDirectory(dir=target.parent) as folder:
            temp = Path(folder) / "book.json"
            temp.write_text(
                json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8"
            )
            temp.replace(target)

    @classmethod
    def load(cls, path: str | Path, db: Database | None = None) -> Experiments:
        """Reopen a book. Local observations require the original, compatible database."""
        data = json.loads(Path(path).read_bytes())
        if not isinstance(data, dict) or data.get("schema") != _SCHEMA:
            raise ValueError("Incompatible experiment book.")
        book = cls()
        for entry in data["entries"]:
            if entry["ref"] in book:
                raise ValueError("Duplicate reference in experiment book.")
            if "report" in entry:
                ref = book.report(**entry["report"])
            else:
                if db is None or entry["sample_sha256"] != db.metadata["sample_sha256"]:
                    raise ValueError(
                        "Open the original sample to reload local evidence."
                    )
                ref = book.local(db, entry["ref"])
            if book[ref]._entry() != entry:
                raise ValueError("Stored reference and evidence disagree.")
        for label, refs in data["groups"].items():
            book.assign(label, *refs)
        return book
