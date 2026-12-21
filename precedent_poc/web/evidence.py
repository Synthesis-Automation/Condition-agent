"""Carry sample-bound observations and optional agent annotations across turns."""

from __future__ import annotations

from collections.abc import Iterator, Mapping
import json
from pathlib import Path
import stat
from typing import Annotated, Any

from pydantic import BaseModel, ConfigDict, Field, model_validator

from ..database import Database, _SHORT_REF
from ..experiments import Experiments

_REF = Annotated[str, Field(pattern=f"^{_SHORT_REF.pattern}$")]
_FILE = "discoveries.jsonl"
_LIMIT = 20
_MAX_BYTES = 192_000


class _Model(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True, frozen=True)


class _Note(_Model):
    why: str = Field(min_length=1, max_length=400, pattern=r"\S")
    complements: _REF | None = None
    replaces: _REF | None = None

    @model_validator(mode="after")
    def _one_relation(self) -> _Note:
        if self.complements and self.replaces:
            raise ValueError("Choose one relationship for each explanation.")
        return self


class _Discovery(_Note):
    ref: _REF


class _ReviewedNote(_Note):
    # Only the workspace can express a preference, never a scratch file.
    preferred: bool = False


class Source(_Model):
    """One retained observation. A citation alone has no interpretation."""

    ref: _REF
    id: str = Field(min_length=1, max_length=512)
    links: list[_ReviewedNote] = Field(default_factory=list, max_length=5000)


def validate_sources(sources: list[Source]) -> None:
    """Check links without deciding which chemistry or source is better."""
    refs = {row.ref for row in sources}
    if len(refs) != len(sources) or len({row.id for row in sources}) != len(refs):
        raise ValueError("Expected distinct observations in prior evidence.")
    if sum(len(row.links) for row in sources) > 5000:
        raise ValueError("At most 5,000 evidence notes fit in a turn.")
    choices: dict[str, str] = {}
    for row in sources:
        for link in row.links:
            target = link.complements or link.replaces
            if target and (target == row.ref or target not in refs):
                raise ValueError("Link to a different retained source.")
            if link.preferred:
                if not link.replaces or link.replaces in choices:
                    raise ValueError(
                        "Choose only one replacement for an earlier source."
                    )
                choices[link.replaces] = row.ref
    # A preference can be revised, but cannot point back to itself.
    while choices:
        visited = set()
        ref = next(iter(choices))
        while ref in choices:
            visited.add(ref)
            ref = choices.pop(ref)
        if ref in visited:
            raise ValueError("Circular replacement preferences.")


def verify_sources(db: Database, sources: list[Source]) -> None:
    """Reject browser data if either identifier belongs to another snapshot."""
    for source in sources:
        try:
            row = db.get(source.ref)
        except (KeyError, ValueError):
            raise ValueError("A retained source is missing from this sample.") from None
        if row.ref != source.ref or row.observation_id != source.id:
            raise ValueError("A retained source belongs to a different sample.")


def prepare(folder: Path, sources: list[Source]) -> None:
    """Provide private input and output files owned by the web worker."""
    earlier = {
        row.ref: [note.model_dump(exclude_defaults=True) for note in row.links]
        for row in sources
    }
    (folder / "earlier.json").write_text(json.dumps(earlier), encoding="utf-8")
    # On Windows a file created by the isolated user can deny the server read
    # access. Let the sandbox append to a file created by the server instead.
    (folder / _FILE).touch(exist_ok=False)


class Evidence(Mapping[str, list[dict[str, Any]]]):
    """Iterate saved refs or inspect evidence[ref] for prior explanations."""

    def __init__(self, db: Database, folder: Path) -> None:
        self._db = db
        self._file = folder / _FILE
        self._notes = json.loads((folder / "earlier.json").read_text("utf-8"))
        self._saved, self._invalid = collect(db, folder, set(self._notes))
        for item in self._saved:
            self._remember(item)

    def __iter__(self) -> Iterator[str]:
        return iter(self._notes)

    def __len__(self) -> int:
        return len(self._notes)

    def __getitem__(self, ref: str) -> list[dict[str, Any]]:
        return [dict(note) for note in self._notes[ref]]

    def experiments(self) -> Experiments:
        """Return a fresh local experiment book. Reader notes stay in evidence[ref]."""
        book = Experiments()
        for ref in self:
            if book.local(self._db, ref) != ref:
                raise ValueError("A retained source belongs to a different sample.")
        return book

    def _remember(self, item: dict[str, str]) -> None:
        self._notes.setdefault(item["ref"], []).append(
            {k: v for k, v in item.items() if k not in {"ref", "id"}}
        )

    def keep(
        self,
        ref: str,
        why: str,
        *,
        complements: str | None = None,
        replaces: str | None = None,
    ) -> None:
        """Save a lead or relate it to an earlier ref. Replacements are proposals."""
        item = _Discovery(ref=ref, why=why, complements=complements, replaces=replaces)
        resolved = _resolve(self._db, item, self._notes)
        if resolved in self._saved:
            return
        if self._invalid or len(self._saved) >= _LIMIT:
            raise ValueError("Check saved discoveries. The limit is 20 per turn.")
        with self._file.open("a", encoding="utf-8") as handle:
            handle.write(item.model_dump_json(exclude_none=True) + "\n")
        self._saved.append(resolved)
        self._remember(resolved)


def _resolve(
    db: Database, item: _Discovery, earlier: set[str] | dict
) -> dict[str, str]:
    target = item.complements or item.replaces
    if target and (target not in earlier or item.ref == target):
        raise ValueError("Link to a different, previously retained source.")
    try:
        row = db.get(item.ref)
    except KeyError:
        raise ValueError("Unknown observation reference.") from None
    if row.ref != item.ref:
        raise ValueError("Use the observation's short ref.")
    return {"id": row.observation_id, **item.model_dump(exclude_none=True)}


def collect(
    db: Database, folder: Path, earlier: set[str]
) -> tuple[list[dict[str, str]], bool]:
    """Resolve untrusted scratch data against the server's original sample."""
    file = folder / _FILE
    try:
        info = file.lstat()
        if (
            not stat.S_ISREG(info.st_mode)
            or info.st_nlink != 1
            or info.st_size > _MAX_BYTES
            or file.resolve() != file
        ):
            return [], True
        with file.open("rb") as handle:
            data = handle.read(_MAX_BYTES + 1)
    except FileNotFoundError:
        return [], False
    except OSError:
        return [], True
    if len(data) > _MAX_BYTES:
        return [], True
    lines = data.splitlines()
    invalid = len(lines) > _LIMIT
    result = []
    known = earlier.copy()
    for line in lines[:_LIMIT]:
        try:
            item = _Discovery.model_validate_json(line)
            row = _resolve(db, item, known)
        except ValueError:
            invalid = True
            continue
        if row not in result:
            known.add(item.ref)
            result.append(row)
    return result, invalid
