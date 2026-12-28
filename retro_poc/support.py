"""Read the full-scale template build's evidence links and source observations."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Collection, Iterator
from contextlib import closing
from dataclasses import dataclass
from pathlib import Path
import sqlite3
from typing import Any, Literal

from condition_recommender.processed_catalog import ProcessedCatalog
from condition_recommender.processed_release import (
    DEFAULT_PROCESSED_ROOT,
    resolve_processed_release,
)


@dataclass(frozen=True)
class SupportLink:
    """One build link. The reference key falls back to the observation key.

    The build uses the reaction ID as observation key, or mapped reaction
    SMILES when that ID is absent. Only exact catalog ID matches are resolved.
    """

    template_id: str
    reaction_id: str
    reference_key: str


@dataclass(frozen=True)
class SupportRecord(SupportLink):
    """A source observation or an explicit reason the link was unresolved."""

    status: Literal["resolved", "missing", "ambiguous", "reference_mismatch"]
    observation_ids: tuple[str, ...]
    reference_id: str | None = None
    source_dataset: str | None = None
    reaction_smiles: str | None = None
    citation: str | None = None
    outcomes: tuple[dict[str, Any], ...] = ()
    source_transfer_blocked: bool | None = None

    @property
    def observation_id(self) -> str | None:
        """Return the catalog key for exact observation or procedure lookups."""
        return self.observation_ids[0] if self.status == "resolved" else None


class TemplateSupport:
    """Inspect an active or pinned processed release without writing to it.

    The support database is an extra build output beside the operator library.
    A release containing just the manifest's artifacts may lack this file.
    Pass support_db for a training subset built from the same release. The
    override replaces the entire set of links, keeping the catalog pinned.
    """

    def __init__(
        self, release: Path = DEFAULT_PROCESSED_ROOT, *, support_db: Path | None = None,
    ) -> None:
        pinned = resolve_processed_release(release)
        self.path = (
            Path(support_db).resolve() if support_db is not None
            else pinned.artifact("retro_library").with_name("support.sqlite3")
        )
        if not self.path.is_file():
            raise FileNotFoundError(
                f"Missing template support database at {self.path}. Restore "
                "support.sqlite3 from the matching operator build."
            )
        self.catalog = ProcessedCatalog(pinned.artifact("evidence_catalog"))

    def links(self, template_id: str) -> tuple[SupportLink, ...]:
        """Return all deduplicated build links, ordered by observation key."""
        with closing(sqlite3.connect(self.path.as_uri() + "?mode=ro", uri=True)) as db:
            rows = db.execute(
                "SELECT observation_key, reference_key FROM template_support "
                "WHERE template_id = ? ORDER BY observation_key",
                (template_id,),
            )
            return tuple(SupportLink(template_id, key, ref) for key, ref in rows)

    def records(
        self, template_id: str, *, reaction_ids: Collection[str] | None = None,
    ) -> Iterator[SupportRecord]:
        """Hydrate each link once, keeping unknown outcomes and raw assay types.

        A resolved link documents participation in template extraction. Check
        the source experiment and its outcome before using it as evidence of
        product formation. Use catalog.observation for full experimental fields.
        """
        links = self.links(template_id)
        if reaction_ids is not None:
            ids_to_read = frozenset(reaction_ids)
            links = tuple(link for link in links if link.reaction_id in ids_to_read)
        yield from self._records(links)

    def observations(self) -> Iterator[SupportRecord]:
        """Resolve each training observation once, using its first template ID."""
        with closing(sqlite3.connect(self.path.as_uri() + "?mode=ro", uri=True)) as db:
            rows = db.execute(
                "SELECT MIN(template_id), observation_key, reference_key FROM template_support "
                "GROUP BY observation_key, reference_key ORDER BY observation_key"
            )
            while batch := rows.fetchmany(128):
                yield from self._records(tuple(SupportLink(*row) for row in batch))

    def _records(self, links: tuple[SupportLink, ...]) -> Iterator[SupportRecord]:
        uri = self.catalog.path.as_uri() + "?mode=ro&immutable=1"
        with closing(sqlite3.connect(uri, uri=True)) as db:
            batch_size = 128
            for start in range(0, len(links), batch_size):
                batch = links[start:start + batch_size]
                placeholders = ",".join("?" for _ in batch)
                rows = db.execute(
                    "SELECT reaction_id, id FROM observations "
                    f"WHERE reaction_id IN ({placeholders}) ORDER BY reaction_id, id",
                    tuple(link.reaction_id for link in batch),
                )
                matches: dict[str, list[str]] = defaultdict(list)
                for reaction_id, oid in rows:
                    matches[reaction_id].append(oid)
                references = self.catalog.references(
                    link.reference_key for link in batch
                    if link.reference_key != link.reaction_id
                )
                for link in batch:
                    ids = tuple(matches[link.reaction_id])
                    ref = references.get(link.reference_key, {})
                    yield self._resolve(link, ids, ref)

    def _resolve(
        self, link: SupportLink, ids: tuple[str, ...], ref: dict[str, Any],
    ) -> SupportRecord:
        keys = (link.template_id, link.reaction_id, link.reference_key)
        if len(ids) != 1:
            return SupportRecord(*keys, "ambiguous" if ids else "missing", ids)
        row = self.catalog.assay_record(ids[0])
        if row["observation_id"] != ids[0] or row["reaction_id"] != link.reaction_id:
            raise ValueError(f"Inconsistent catalog observation identity for {ids[0]}")
        if (row["reference_id"] or link.reaction_id) != link.reference_key:
            return SupportRecord(*keys, "reference_mismatch", ids)
        source = row["source"]
        original = source["raw_fields"]["source_observation"]
        return SupportRecord(
            *keys, "resolved", ids,
            reference_id=row["reference_id"] or None,
            source_dataset=row["source_dataset"],
            reaction_smiles=row["reaction_smiles"],
            citation=ref.get("raw_reference") or ref.get("doi") or ref.get("patent_number"),
            outcomes=tuple(original.get("outcomes") or ()),
            source_transfer_blocked=source["source_transfer_blocked"],
        )
