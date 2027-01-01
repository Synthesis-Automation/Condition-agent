"""Small Python surface over a read-only observation snapshot."""

from __future__ import annotations

from collections import OrderedDict
from dataclasses import dataclass
from functools import cached_property
from hashlib import sha256
from heapq import merge
import json
from pathlib import Path
import re
import sqlite3
from typing import Any, Callable, Iterator, Literal, overload
import zlib

from rdkit import Chem, rdBase
from rdkit.Chem import rdSubstructLibrary as sl

from reactive_taxonomy.chemistry.molecule_components import (
    canonical_molecule_components,
    concrete_material_side,
)
from reactive_taxonomy.chemistry.smarts_cache import compile_smarts
from reactive_taxonomy.reaction_graph import ReactionGraph, ReactionGraphEdit
from reactive_taxonomy.reaction_models import ReactionAtomReference

from .sites import _SiteQuery, _eligible_sites

SCHEMA = "precedent_poc.v1"
# Keep only compact molecule-ID lists. Broad queries still return all rows.
_SUBSTRUCTURE_CACHE_ENTRIES = 16
_SUBSTRUCTURE_ENTRY_BYTES = 256 * 1024
_DEFAULT = Path(__file__).resolve().parent / "data" / "precedents.sqlite"
_SHORT_REF = re.compile(r"r([1-9][0-9]{0,17})\.[0-9a-f]{10}")
_ELEMENTS = frozenset(Chem.GetPeriodicTable().GetElementSymbol(i) for i in range(1, 119))
_DIRECT_SITE_ROWS = 512
_DIRECT_SITE_PERCENT = 2


def components(smiles: str) -> tuple[str, ...]:
    """Get map-independent, stereo-aware identities for one complete input side."""
    if not concrete_material_side(smiles):
        return ()
    return canonical_molecule_components(smiles) or ()


def element_pair(first: str, second: str) -> str:
    """Canonicalize an unordered pair of element symbols, without inferring order."""
    if first not in _ELEMENTS or second not in _ELEMENTS:
        raise ValueError("Expected two element symbols, e.g. C-N")
    return "-".join(sorted((first, second)))


def _short(text: str, width: int) -> str:
    return text if len(text) <= width else text[:width-1] + "…"


def _display_name(kind: str, value: str) -> str:
    """Keep the supplied identifier unless the local registry resolves it cleanly."""
    from condition_registry import resolve_identifier

    match = resolve_identifier(value, identifier_type=kind)
    if match.status == "resolved" and match.substance and not match.warnings:
        return match.substance.canonical_name or value
    return value


def _labels(conditions: dict[str, Any], *, resolve: bool = False) -> tuple[list[str], set[str]]:
    """Keep every identifier searchable and one display value per identified component."""
    labels, values = [], set()
    for component in conditions["components"]:
        ids = [(x["identifier_type"], str(x["value"]).strip())
               for x in component["identifiers"] if x.get("value") and str(x["value"]).strip()]
        if not ids:
            continue
        label = next((v for k, v in ids if k == "name"), ids[0][1])
        if resolve and len(ids) == 1 and ids[0][0] in ("cas", "smiles"):
            label = _display_name(*ids[0])
        labels.append(label)
        values.update(v for _, v in ids)
    return labels, values


def _stage_count(conditions: dict[str, Any]) -> int | None:
    value = conditions.get("declared_stage_count")
    return value if type(value) is int and value > 0 else None


@dataclass(frozen=True, slots=True, repr=False)
class ConditionEvidence:
    """One source observation. Each inner tuple contains IDs for one component.

    Identifiers retain source order and may be aliases. A stage count covers the
    observation as a whole. Context is unverified source text, including any
    article title, ingredient annotations and notes. No chemical roles are inferred.
    """

    ref: str
    stages: int | None
    ids: tuple[tuple[str, ...], ...]
    citation: str
    context: str
    warnings: tuple[str, ...]

    def __repr__(self) -> str:
        groups = [" / ".join(ids) or "?" for ids in self.ids]
        fields = [self.ref, f"stages={self.stages or '?'}", " + ".join(groups) or "?",
                  self.citation or "no citation"]
        if self.warnings:
            fields.append("!" + ", ".join(self.warnings))
        return " | ".join(" ".join(field.split()) for field in fields)


@dataclass(frozen=True, repr=False)
class Observation:
    """An observation with lazy source and graph access while its database is open."""

    _db: Database
    _n: int
    observation_id: str
    source: str
    reference: str
    reaction_smiles: str
    ingredients: tuple[str, ...]
    ingestion_status: str
    missing_sides: tuple[str, ...]
    graph_status: str

    def __repr__(self) -> str:
        return f"Observation({self.observation_id!r}, {self.graph_status}, {self.source})"

    @property
    def ref(self) -> str:
        """Short citation scoped to this sample. Keep observation_id for permanent use."""
        key = f"{self._db._sample_id}\0{self._n}\0{self.observation_id}"
        return f"r{self._n}.{sha256(key.encode()).hexdigest()[:10]}"

    @property
    def raw(self) -> dict[str, Any]:
        """Fresh copy of the complete intermediate record including conditions and outcomes."""
        payload, = self._db._con.execute("SELECT payload FROM originals WHERE n=?", (self._n,)).fetchone()
        return json.loads(zlib.decompress(payload))

    @cached_property
    def ingredient_names(self) -> tuple[str, ...]:
        """Optional registry display for unambiguous single CAS or SMILES identifiers."""
        labels, _ = _labels(self.raw["conditions"], resolve=True)
        return tuple(labels)

    @cached_property
    def stage_count(self) -> int | None:
        """Return the declared count. A single stage alone does not establish a recipe."""
        return _stage_count(self.raw["conditions"])

    @cached_property
    def conditions(self) -> ConditionEvidence:
        """Print one compact record or read .context for source clues and .ids for raw IDs.

        All listed components are included, even on pooled records. Use .raw on
        this observation for identifier types, stage assignments and outcomes.
        """
        raw = self.raw
        conditions = raw["conditions"]
        fields = raw.get("raw_fields") or {}
        labels = raw["reaction"].get("source_labels") or {}
        ids = tuple(
            tuple(str(item["value"]).strip() for item in component["identifiers"]
                  if item.get("value") is not None and str(item["value"]).strip())
            for component in conditions["components"]
        )
        title = fields.get("title") or labels.get("title")
        context = [f"title={title}"] if title else []
        context.extend(f"{key}={fields[key]}" for key in (
            "catalyst_amd", "reagent_amd", "solvent_amd", "notes"
        ) if fields.get(key))
        warnings = [*(raw.get("warnings") or ()), *(conditions.get("warnings") or ())]
        if self.graph_status != "resolved":
            warnings.append(self.graph_status)
        citation = (str(fields.get("citation") or "").strip()
                    or str(labels.get("citation") or "").strip() or self.reference)
        return ConditionEvidence(
            self.ref, _stage_count(conditions), ids, citation, "\n".join(context),
            tuple(dict.fromkeys(warnings)),
        )

    @cached_property
    def graph(self) -> ReactionGraph:
        """Immutable graph, including atom correspondence, edits and warnings."""
        payload, = self._db._con.execute(
            "SELECT payload FROM graphs WHERE smiles=?", (self.reaction_smiles,)
        ).fetchone()
        return ReactionGraph.from_dict(json.loads(zlib.decompress(payload)))

    def atom(self, ref: ReactionAtomReference) -> Chem.Atom:
        """Return a fresh RDKit atom for an edit endpoint from this observation's graph."""
        graph = self.graph
        if not isinstance(ref, ReactionAtomReference) or not any(
            ref is endpoint for e in graph.edits
            for endpoint in (e.atom_1, e.atom_2, e.product_atom_1, e.product_atom_2)
        ):
            raise ValueError("Use an existing endpoint from this row's graph.edits")
        side = {"reactant": graph.reactants, "product": graph.products}.get(ref.side, ())
        component = next((c for c in side if c.component_index == ref.component_index), None)
        if component is None:
            raise ValueError("Missing graph component")
        atom = component.mol().GetAtomWithIdx(ref.atom_index)
        if atom.GetSymbol() != ref.element or atom.GetFormalCharge() != ref.formal_charge:
            raise ValueError("Graph endpoint disagrees with its component")
        return atom

    def _site_matches(self, query: _SiteQuery) -> Iterator[SiteMatch]:
        for edit, before, after in query.iter_matches(self.graph):
            yield SiteMatch(self, edit, before, after)

    def retained_bonds(self) -> Iterator[SiteMatch]:
        """Yield each resolved new intercomponent bond once in graph edit order.

        Both endpoints are retained in a product. Inspect the edit evidence and
        graph warnings before interpreting the origin of either endpoint.
        """
        for edit, before, after in _eligible_sites(self.graph):
            yield SiteMatch(self, edit, before, after)

    @property
    def reactants(self) -> tuple[Chem.Mol, ...]:
        """Fresh RDKit molecules in the graph's component and atom order."""
        return tuple(c.mol() for c in self.graph.reactants)

    @property
    def products(self) -> tuple[Chem.Mol, ...]:
        """Fresh RDKit products in graph order."""
        return tuple(c.mol() for c in self.graph.products)


@dataclass(frozen=True, repr=False)
class SiteMatch:
    """One retained bond, in reactant query order or edit order without a query.

    Both pairs refer to the same atoms before and after the edit. The original
    edit may have the opposite orientation. Pass an endpoint to observation.atom()
    to inspect its local environment. Compare positions only within one record.
    """

    observation: Observation
    edit: ReactionGraphEdit
    reactant_atoms: tuple[ReactionAtomReference, ReactionAtomReference]
    product_atoms: tuple[ReactionAtomReference, ReactionAtomReference]

    def __repr__(self) -> str:
        def positions(pair: tuple[ReactionAtomReference, ReactionAtomReference]) -> str:
            return ", ".join(f"{a.element}[{a.component_index},{a.atom_index}]" for a in pair)

        return (f"SiteMatch({self.observation.ref}, {positions(self.reactant_atoms)}"
                f" >> {positions(self.product_atoms)})")


@dataclass(frozen=True, repr=False)
class Selection:
    """Ordered local row keys. Iteration fetches compact observations in batches."""

    _db: Database
    _keys: tuple[int, ...]

    def __len__(self) -> int:
        return len(self._keys)

    def __repr__(self) -> str:
        return f"Selection({len(self)} observations)"

    def __iter__(self) -> Iterator[Observation]:
        for start in range(0, len(self), 256):
            yield from self._db._rows(self._keys[start:start+256])

    @overload
    def __getitem__(self, index: int) -> Observation: ...

    @overload
    def __getitem__(self, index: slice) -> Selection: ...

    def __getitem__(self, index: int | slice) -> Observation | Selection:
        if isinstance(index, slice):
            return Selection(self._db, self._keys[index])
        return next(self._db._rows((self._keys[index],)))

    def __and__(self, other: Selection) -> Selection:
        if not isinstance(other, Selection) or other._db is not self._db:
            raise ValueError("Selections must use the same open database")
        allowed = set(other._keys)
        return Selection(self._db, tuple(n for n in self._keys if n in allowed))

    def filter(self, predicate: Callable[[Observation], bool]) -> Selection:
        """Apply a custom Python test locally while preserving order."""
        return Selection(self._db, tuple(o._n for o in self if predicate(o)))

    def _site_candidates(self, query: _SiteQuery) -> Selection:
        # A substructure prefilter scans the whole molecule library. For a small
        # fraction of the snapshot, check edits in the selection directly.
        # This cost heuristic changes neither the site test nor the result limit.
        if (len(self) <= _DIRECT_SITE_ROWS
                or 100 * len(self) <= _DIRECT_SITE_PERCENT * int(self._db.metadata["rows"])):
            return self
        candidates = self
        # Preserve the broad-search plan, including rows with an unindexable side.
        missing = {n for n, in self._db._con.execute(
            "SELECT n FROM observations WHERE missing_sides != '[]'"
        )}
        for pattern, side in ((query.left, "reactant"), (query.right, "reactant"),
                              (query.product, "product")):
            matched = self._db.substructure(pattern.text, side=side)
            keep = missing.union(matched._keys)
            candidates = Selection(self._db, tuple(n for n in candidates._keys if n in keep))
            if len(candidates) <= _DIRECT_SITE_ROWS:
                break
        return candidates

    def at_site(self, smarts: str) -> Selection:
        """Match one observed intercomponent bond, e.g. [c:1]Cl.[NH2:2]c>>[c:1][NH:2]c.

        Each reactant motif marks one endpoint. The product marks both ends of
        that same new bond. Query maps need not match source atom-map numbers.
        Use site_matches for the endpoints or site_coverage to inspect omissions.
        """
        query = _SiteQuery.parse(smarts)
        candidates = self._site_candidates(query)
        checked: dict[str, bool] = {}

        def matches(row: Observation) -> bool:
            if row.reaction_smiles not in checked:
                checked[row.reaction_smiles] = query.matches(row.graph)
            return checked[row.reaction_smiles]

        return candidates.filter(matches)

    def site_matches(self, smarts: str) -> Iterator[SiteMatch]:
        """Iterate all matching oriented bonds in this selection, with chirality enabled.

        For example, next(hits.site_matches("[C:1]Br.[N:2]>>[C:1][N:2]"), None).
        Pair positions follow reactant query order even if the product SMARTS
        reverses it. Both orientations may match a symmetric query.
        Only resolved retained intercomponent bonds qualify. Invalid queries raise.
        """
        query = _SiteQuery.parse(smarts)
        return (
            match
            for row in self._site_candidates(query)
            for match in row._site_matches(query)
        )

    def site_coverage(self, smarts: str) -> SiteCoverage:
        """Partition the current rows, including graphs skipped by site search.

        This optional audit inspects resolved graphs even outside the SMARTS
        prefilter. Start before edit filters to include unresolved observations.
        A nonmatch is a structural result, never a failed experiment.
        """
        return self._partition_sites(self.at_site(smarts))

    def _partition_sites(self, matched: Selection) -> SiteCoverage:
        """Partition around a completed at_site search on these rows."""
        found = set(matched._keys)
        unresolved, outside, unmatched = [], [], []
        eligible: dict[str, bool] = {}
        for row in self:
            if row._n in found:
                continue
            if row.graph_status != "resolved":
                unresolved.append(row._n)
                continue
            key = row.reaction_smiles
            if key not in eligible:
                eligible[key] = next(_eligible_sites(row.graph), None) is not None
            (unmatched if eligible[key] else outside).append(row._n)
        return SiteCoverage(
            matched=matched,
            unmatched=Selection(self._db, tuple(unmatched)),
            unresolved=Selection(self._db, tuple(unresolved)),
            out_of_scope=Selection(self._db, tuple(outside)),
        )

    def preview(self, limit: int = 5, *, compact: bool = False) -> list[dict[str, str | int | None]]:
        """Show up to 20 rows with full IDs or sample-scoped refs for db.get()."""
        if not 0 <= limit <= 20:
            raise ValueError("Preview limit must be 0–20. Iterate or slice for larger analyses.")
        return [
            {**({"ref": o.ref} if compact else {"id": o.observation_id}),
             "graph": o.graph_status, "stages": o.stage_count,
             "ingredients": _short(" | ".join(o.ingredients), 92),
             "reference": _short(o.reference, 64)}
            for o in self[:limit]
        ]


@dataclass(frozen=True)
class SiteCoverage:
    """Disjoint selections in input order. Each observation counts at most once.

    Matched and unmatched rows have a retained bond between distinct inputs.
    Out-of-scope rows are resolved but lack such a bond. Unresolved graphs
    retain their original warnings and source records for independent review.
    """

    matched: Selection
    unmatched: Selection
    unresolved: Selection
    out_of_scope: Selection

    @property
    def total(self) -> int:
        """Number of observations presented to this site query."""
        return len(self.matched) + len(self.unmatched) + len(self.unresolved) + len(self.out_of_scope)


class Database:
    """Read-only access to the frozen pilot. Open only locally built RDKit indexes."""

    def __init__(self, path: Path = _DEFAULT) -> None:
        from .graphs import chemistry_key

        self._library: sl.SubstructLibrary | None = None
        self._molecule_ids: OrderedDict[str, str] = OrderedDict()
        self._con = sqlite3.connect(Path(path).resolve().as_uri() + "?mode=ro", uri=True)
        try:
            self._con.execute("PRAGMA query_only=ON")
            self.metadata = dict(self._con.execute("SELECT key,value FROM metadata"))
            self._sample_id = self.metadata["sample_sha256"]
            if (self.metadata.get("schema") != SCHEMA or self.metadata.get("rdkit") != rdBase.rdkitVersion
                    or self.metadata.get("chemistry") != chemistry_key()):
                raise ValueError("Incompatible pilot snapshot. Rebuild with the current chemistry.")
        except Exception:
            self.close()
            raise

    def __enter__(self) -> Database:
        return self

    def __exit__(self, *exc: object) -> None:
        self.close()

    def close(self) -> None:
        """Release the SQLite handle and any loaded substructure library."""
        self._molecule_ids.clear()
        self._library = None
        self._con.close()

    def _count_observations(self, *, source: str | None = None) -> int:
        """Check the stored rows without materializing a selection or trusting metadata."""
        if source is None:
            return self._con.execute("SELECT COUNT(*) FROM observations").fetchone()[0]
        return self._con.execute(
            "SELECT COUNT(*) FROM observations WHERE source=?", (source,)
        ).fetchone()[0]

    def _rows(self, keys: tuple[int, ...]) -> Iterator[Observation]:
        sql = """SELECT o.n, o.observation_id, o.source, o.reference, o.smiles, o.ingredients,
                        o.ingestion_status, o.missing_sides, g.status
                 FROM json_each(?) j JOIN observations o ON o.n=j.value
                 JOIN graphs g ON o.smiles=g.smiles ORDER BY j.key"""
        for n, oid, source, ref, smiles, labels, status, missing, graph in self._con.execute(
            sql, (json.dumps(keys),)
        ):
            yield Observation(self, n, oid, source, ref, smiles, tuple(json.loads(labels)),
                              status, tuple(json.loads(missing)), graph)

    def get(self, observation_id: str) -> Observation:
        """Fetch by full ID or verified short ref. Reject ambiguous lookups."""
        row = self._con.execute("SELECT n FROM observations WHERE observation_id=?", (observation_id,)).fetchone()
        if match := _SHORT_REF.fullmatch(observation_id):
            candidate = next(self._rows((int(match[1]),)), None)
            if candidate is not None and candidate.ref == observation_id:
                if row and row[0] != candidate._n:
                    raise ValueError("Ambiguous citation: short reference overlaps another source ID")
                return candidate
        if row is None:
            raise KeyError(observation_id)
        return next(self._rows(row))

    def ingredient_examples(
        self, values: tuple[str, ...], *, source: str, reactant: str = "", limit: int = 100,
    ) -> Selection:
        """Return bounded literal hits for subsequent typed component verification.

        The exact substrate index is the smaller starting point for specific
        lookups. Otherwise merge ordered ingredient indexes without loading
        every use of a common solvent. Each observation occurs at most once.
        """
        if type(limit) is not int or limit < 1:
            raise ValueError("Choose a positive example limit")
        labels = sorted({v.strip() for v in values if v.strip()})
        if not labels:
            return Selection(self, ())
        if reactant:
            parts = components(reactant)
            if len(parts) != 1:
                raise ValueError("Provide one concrete reactant SMILES")
            sql = """SELECT c.n FROM components c JOIN observations o ON o.n=c.n
                     WHERE o.source=? AND c.side='reactant' AND c.id=(SELECT id FROM molecules WHERE smiles=?)
                     AND EXISTS (SELECT 1 FROM json_each(?) j JOIN identifiers i
                                 ON i.value=j.value AND i.n=c.n)
                     ORDER BY c.n LIMIT ?"""
            rows = self._con.execute(sql, (source, parts[0], json.dumps(labels), limit))
            return Selection(self, tuple(n for n, in rows))
        sql = """SELECT i.n FROM identifiers i CROSS JOIN observations o ON o.n=i.n
                 WHERE i.value=? AND o.source=? ORDER BY i.n LIMIT ?"""
        streams = (self._con.execute(sql, (value, source, limit)) for value in labels)
        keys = {}
        for n, in merge(*streams):
            keys[n] = None
            if len(keys) == limit:
                break
        return Selection(self, tuple(keys))

    def reactions(
        self, *, reactant: str | None = None, product: str | None = None,
        formed_bond: str | None = None, broken_bond: str | None = None,
        ingredient: str | None = None, reference: str | None = None, source: str | None = None,
    ) -> Selection:
        """Intersect exact component, observed edit and literal evidence filters."""
        clauses, params = [], []
        for field, value in (("source", source), ("reference", reference)):
            if value is not None:
                clauses.append(f"{field}=?")
                params.append(value)
        if ingredient is not None:
            if not ingredient.strip():
                raise ValueError("Expected a recorded identifier")
            clauses.append("n IN (SELECT n FROM identifiers WHERE value=?)")
            params.append(ingredient.strip())
        for side, value in (("reactant", reactant), ("product", product)):
            if value is not None:
                parts = components(value)
                if len(parts) != 1:
                    raise ValueError("Provide one concrete component as SMILES")
                clauses.append("n IN (SELECT n FROM components WHERE side=? AND id="
                               "(SELECT id FROM molecules WHERE smiles=?))")
                params.extend((side, parts[0]))
        for kind, value in (("formed", formed_bond), ("broken", broken_bond)):
            if value is not None:
                first, _, second = value.partition("-")
                clauses.append("smiles IN (SELECT smiles FROM bonds WHERE kind=? AND pair=?)")
                params.extend((kind, element_pair(first, second)))
        where = " WHERE " + " AND ".join(clauses) if clauses else ""
        rows = self._con.execute("SELECT n FROM observations" + where + " ORDER BY n", params)
        return Selection(self, tuple(n for n, in rows))

    def _matching_molecules(self, smarts: str) -> str:
        """Search the common molecule library once per cached SMARTS, before side filtering."""
        if smarts in self._molecule_ids:
            self._molecule_ids.move_to_end(smarts)
            return self._molecule_ids[smarts]
        pattern = compile_smarts(smarts, validate=True)
        if pattern is None or not pattern.GetNumAtoms():
            raise ValueError("Expected nonempty SMARTS")
        if self._library is None:
            payload, = self._con.execute("SELECT payload FROM library").fetchone()
            self._library = sl.SubstructLibrary(payload)
        if not len(self._library):
            return "[]"
        ids = self._library.GetMatches(pattern, useChirality=True, numThreads=1,
                                       maxResults=len(self._library))
        encoded = json.dumps(list(ids), separators=(",", ":"))
        if len(encoded) + len(smarts.encode("utf-8")) <= _SUBSTRUCTURE_ENTRY_BYTES:
            self._molecule_ids[smarts] = encoded
            if len(self._molecule_ids) > _SUBSTRUCTURE_CACHE_ENTRIES:
                self._molecule_ids.popitem(last=False)
        return encoded

    def substructure(self, smarts: str, *, side: Literal["reactant", "product"]) -> Selection:
        """Match one component with chirality. Reuse compact matches on this open snapshot."""
        if side not in ("reactant", "product"):
            raise ValueError("Expected 'reactant' or 'product'")
        ids = self._matching_molecules(smarts)
        rows = self._con.execute(
            """SELECT DISTINCT n FROM components WHERE side=?
               AND id IN (SELECT value FROM json_each(?)) ORDER BY n""",
            (side, ids),
        )
        return Selection(self, tuple(n for n, in rows))
