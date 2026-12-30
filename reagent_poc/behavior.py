"""Separate Roche co-use contexts from matched, within-plate peak area gaps."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from functools import cache
from pathlib import Path
from statistics import median
from types import MappingProxyType
from typing import Iterable, Mapping

from .audit import ligand_observation
from .library import ROCHE_SCOPE, ReagentLibrary, ReagentReport
from .screens import BACKGROUND_FIELDS, Context
from .source import DEFAULT_SOURCE, SOURCE_SHA256, read_source

# Keep the FG positions, all unchanged labels (including cosolvents), and the
# readout for matching. Remove only the varied field, or the whole mapped pair.
_FIELDS = ("Reaction Type", "Catalyst", "Ligand", *BACKGROUND_FIELDS)
_AXES = MappingProxyType(
    {
        "ligand": ("Ligand", "Catalyst"),
        "base": ("Base",),
        "condensation_agent": ("Coupling Reagent",),
        "additive": ("Additive",),
        "solvent": ("Solvent",),
    }
)
_CONTEXT_FIELDS = MappingProxyType(
    {
        role: tuple(k for k in _FIELDS if k not in changed and k != "output_column")
        for role, changed in _AXES.items()
    }
)


ROCHE_ROLES = tuple(_AXES)


class BehaviorSourceError(ValueError):
    """The pinned Roche snapshot is missing, unreadable or has changed."""


@dataclass(frozen=True, slots=True)
class SourceWell:
    """Original source labels and reduced LC peak area in one reported well."""

    coordinate: str
    area: float
    label: str
    catalyst: str | None


@dataclass(frozen=True, slots=True)
class MatchedExample:
    """Two reported well sets with the same background in one experiment."""

    experiment: str
    plate: int
    form: str | None
    background: tuple[tuple[str, str | None], ...]
    anchor: tuple[SourceWell, ...]
    candidate: tuple[SourceWell, ...]
    delta_area: float


@dataclass(frozen=True, slots=True)
class BehaviorEvidence:
    """Observed overlap and response proximity. Unsupported metrics stay null.

    Missing readout counts include partially unknown time or temperature labels.
    Outcome support counts only groups with two measured areas at the same
    reported readout. Examples show up to three distinct experiments.
    """

    anchor_wells: int
    candidate_wells: int
    anchor_missing_readout_wells: int
    candidate_missing_readout_wells: int
    anchor_contexts: int
    candidate_contexts: int
    shared_contexts: int
    context_similarity: float | None
    matched_groups: int
    both_zero_groups: int
    experiments: int
    plates: int
    forms: tuple[str, ...]
    plate_median_delta: float | None
    plate_median_absolute_delta: float | None
    behavior_similarity: float | None
    examples: tuple[MatchedExample, ...]
    schema_version: str = "reagent_behavior.v1"


# The first context field is the verified precursor for the ligand axis only.
_Context = tuple[str | None, ...]
_Group = tuple[str, int, str, _Context]


@dataclass(frozen=True, slots=True)
class ScreenContext:
    """Source labels for retrieval. Paired wells still require the full ordered background."""

    pair: Context
    catalyst: str
    ligand: str


@dataclass(frozen=True, slots=True)
class ContextSupport:
    """Indexed role observations before any readout or supply filter."""

    key: ScreenContext
    wells: int
    reference_wells: int


@dataclass(frozen=True, slots=True)
class _Profile:
    wells: int
    missing_readout_wells: int
    contexts: frozenset[_Context]
    groups: Mapping[_Group, tuple[SourceWell, ...]]

    @staticmethod
    def combine(forms: list[_Profile]) -> _Profile:
        """Pool disjoint source contexts without changing the paired group keys."""
        if len(forms) == 1:
            return forms[0]
        return _Profile(
            sum(p.wells for p in forms),
            sum(p.missing_readout_wells for p in forms),
            frozenset(c for p in forms for c in p.contexts),
            MappingProxyType({k: v for p in forms for k, v in p.groups.items()}),
        )


_EMPTY = _Profile(0, 0, frozenset(), MappingProxyType({}))
_Slices = Mapping[ScreenContext, Mapping[str, _Profile]]


@dataclass(frozen=True, slots=True)
class BehaviorIndex:
    """Immutable profiles for a single source, registry and review snapshot."""

    source_sha256: str
    registry_version: str
    reviews_version: str
    product_version: str
    _profiles: Mapping[tuple[str, str], _Profile] = field(repr=False)
    _precursors: Mapping[tuple[str, str], _Profile] = field(repr=False)
    _slices: Mapping[tuple[str, str | None], _Slices] = field(repr=False)

    def context_support(
        self, role: str, anchor_id: str, precursor: str | None = None
    ) -> tuple[ContextSupport, ...]:
        """Count each resolved well once at the requested role and precursor."""
        return tuple(
            ContextSupport(
                key,
                sum(p.wells for p in members.values()),
                members.get(anchor_id, _EMPTY).wells,
            )
            for key, members in self._slices.get((role, precursor), {}).items()
        )

    def restrict(
        self, role: str, precursor: str | None, keys: frozenset[ScreenContext]
    ) -> BehaviorIndex:
        """Restrict both materials, including unpaired wells, before computing scores."""
        available = self._slices.get((role, precursor), {})
        if not keys.issubset(available):
            raise ValueError("Unknown screen context for this role and precursor.")
        selected = {k: v for k, v in available.items() if k in keys}
        profiles = defaultdict(list)
        for by_id in selected.values():
            for sid, profile in by_id.items():
                profiles[sid].append(profile)
        merged = {
            (role, sid): _Profile.combine(items) for sid, items in profiles.items()
        }
        forms = (
            {(sid, precursor): p for (_, sid), p in merged.items()}
            if precursor is not None
            else {}
        )
        return BehaviorIndex(
            self.source_sha256,
            self.registry_version,
            self.reviews_version,
            self.product_version,
            MappingProxyType(merged),
            MappingProxyType(forms),
            MappingProxyType({(role, precursor): MappingProxyType(selected)}),
        )

    def compare(
        self,
        role: str,
        anchor_id: str,
        candidate_id: str,
        *,
        precursor: str | None = None,
    ) -> BehaviorEvidence:
        """Return set Jaccard for usage and plate-balanced proximity for outcomes.

        A source context omits the varied material, plate and response data.
        Outcome comparisons additionally require a shared experiment, plate and
        readout label. This selects mostly positive outcomes in Roche v2.1.
        For ligands an exact precursor restricts all counts and examples. None
        pools matched forms for discovery, without implying free ligand use.
        """
        if role not in _AXES:
            raise ValueError(f"Unknown comparison role {role!r}")
        if not anchor_id or not candidate_id or anchor_id == candidate_id:
            raise ValueError("Supply two distinct substance IDs")
        if precursor is None:
            a = self._profiles.get((role, anchor_id), _EMPTY)
            b = self._profiles.get((role, candidate_id), _EMPTY)
        else:
            if (
                role != "ligand"
                or not isinstance(precursor, str)
                or not precursor.strip()
            ):
                raise ValueError(
                    "A precursor filter requires a ligand and an exact form."
                )
            a = self._precursors.get((anchor_id, precursor), _EMPTY)
            b = self._precursors.get((candidate_id, precursor), _EMPTY)
        shared = len(a.contexts & b.contexts)
        union = len(a.contexts) + len(b.contexts) - shared
        context_score = shared / union if a.contexts and b.contexts else None

        # A replicate adds support to a median, never an extra vote for a plate.
        by_plate = defaultdict(list)
        forms = set()
        both_zero = 0
        examples = {}
        common = a.groups.keys() & b.groups.keys()

        def order(k: _Group) -> tuple[str, int, str]:
            return k[0], k[1], min(a.groups[k][0].coordinate, b.groups[k][0].coordinate)

        for key in sorted(common, key=order):
            exp, plate, readout, (form, *labels) = key
            control, test = a.groups[key], b.groups[key]
            start = median(w.area for w in control)
            end = median(w.area for w in test)
            both_zero += int(start == end == 0)
            by_plate[exp, plate].append(end - start)
            if form:
                forms.add(form)
            if len(examples) < 3 and exp not in examples:
                background = tuple(zip(_CONTEXT_FIELDS[role], labels, strict=True))
                examples[exp] = MatchedExample(
                    exp,
                    plate,
                    form,
                    background + (("output_column", readout),),
                    control,
                    test,
                    end - start,
                )

        signed = gap = None
        if by_plate:
            signed = median(median(ds) for ds in by_plate.values())
            gap = median(median(map(abs, ds)) for ds in by_plate.values())
        return BehaviorEvidence(
            anchor_wells=a.wells,
            candidate_wells=b.wells,
            anchor_missing_readout_wells=a.missing_readout_wells,
            candidate_missing_readout_wells=b.missing_readout_wells,
            anchor_contexts=len(a.contexts),
            candidate_contexts=len(b.contexts),
            shared_contexts=shared,
            context_similarity=context_score,
            matched_groups=len(common),
            both_zero_groups=both_zero,
            experiments=len({exp for exp, _ in by_plate}),
            plates=len(by_plate),
            forms=tuple(sorted(forms)),
            plate_median_delta=signed,
            plate_median_absolute_delta=gap,
            behavior_similarity=1 - gap / 100 if gap is not None else None,
            examples=tuple(examples.values()),
        )


def _target(report: ReagentReport, role: str) -> str | None:
    substance = report.substance
    if (
        report.status == "resolved"
        and substance
        and not substance.caution
        and role in substance.possible_roles
    ):
        return substance.substance_id
    return None


def _index_rows(
    library: ReagentLibrary, rows: Iterable[Mapping], *, source_sha256: str = ""
) -> BehaviorIndex:
    """Build one immutable snapshot. Unknown co-labels remain literal evidence."""

    @cache
    def resolve(label: str) -> ReagentReport:
        return library.lookup(label.strip(), scope=ROCHE_SCOPE)

    @cache
    def ligand_pair(catalyst: str, ligand: str) -> tuple[str | None, str | None]:
        complex_report, ligand_report = resolve(catalyst), resolve(ligand)
        if (
            complex_report.status != "resolved"
            or not complex_report.substance
            or complex_report.substance.caution
        ):
            return None, None
        observed = ligand_observation(complex_report, ligand_report)
        sid = observed.bound_ligand_id
        if not sid or _target(resolve(sid), "ligand") != sid:
            return None, None
        forms = {
            f.precursor
            for f in complex_report.bound_forms
            if f.substance_id == complex_report.identity.substance_id
            and f.ligand_id == sid
        }
        return (sid, forms.pop()) if len(forms) == 1 else (None, None)

    @cache
    def components(label: str | None) -> frozenset[str]:
        if not label:
            return frozenset()
        report = resolve(label)
        return frozenset(
            item.identity.substance_id
            for item in (report, *report.components)
            if item.identity.substance_id
        )

    counts = defaultdict(int)
    missing_readouts = defaultdict(int)
    contexts = defaultdict(set)
    groups = defaultdict(lambda: defaultdict(list))
    seen = set()
    for row in rows:
        exp, plate, coord = row["ELN_ID"], row["PLATENUMBER"], row["Coordinate"]
        if (
            not isinstance(exp, str)
            or not exp.strip()
            or type(plate) is not int
            or not isinstance(coord, str)
            or not coord.strip()
        ):
            continue
        if (exp, plate, coord) in seen:
            raise ValueError(f"Duplicate source well {(exp, plate, coord)}")
        seen.add((exp, plate, coord))
        if not all((row[k] or "").strip() for k in ("Reaction Type", "FG A", "FG B")):
            continue
        pair = Context.of(row["Reaction Type"], row["FG A"], row["FG B"])
        system = ScreenContext(pair, row["Catalyst"] or "", row["Ligand"] or "")
        area, output = row["AREA_TOTAL_REDUCED"], row["output_column"]
        # A null time/temperature is not evidence for the same readout. In
        # Roche v2.1 this also removes 20,779 of 20,782 reported area zeros.
        missing = (
            not isinstance(output, str)
            or not output.strip()
            or "unknown" in output.casefold()
        )
        for role, changed in _AXES.items():
            raw = row[changed[0]]
            if not raw:
                continue
            if role == "ligand":
                sid, form = ligand_pair(row["Catalyst"] or "", raw)
            else:
                sid, form = _target(resolve(raw), role), None
            if not sid:
                continue
            fields = _CONTEXT_FIELDS[role]
            # Do not count a varied reagent that is also present in another
            # position, including within a resolved list or under an alias.
            if any(
                sid in components(row[key])
                for key in fields
                if key not in ("Reaction Type", "FG A", "FG B")
            ):
                continue
            # Partition before filtering readouts. Missing values and unpaired
            # contexts must be attributed to the correct precursor as well.
            # A ligand screen varies the entire complex under an exact precursor.
            # Keeping its raw catalyst label here would separate the two materials.
            key = ScreenContext(pair, "", "") if role == "ligand" else system
            profile = (role, sid, form, key)
            context = (form, *(row[key] for key in fields))
            contexts[profile].add(context)
            counts[profile] += 1
            if missing:
                missing_readouts[profile] += 1
            elif type(area) in (float, int) and 0 <= area <= 100:
                well = SourceWell(coord, area, raw, row["Catalyst"])
                groups[profile][exp, plate, output, context].append(well)

    members = defaultdict(list)
    precursors = defaultdict(list)
    slices = defaultdict(lambda: defaultdict(dict))
    for key, wells_count in counts.items():
        role, sid, form, screen = key
        record = _Profile(
            wells_count,
            missing_readouts[key],
            frozenset(contexts[key]),
            MappingProxyType(
                {
                    group: tuple(sorted(wells, key=lambda w: w.coordinate))
                    for group, wells in groups[key].items()
                }
            ),
        )
        members[role, sid].append(record)
        slices[role, form][screen][sid] = record
        if form is not None:
            precursors[sid, form].append(record)

    return BehaviorIndex(
        source_sha256,
        library.registry_version,
        library.reviews_version,
        library.product_version,
        MappingProxyType({k: _Profile.combine(v) for k, v in members.items()}),
        MappingProxyType({k: _Profile.combine(v) for k, v in precursors.items()}),
        MappingProxyType(
            {
                k: MappingProxyType(
                    {s: MappingProxyType(by_id) for s, by_id in records.items()}
                )
                for k, records in slices.items()
            }
        ),
    )


def load_behavior(
    library: ReagentLibrary, path: Path = DEFAULT_SOURCE
) -> BehaviorIndex:
    """Verify local data once, then reuse the index for all recorded roles."""
    try:
        table = read_source(path)
    except (OSError, ValueError) as exc:
        raise BehaviorSourceError(str(exc)) from exc
    rows = (
        row
        for batch in table.to_batches(max_chunksize=4096)
        for row in batch.to_pylist()
    )
    return _index_rows(library, rows, source_sha256=SOURCE_SHA256)
