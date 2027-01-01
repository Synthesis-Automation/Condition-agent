"""Reconcile independent identity claims and reviewed, source-local shorthand."""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import asdict, dataclass
from datetime import date
from functools import lru_cache
from pathlib import Path
from typing import Iterable, Mapping
from urllib.parse import urlsplit

from rdkit import Chem

from .api import get_registry
from .models import Substance
from .normalization import normalize_smiles
from .resolver import ConditionRegistry


@dataclass(frozen=True)
class NameDecision:
    """One exact literal in a versioned source, tied to the reviewed target."""

    scope: str
    label: str
    substance_id: str
    verdict: str
    evidence: str
    reviewer: str
    reviewed_on: str
    target_hash: str
    schema_version: str = "name_decision.v1"

    def __post_init__(self) -> None:
        if self.schema_version != "name_decision.v1" or self.verdict not in {
            "accept",
            "reject",
        }:
            raise ValueError("Invalid name decision schema or verdict")
        for value in asdict(self).values():
            if (
                not isinstance(value, str)
                or not value.strip()
                or value != value.strip()
            ):
                raise ValueError("Decision fields must be nonempty, trimmed strings")
        date.fromisoformat(self.reviewed_on)


def _target_hash(substance: Substance) -> str:
    identity = (
        substance.substance_id,
        substance.canonical_name,
        substance.cas,
        substance.smiles,
    )
    return hashlib.sha256(json.dumps(identity).encode()).hexdigest()


def _require_substance(registry: ConditionRegistry, identity: str) -> Substance:
    substance = registry.resolve_id(identity).substance
    if not substance:
        raise ValueError(f"Unknown registry ID {identity!r}")
    return substance


def make_name_decision(
    *,
    scope: str,
    label: str,
    substance_id: str,
    verdict: str,
    evidence: str,
    reviewer: str,
    reviewed_on: str,
    registry: ConditionRegistry | None = None,
) -> NameDecision:
    """Bind a curator's explicit decision to today's exact target definition."""
    target = _require_substance(registry or get_registry(), substance_id)
    return NameDecision(
        scope,
        label,
        substance_id,
        verdict,
        evidence,
        reviewer,
        reviewed_on,
        _target_hash(target),
    )


def read_name_decisions(path: Path) -> tuple[NameDecision, ...]:
    """Load review records without executing code or mutating the registry."""
    result = []
    for number, line in enumerate(path.read_text("utf-8-sig").splitlines(), 1):
        if not line.strip():
            continue
        try:
            record = json.loads(line)
            if not isinstance(record, dict) or "schema_version" not in record:
                raise ValueError("Missing versioned decision")
            result.append(NameDecision(**record))
        except (ValueError, TypeError) as exc:
            raise ValueError(f"{path}:{number} invalid decision: {exc}") from exc
    return tuple(result)


PAIRED_NAMES = Path(__file__).with_name("definitions") / "paired_names.v1.json"


@dataclass(frozen=True)
class PairedName:
    """Require one exact whole drawing, by default the target's primary graph."""

    scope: str
    label: str
    substance_id: str
    target_hash: str
    reason: str
    source: str
    alternate_smiles: str | None = None

    def __post_init__(self) -> None:
        if any(
            not isinstance(v, str) or not v or v != v.strip()
            for key, v in asdict(self).items()
            if key != "alternate_smiles" or v is not None
        ):
            raise ValueError("Paired name fields must be nonempty trimmed strings")
        url = urlsplit(self.source)
        if (
            url.scheme != "https" or not url.hostname or url.username is not None
            or any(c.isspace() for c in self.source)
            or not re.fullmatch(r"[a-f0-9]{64}", self.target_hash)
        ):
            raise ValueError("Invalid source or target hash for paired name")


def load_paired_names(path: Path = PAIRED_NAMES) -> tuple[PairedName, ...]:
    """Load declarative evidence. IdentityResolver validates all targets on use."""
    data = json.loads(path.read_text(encoding="utf-8"))
    if (
        not isinstance(data, dict) or set(data) != {"schema_version", "names"}
        or data["schema_version"] != "paired_names.v1"
        or not isinstance(data["names"], list) or not data["names"]
    ):
        raise ValueError("Invalid paired name definitions")
    try:
        return tuple(PairedName(**row) for row in data["names"])
    except TypeError as exc:
        raise ValueError("Invalid paired name fields") from exc


@lru_cache(maxsize=1)
def get_paired_names() -> tuple[PairedName, ...]:
    """Return the packaged rules for datasets that opt into source-specific evidence."""
    return load_paired_names()


@dataclass(frozen=True)
class IdentityClaim:
    """An independent lookup, preserving its original spelling and candidates."""

    kind: str
    value: str
    status: str
    candidates: tuple[str, ...]
    matched_as: str | None = None


@dataclass(frozen=True)
class MaterialIdentity:
    """Resolution of a single substance. Suggestions never supply the selected ID."""

    status: str
    substance_id: str | None
    claims: tuple[IdentityClaim, ...]
    candidates: tuple[str, ...] = ()
    suggestions: tuple[str, ...] = ()
    decisions: tuple[NameDecision, ...] = ()
    warnings: tuple[str, ...] = ()
    schema_version: str = "condition_identity.v1"
    paired_name: PairedName | None = None


class IdentityResolver:
    """Resolve co-reported IDs independently and surface disagreement for review."""

    def __init__(
        self,
        decisions: Iterable[NameDecision] = (),
        *,
        registry: ConditionRegistry | None = None,
        source_names: Mapping[tuple[str, str], str] | None = None,
        paired_names: Iterable[PairedName] = (),
    ) -> None:
        self.registry = registry or get_registry()
        self._source_names = dict(source_names or {})
        for (scope, label), target in self._source_names.items():
            if not scope.strip() or not label.strip() or label != label.strip():
                raise ValueError("Source names need a scope and an exact trimmed label")
            _require_substance(self.registry, target)
        self._pairs: dict[tuple[str, str], tuple[PairedName, str]] = {}
        for rule in paired_names:
            key = rule.scope, rule.label
            target = _require_substance(self.registry, rule.substance_id)
            graph = normalize_smiles(target.smiles or "")
            alternate = normalize_smiles(rule.alternate_smiles) if rule.alternate_smiles else None
            # A second depiction must already be an independently indexed,
            # unique whole-graph identifier for the same substance. Never
            # repair, strip or reassemble an incoming drawing to match it.
            if (
                key in self._source_names or key in self._pairs
                or not graph or _target_hash(target) != rule.target_hash
                or (rule.alternate_smiles and (not alternate or alternate == graph))
                or any(
                    Chem.GetFormalCharge(Chem.MolFromSmiles(drawing)) != 0
                    or self._claim("smiles", drawing).candidates != (rule.substance_id,)
                    for drawing in (graph, alternate) if drawing
                )
            ):
                raise ValueError(f"Stale, ambiguous or repeated paired name {key}")
            self._pairs[key] = rule, alternate or graph
        self._by_label: dict[tuple[str, str], list[NameDecision]] = {}
        for row in decisions:
            _require_substance(self.registry, row.substance_id)
            records = self._by_label.setdefault((row.scope, row.label), [])
            if row in records:
                continue
            if any(
                r.substance_id == row.substance_id
                or r.verdict == row.verdict == "accept"
                for r in records
            ):
                raise ValueError(f"Conflicting decisions for {row.scope} {row.label!r}")
            records.append(row)

    def _claim(self, kind: str, raw: str) -> IdentityClaim:
        if kind == "mfcd" and not re.fullmatch(
            r"MFCD[0-9]{8}", raw.strip(), re.IGNORECASE
        ):
            return IdentityClaim(kind, raw, "invalid_identifier", ())
        result = self.registry.resolve_identifier(
            raw, identifier_type="database_id" if kind == "mfcd" else kind
        )
        ids = (
            (result.substance.substance_id,) if result.substance else result.candidates
        )
        matched = result.matched_identifier
        return IdentityClaim(
            kind,
            raw,
            result.status,
            ids,
            matched.identifier_type if matched else result.match_kind,
        )

    def resolve(
        self,
        name: str = "",
        *,
        scope: str = "",
        cas: str = "",
        smiles: str = "",
        mfcd: str = "",
        substance_id: str = "",
        suggest: bool = True,
    ) -> MaterialIdentity:
        """Select a unique supported identity, retaining conflicts and unknowns."""
        inputs = (
            ("name", name),
            ("cas", cas),
            ("smiles", smiles),
            ("mfcd", mfcd),
            ("substance_id", substance_id),
        )
        claims = tuple(self._claim(k, v) for k, v in inputs if v.strip())
        if not claims:
            return MaterialIdentity("empty_query", None, ())
        key = scope, name.strip()
        # A published source definition contributes evidence alongside independent
        # identifiers. It cannot override a contradictory graph or curator veto.
        if target_id := self._source_names.get(key):
            claims += (
                IdentityClaim("source_name", name, "resolved", (target_id,), scope),
            )
        paired = None
        if smiles and (pair := self._pairs.get(key)):
            rule, expected = pair
            if normalize_smiles(smiles) == expected:
                paired = rule
                claims += (
                    IdentityClaim("source_name", name, "resolved", (rule.substance_id,), scope),
                )
        decisions = tuple(self._by_label.get(key, ()))
        rejected = set()
        stale = False
        for decision in decisions:
            target = _require_substance(self.registry, decision.substance_id)
            if _target_hash(target) != decision.target_hash:
                stale = True
            elif decision.verdict == "reject":
                rejected.add(decision.substance_id)
            else:
                claims += (
                    IdentityClaim(
                        "source_name",
                        name,
                        "resolved",
                        (decision.substance_id,),
                        decision.scope,
                    ),
                )
        pools = [set(c.candidates) for c in claims if c.candidates]
        all_ids = set.union(*pools) if pools else set()
        shared = set.intersection(*pools) if pools else set()
        warnings = []
        if stale:
            warnings.append("STALE_NAME_DECISION")
        if any(c.status == "invalid_identifier" for c in claims):
            warnings.append("INVALID_IDENTIFIER")
        if pools and not shared:
            warnings.append("CONTRADICTORY_IDENTIFIERS")
        if shared & rejected:
            warnings.append("REJECTED_MATCH")
        if len(shared) == 1:
            target = _require_substance(self.registry, next(iter(shared)))
            if cas and target.cas and target.cas != cas.strip():
                warnings.append("CAS_MISMATCH")
            if (
                smiles
                and target.smiles
                and normalize_smiles(smiles) != normalize_smiles(target.smiles)
                and not any(c.kind == "smiles" and c.candidates for c in claims)
            ):
                warnings.append("STRUCTURE_MISMATCH")
        if "INVALID_IDENTIFIER" in warnings:
            status = "invalid_identifier"
        elif warnings:
            status = "review" if warnings == ["STALE_NAME_DECISION"] else "conflict"
        elif not pools:
            status = "unresolved"
        elif len(shared) != 1 or not any(len(p) == 1 for p in pools):
            status = "ambiguous"
        elif any(
            not c.candidates
            and not (c.kind == "name" and any(x.kind == "source_name" for x in claims))
            for c in claims
        ):
            status = "review"
            warnings.append("UNCORROBORATED_IDENTIFIER")
        else:
            status = "resolved"
        suggestions = ()
        if suggest and name and status == "unresolved":
            suggestions = tuple(
                s for s in self.registry.suggest_names(name) if s not in rejected
            )
        return MaterialIdentity(
            status,
            next(iter(shared)) if status == "resolved" else None,
            claims,
            tuple(sorted(all_ids)),
            suggestions,
            decisions,
            tuple(warnings),
            paired_name=paired,
        )
