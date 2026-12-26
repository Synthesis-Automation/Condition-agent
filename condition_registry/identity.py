"""Reconcile independent identity claims and reviewed, source-local shorthand."""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import asdict, dataclass
from datetime import date
from pathlib import Path
from typing import Iterable, Mapping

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


class IdentityResolver:
    """Resolve co-reported IDs independently and surface disagreement for review."""

    def __init__(
        self,
        decisions: Iterable[NameDecision] = (),
        *,
        registry: ConditionRegistry | None = None,
        source_names: Mapping[tuple[str, str], str] | None = None,
    ) -> None:
        self.registry = registry or get_registry()
        self._source_names = dict(source_names or {})
        for (scope, label), target in self._source_names.items():
            if not scope.strip() or not label.strip() or label != label.strip():
                raise ValueError("Source names need a scope and an exact trimmed label")
            _require_substance(self.registry, target)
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
        )
