"""Resolve batches of identifiers and query exact stock evidence once per distinct form."""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Iterable

from .material_resolution import MATERIAL_KINDS, MaterialIdentity, MaterialResolver
from .stock_check import StockCheck, StockChecker, StockSources


@dataclass(frozen=True)
class MaterialRequest:
    """One source occurrence, optionally carrying additional identifiers for that same item."""

    query: str
    kind: str = "auto"
    source_identifiers: tuple[tuple[str, str], ...] = ()


@dataclass(frozen=True)
class MaterialEvidence:
    """The identity decision and the independent source checks for a single occurrence."""

    identity: MaterialIdentity
    stock: StockCheck


def _resolve_request(resolver: MaterialResolver, item: MaterialRequest) -> MaterialIdentity:
    # Unsupported source identifier types (e.g. MFCD) must not be reinterpreted as structures.
    primary = resolver.resolve(item.query, kind=item.kind) if item.kind in MATERIAL_KINDS else MaterialIdentity(
        item.query, "auto", "unresolved", warnings=("UNSUPPORTED_SOURCE_IDENTIFIER_TYPE",)
    )
    other = tuple(resolver.resolve(value, kind=kind)
                  for kind, value in dict.fromkeys(item.source_identifiers)
                  if kind in MATERIAL_KINDS and (kind, value) != (item.kind, item.query))
    if not other:
        return primary
    claims = (primary, *other)
    candidates = tuple(dict.fromkeys(c for match in claims for c in match.candidates))
    warnings = tuple(dict.fromkeys(w for match in claims for w in match.warnings))
    forms = {match.smiles for match in claims if match.smiles}
    numbers = {match.cas for match in claims if match.cas}
    ids = {match.substance_id for match in claims if match.substance_id}
    # A second exact identifier is a source claim even when the index cannot resolve it.
    # An unrecognized free-text synonym alone need not invalidate an exact match.
    require_review = any(
        m.status in {"invalid", "ambiguous"}
        or (m.kind in {"cas", "substance_id", "smiles"} and m.status != "resolved")
        for m in claims
    )
    if require_review or len(forms) > 1 or len(numbers) > 1 or len(ids) > 1:
        return MaterialIdentity(
            item.query, primary.kind, "ambiguous", candidates=candidates,
            warnings=(*warnings, "SOURCE_IDENTIFIERS_REQUIRE_REVIEW"),
        )
    # Do not silently substitute another identifier for an invalid or unknown source claim.
    return replace(primary, candidates=candidates, warnings=warnings)


def check_materials(
    sources: StockSources, requests: Iterable[MaterialRequest],
) -> tuple[MaterialEvidence, ...]:
    """Preserve order and repeats. Withhold stock lookups when identity remains uncertain."""
    resolver = MaterialResolver(sources.local)
    evidence = []
    cache: dict[MaterialRequest, MaterialEvidence] = {}
    with StockChecker(sources) as checker:
        for item in requests:
            if item not in cache:
                identity = _resolve_request(resolver, item)
                if identity.smiles:
                    stock = checker.check(identity.smiles)
                elif "ENHANCED_STEREO_NOT_INDEXED" in identity.warnings:
                    stock = checker.unchecked("enhanced_stereo_not_indexed")
                elif identity.kind == "smiles" and identity.status == "invalid":
                    stock = checker.unchecked("invalid_structure")
                else:
                    stock = checker.unchecked("identity_" + identity.status)
                cache[item] = MaterialEvidence(identity, stock)
            evidence.append(cache[item])
    return tuple(evidence)
