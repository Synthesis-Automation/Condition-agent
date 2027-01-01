"""Preserve reported non-discrete forms independently of compound resolution."""

from __future__ import annotations

from dataclasses import dataclass, replace
from functools import lru_cache
import hashlib
import json
from pathlib import Path
from types import MappingProxyType
from typing import Mapping
from urllib.parse import urlsplit

from .api import get_registry
from .identity import IdentityClaim, MaterialIdentity
from .normalization import normalize_cas

FORM_DEFINITIONS = Path(__file__).with_name("definitions") / "material_forms.v1.json"
FORM_SCHEMA = "material_forms.v1"
_KINDS = frozenset({
    "solution", "supported_catalyst", "mixture", "polymer", "solid", "hydrate", "preparation",
})
_COMPONENTS = frozenset({"solute", "solvent", "active", "support", "constituent"})


@dataclass(frozen=True)
class FormComponent:
    """A constituent in a formulation, without inferring a separate addition."""

    kind: str
    name: str
    substance_id: str | None


@dataclass(frozen=True)
class MaterialForm:
    """Evidence about a reported material. This does not select a product or graph."""

    form_id: str
    name: str
    kind: str
    components: tuple[FormComponent, ...]
    concentration: str | None
    caution: str
    sources: tuple[str, ...]
    scope: str
    definition_version: str
    loading: str | None = None
    schema_version: str = "reported_material_form.v1"
    component_claims: tuple[IdentityClaim, ...] = ()
    conflicting_claims: tuple[IdentityClaim, ...] = ()

    def check_components(self, claims: tuple[IdentityClaim, ...]) -> MaterialForm:
        """Check co-reported IDs against the solute or prepared substance only.

        For a solution, water alone is evidence for neither solute nor product.
        For mixtures and supported catalysts, supplier codes can refer to the
        formulated material itself. Do not equate them to individual components.
        """
        if self.kind not in {"solution", "preparation"}:
            return self
        targets = {p.substance_id for p in self.components if p.kind != "solvent"}
        if not targets or None in targets:
            return self
        constituents = {p.substance_id for p in self.components}
        supported, conflicts = [], []
        for claim in claims:
            if claim.kind not in {"mfcd", "cas", "smiles", "substance_id"}:
                continue
            if claim.status != "resolved" or len(claim.candidates) != 1:
                continue
            sid = claim.candidates[0]
            if sid in targets:
                supported.append(claim)
            elif sid not in constituents:
                conflicts.append(claim)
        return replace(
            self, component_claims=tuple(supported), conflicting_claims=tuple(conflicts)
        )


@dataclass(frozen=True)
class FormIndex:
    """Exact labels, CAS search keys and whole-material IDs only."""

    version: str
    by_name: Mapping[tuple[str, str], MaterialForm]
    by_cas: Mapping[str, MaterialForm]
    by_id: Mapping[str, MaterialForm]

    def match(self, identity: MaterialIdentity, scope: str = "") -> MaterialForm | None:
        """Find form evidence without letting a component establish a whole identity."""
        if identity.status in {"conflict", "invalid_identifier"} or identity.decisions:
            return None
        if identity.substance_id:
            return self.by_id.get(identity.substance_id)
        found = set()
        for claim in identity.claims:
            if claim.kind == "name":
                label = claim.value.strip().casefold()
                match = self.by_name.get((scope, label)) or self.by_name.get(("", label))
            elif claim.kind == "cas":
                match = self.by_cas.get(claim.value.strip())
            else:
                continue
            if match:
                found.add(match)
        if len(found) != 1:
            return None
        form = next(iter(found))
        return form.check_components(identity.claims)


def _text(value: object) -> str:
    if not isinstance(value, str) or not value or value.strip() != value:
        raise ValueError("Expected non-empty trimmed material form text")
    return value


def _strings(values: object) -> tuple[str, ...]:
    if not isinstance(values, list) or not values:
        raise ValueError("Expected a non-empty list of material form values")
    result = tuple(map(_text, values))
    if len(set(result)) != len(result):
        raise ValueError("Repeated material form value")
    return result


def _component(value: dict) -> FormComponent:
    if not isinstance(value, dict) or set(value) != {"kind", "name", "substance_id"}:
        raise ValueError("Invalid material form component")
    kind = _text(value["kind"])
    sid = value["substance_id"]
    if kind not in _COMPONENTS:
        raise ValueError("Unknown material form component kind")
    if sid is not None and not get_registry().resolve_id(_text(sid)).substance:
        raise ValueError(f"Unknown component identity {sid}")
    return FormComponent(kind, _text(value["name"]), sid)


def load_material_forms(path: Path = FORM_DEFINITIONS) -> FormIndex:
    """Check all definitions and cross-references, including repeated search keys."""
    raw = path.read_bytes()
    version = "sha256:" + hashlib.sha256(raw).hexdigest()
    data = json.loads(raw)
    if (
        not isinstance(data, dict) or set(data) != {"schema_version", "forms"}
        or data["schema_version"] != FORM_SCHEMA
        or not isinstance(data["forms"], list) or not data["forms"]
    ):
        raise ValueError("Invalid material form definitions")
    names, numbers, ids = {}, {}, {}
    seen = set()
    required = {"id", "name", "kind", "components", "caution", "sources"}
    optional = {"concentration", "loading", "labels", "query_cas", "scope", "material_id"}
    for row in data["forms"]:
        if not isinstance(row, dict) or not required <= set(row) <= required | optional:
            raise ValueError("Incorrect material form fields")
        key, kind = _text(row["id"]), _text(row["kind"])
        if key in seen or kind not in _KINDS or not isinstance(row["components"], list):
            raise ValueError(f"Invalid or repeated material form {key}")
        seen.add(key)
        scope = _text(row["scope"]) if "scope" in row else ""
        urls = _strings(row["sources"])
        for url in urls:
            parsed = urlsplit(url)
            if (
                parsed.scheme != "https" or not parsed.hostname or parsed.username is not None
                or any(c.isspace() for c in url)
            ):
                raise ValueError(f"Invalid source in material form {key}")
        parts = tuple(_component(p) for p in row["components"])
        kinds = {p.kind for p in parts}
        if (
            len(set(parts)) != len(parts)
            or (kind == "preparation" and (kinds != {"constituent"} or not scope))
            or (kind == "solution" and not {"solute", "solvent"} <= kinds)
            or (kind == "supported_catalyst" and not {"active", "support"} <= kinds)
            or (kind == "mixture" and len(parts) < 2)
            or ("concentration" in row and kind != "solution")
            or ("loading" in row and kind != "supported_catalyst")
        ):
            raise ValueError(f"Invalid composition of {key}")
        form = MaterialForm(
            key, _text(row["name"]), kind, parts,
            _text(row["concentration"]) if "concentration" in row else None,
            _text(row["caution"]), urls, scope, version,
            loading=_text(row["loading"]) if "loading" in row else None,
        )
        if not {"labels", "query_cas", "material_id"}.intersection(row):
            raise ValueError(f"No key for material form {key}")
        if scope and ("material_id" in row or "query_cas" in row):
            raise ValueError("Scoped labels cannot create global CAS or material links")
        if "labels" in row:
            for label in _strings(row["labels"]):
                index = scope, label.casefold()
                if index in names:
                    raise ValueError(f"Repeated material form label {label}")
                names[index] = form
        if "query_cas" in row:
            number = _text(row["query_cas"])
            if not normalize_cas(number) or number in numbers:
                raise ValueError(f"Invalid or repeated form CAS {number}")
            numbers[number] = form
        if "material_id" in row:
            sid = _text(row["material_id"])
            record = get_registry().resolve_id(sid).substance
            if (
                not record or sid in ids or sid in {p.substance_id for p in parts}
                or ("query_cas" in row and record.cas != row["query_cas"])
            ):
                raise ValueError(f"Invalid whole-material identity {sid}")
            ids[sid] = form
    return FormIndex(version, MappingProxyType(names), MappingProxyType(numbers), MappingProxyType(ids))


@lru_cache(maxsize=1)
def get_material_forms() -> FormIndex:
    """Load the immutable packaged definition index once per process."""
    return load_material_forms()
