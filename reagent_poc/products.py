"""Dated commercial listings, with separate chemical and formulation evidence."""

from __future__ import annotations

import json
from dataclasses import dataclass, fields
from datetime import date
from pathlib import Path
from urllib.parse import urlsplit

from condition_registry import get_registry
from condition_registry.normalization import normalize_cas

PRODUCTS_PATH = Path(__file__).with_name("products.v1.json")
PRODUCT_VERSION = "products.1"
FORMS = (
    "substance",
    "complex",
    "capsule",
    "hydrate",
    "solution",
    "supported",
    "premix",
    "kit",
)


@dataclass(frozen=True)
class Product:
    """A supplier listing. A linked ID for a solution identifies its solute only."""

    supplier: str
    code: str
    name: str
    form: str
    details: str
    url: str
    as_of: str
    cas: str | None = None
    ligand: str | None = None
    precursor: str | None = None
    components: tuple[str, ...] = ()
    aliases: tuple[str, ...] = ()
    active: str | None = None
    conflict: str | None = None
    conflict_url: str | None = None

    def __post_init__(self) -> None:
        for field in fields(self):
            value = getattr(self, field.name)
            if field.name in ("components", "aliases"):
                if not isinstance(value, tuple) or not all(
                    isinstance(item, str) and item.strip() for item in value
                ):
                    raise ValueError("Expected component names")
            elif value is None and field.default is None:
                continue
            elif (
                not isinstance(value, str)
                or not value.strip()
                or value != value.strip()
            ):
                raise ValueError(f"Bad product field {field.name}")
        if self.form not in FORMS:
            raise ValueError(f"Unsupported material form {self.form!r}")
        if self.cas and not normalize_cas(self.cas):
            raise ValueError(f"Invalid CAS for {self.code}")
        if not self.cas and self.form not in ("supported", "premix", "kit"):
            raise ValueError(f"Missing material CAS for {self.code}")
        if bool(self.ligand) != bool(self.precursor):
            raise ValueError("A bound ligand requires its precursor form")
        if self.ligand and self.form != "complex":
            raise ValueError("Only complexes can declare a bound ligand")
        if self.form in ("solution", "capsule"):
            if not self.active or self.active not in self.components:
                raise ValueError("Specify the active ingredient among the components")
        elif self.active:
            raise ValueError("Unexpected active ingredient")
        if bool(self.conflict) != bool(self.conflict_url):
            raise ValueError("A conflict needs both an explanation and a source")
        for url in (self.url, self.conflict_url):
            if url and (urlsplit(url).scheme != "https" or not urlsplit(url).hostname):
                raise ValueError(f"Expected an HTTPS source for {self.code}")
        date.fromisoformat(self.as_of)


@dataclass(frozen=True)
class Listing:
    """One product and the extent to which its registry link is supported."""

    product: Product
    status: str
    substance_id: str | None
    candidates: tuple[str, ...] = ()


def link_product(product: Product) -> Listing:
    """Reconcile the product name, active component and CAS against one registry."""
    registry = get_registry()
    name = registry.resolve_identifier(product.name, identifier_type="name")
    named = (name.substance.substance_id,) if name.substance else name.candidates
    by_cas = registry.resolve_identifier(product.cas or "", identifier_type="cas")
    target = by_cas.substance.substance_id if by_cas.substance else None
    ids = tuple(sorted(set(named + by_cas.candidates + ((target,) if target else ()))))
    if product.conflict or (named and target and target not in named):
        return Listing(product, "conflict", None, ids)
    if product.form in ("kit", "premix", "supported"):
        return Listing(product, "composition_only", None, ids)
    if target is None:
        return Listing(product, "unlinked", None, ids)
    if product.active:
        active = registry.resolve_identifier(product.active, identifier_type="name")
        if not active.substance:
            return Listing(product, "unlinked", None, ids)
        if active.substance.substance_id != target:
            ids = tuple(sorted(set(ids) | {active.substance.substance_id}))
            return Listing(product, "conflict", None, ids)
        return Listing(product, "active_ingredient", target, ids)
    if not named:
        return Listing(product, "cas_only", None, ids)
    return Listing(product, "linked", target, ids)


def load_products(path: Path = PRODUCTS_PATH) -> tuple[Listing, ...]:
    """Validate a versioned offline snapshot and reconcile its identifiers."""
    data = json.loads(path.read_text("utf-8-sig"))
    if not isinstance(data, dict) or data.get("version") != PRODUCT_VERSION:
        raise ValueError("Unsupported product catalog")
    if not isinstance(data.get("products"), list) or not data["products"]:
        raise ValueError("Expected a nonempty product list")
    keys = set()
    entries = []
    for number, item in enumerate(data["products"], 1):
        if not isinstance(item, dict) or not all(
            isinstance(item.get(k, []), list) for k in ("aliases", "components")
        ):
            raise ValueError(f"Invalid product record {number}")
        try:
            row = Product(
                **{
                    **item,
                    "components": tuple(item.get("components", ())),
                    "aliases": tuple(item.get("aliases", ())),
                }
            )
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Invalid product record {number}: {exc}") from exc
        key = (row.supplier.casefold(), row.code)
        if key in keys:
            raise ValueError(f"Duplicate supplier product {key}")
        keys.add(key)
        entries.append(link_product(row))
    return tuple(entries)


@dataclass(frozen=True)
class ProductChange:
    """A changed supplier record. Absence from a file does not imply withdrawal."""

    supplier: str
    code: str
    change: str
    fields: tuple[str, ...]
    previous: Listing | None
    current: Listing | None
    schema_version: str = "product_change.v1"


def product_changes(
    previous: Path,
    current: Path = PRODUCTS_PATH,
) -> tuple[ProductChange, ...]:
    """Compare two complete snapshots, ignoring date-only refreshes and row order."""

    def index(path: Path) -> dict[tuple[str, str], Listing]:
        return {
            (e.product.supplier.casefold(), e.product.code): e
            for e in load_products(path)
        }

    before, after = index(previous), index(current)
    changes = []
    for key in sorted(before.keys() | after.keys()):
        old, new = before.get(key), after.get(key)
        changed = ()
        if old is not None and new is not None:
            changed = tuple(
                f.name
                for f in fields(Product)
                if f.name != "as_of"
                and getattr(old.product, f.name) != getattr(new.product, f.name)
            )
            if not changed:
                continue
            kind = "changed"
        else:
            kind = "added" if new else "absent"
        product = (new or old).product
        changes.append(
            ProductChange(product.supplier, product.code, kind, changed, old, new)
        )
    return tuple(changes)
