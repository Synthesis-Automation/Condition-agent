"""Offline reagent lookup for agents, ELN imports and commercial screening."""

from __future__ import annotations

import hashlib
import json
import re
from contextlib import nullcontext
from dataclasses import asdict, dataclass, replace
from functools import lru_cache
from pathlib import Path

from rdkit import Chem

from cas_tools.stock_check import StockChecker, StockSourceCheck, StockSources
from condition_registry import condition_registry_definition_versions, get_registry
from condition_registry.identity import (
    IdentityResolver,
    MaterialIdentity,
    NameDecision,
    get_paired_names,
    read_name_decisions,
)
from condition_registry.normalization import normalize_chemical_name
from condition_registry.material_forms import MaterialForm, get_material_forms

from .catalog import load_catalog
from .graph_checks import (
    SourceGraphReview,
    graph_warning,
    hold_evidence,
    identity_conflict,
    source_graph_review,
)
from .products import PRODUCTS_PATH, Listing, Product, link_product, load_products

ROCHE_SCOPE = "roche-v2.1"


def source_marker(scope: str, label: str) -> str | None:
    """Recognize placeholders only within the dataset that defines them."""
    if scope == ROCHE_SCOPE:
        return {"": "missing", "missing": "missing", "no ligand": "control"}.get(
            label.strip().casefold()
        )
    return None


@lru_cache(maxsize=1)
def _sources() -> dict[str, tuple[str, ...]]:
    path = Path(__file__).with_name("identity_evidence.v1.jsonl")
    return {
        row["substance_id"]: tuple(row["sources"])
        for row in map(json.loads, path.read_text("utf-8").splitlines())
    }


@dataclass(frozen=True)
class Chemical:
    """Concise registry evidence including possible roles, independent of usage."""

    substance_id: str
    name: str
    cas: str | None
    smiles: str | None
    possible_roles: tuple[str, ...]
    sources: tuple[str, ...]
    aliases: tuple[str, ...]
    caution: str = ""


@dataclass(frozen=True)
class CatalystForm:
    """A reported complex and the identity of its bound ligand, if known."""

    name: str
    substance_id: str | None
    ligand: str
    ligand_id: str | None
    precursor: str
    source: str


@dataclass(frozen=True)
class StockEvidence:
    """Structure-level list matches, independent of supplier packs or lab quantity."""

    local: StockSourceCheck
    supplier_snapshot: StockSourceCheck
    scope: str = "substance_graph_only"


def _stock(
    identity: str, smiles: str | None, checker: StockChecker
) -> StockEvidence | None:
    if not smiles:
        return None
    by_graph = get_registry().resolve_identifier(smiles, identifier_type="smiles")
    if not by_graph.substance or by_graph.substance.substance_id != identity:
        return None
    result = checker.check(smiles)
    return StockEvidence(result.local, result.suppliers)


@dataclass(frozen=True)
class SearchHit:
    """A search lead, optionally annotated with independent offline matches."""

    substance: Chemical
    products: tuple[tuple[str, str, str], ...]
    stock: StockEvidence | None
    schema_version: str = "reagent_search.v1"


@dataclass(frozen=True)
class ReagentReport:
    """One traceable lookup. Only identity.substance_id is a selected substance."""

    query: str
    scope: str
    status: str
    identity: MaterialIdentity
    substance: Chemical | None
    alternatives: tuple[Chemical, ...]
    listings: tuple[Listing, ...]
    bound_forms: tuple[CatalystForm, ...]
    same_precursor: tuple[CatalystForm, ...]
    components: tuple[ReagentReport, ...]
    stock: StockEvidence | None
    warnings: tuple[str, ...]
    registry_version: str
    product_version: str
    reviews_version: str
    schema_version: str = "reagent_lookup.v1"
    source_review: SourceGraphReview | None = None
    reported_form: MaterialForm | None = None


def _chemical(identity: str) -> Chemical:
    substance = get_registry().resolve_id(identity).substance
    if not substance:
        raise ValueError(f"Unknown substance ID {identity}")
    caution, evidence = hold_evidence(
        identity, substance.canonical_name, substance.smiles
    )
    return Chemical(
        identity,
        substance.canonical_name,
        substance.cas,
        None if graph_warning(identity, substance.smiles) else substance.smiles,
        tuple(role.role_id for role in substance.roles),
        tuple(dict.fromkeys(_sources().get(identity, ()) + evidence)),
        tuple(
            identifier.value
            for identifier in substance.identifiers
            if identifier.identifier_type
            in ("abbreviation", "trade_name", "legacy_name", "common_name")
            and identifier.value != substance.canonical_name
        ),
        caution,
    )


def _identifier(query: str) -> str | None:
    result = get_registry().resolve_identifier(query, identifier_type="name")
    return result.substance.substance_id if result.substance else None


@lru_cache(maxsize=1)
def _roche_definitions() -> tuple[dict[tuple[str, str], str], tuple[CatalystForm, ...]]:
    data = json.loads(
        Path(__file__).with_name("roche_labels.v1.json").read_text("utf-8")
    )
    if (
        data["schema_version"] != "roche_labels.v1"
        or data["scope"] != ROCHE_SCOPE
        or not data["source"].startswith("https://")
    ):
        raise ValueError("Invalid Roche source definitions")
    names = {}
    for label, sid in data["labels"].items():
        if source_marker(ROCHE_SCOPE, label) or not _sources().get(sid):
            raise ValueError(f"Invalid or uncited Roche label {label!r}")
        names[ROCHE_SCOPE, label] = sid
    resolver = IdentityResolver(source_names=names)
    forms = []
    for row in data["forms"]:
        sid = row["id"]
        catalyst = _chemical(sid)
        ligand = resolver.resolve(row["ligand"], scope=ROCHE_SCOPE, suggest=False)
        if (
            not catalyst.sources
            or not row["precursor"].strip()
            or not row["ligand"].strip()
            or sid == row["ligand_id"]
            or ligand.substance_id != row["ligand_id"]
        ):
            raise ValueError(f"Inconsistent Roche catalyst form {sid!r}")
        forms.append(
            CatalystForm(
                catalyst.name,
                sid,
                row["ligand"],
                row["ligand_id"],
                row["precursor"],
                data["source"],
            )
        )
    return names, tuple(forms)


def _forms(listings: tuple[Listing, ...]) -> tuple[CatalystForm, ...]:
    panel = load_catalog()
    scoped_names, roche_forms = _roche_definitions()
    panel_ids = {item.name: item.substance_id for item in panel.ligands}
    forms = {}
    for ligand in panel.ligands:
        for precursor, name in ligand.forms:
            forms[name] = CatalystForm(
                name,
                scoped_names.get((ROCHE_SCOPE, name)) or _identifier(name),
                ligand.name,
                ligand.substance_id,
                precursor,
                panel.version,
            )
    for form in roche_forms:
        if form.name in forms or any(
            f.substance_id == form.substance_id for f in forms.values()
        ):
            raise ValueError(f"Repeated Roche catalyst form {form.name}")
        forms[form.name] = form
    for entry in listings:
        p = entry.product
        if not (p.ligand and p.precursor and entry.status == "linked"):
            continue
        ligand_id = panel_ids.get(p.ligand) or _identifier(p.ligand)
        known = forms.get(p.name)
        if known and (known.ligand_id != ligand_id or known.precursor != p.precursor):
            raise ValueError(f"Conflicting precursor definition for {p.name}")
        forms[p.name] = CatalystForm(
            p.name, entry.substance_id, p.ligand, ligand_id, p.precursor, p.url
        )
    return tuple(forms[key] for key in sorted(forms))


def _source_parts(label: str) -> tuple[str, ...]:
    """Split Roche comma-space lists only at balanced top-level boundaries."""
    starts = [0]
    stack = []
    pairs = {"(": ")", "[": "]", "{": "}"}
    for pos, char in enumerate(label):
        if char in pairs:
            stack.append(pairs[char])
        elif char in pairs.values():
            if not stack or stack.pop() != char:
                return ()
        elif not stack and label.startswith(", ", pos):
            starts.append(pos + 2)
    if stack or len(starts) == 1:
        return ()
    parts = tuple(
        label[a : b - 2].strip() for a, b in zip(starts, starts[1:] + [len(label) + 2])
    )
    return parts if all(parts) else ()


class ReagentLibrary:
    """Load once, query repeatedly. No network, model calls or implicit edits."""

    def __init__(
        self,
        *,
        products: Path = PRODUCTS_PATH,
        reviews: Path | None = None,
        decisions: tuple[NameDecision, ...] = (),
        additions: tuple[Product, ...] = (),
    ) -> None:
        if reviews is not None:
            decisions += read_name_decisions(reviews)
        if any(source_marker(row.scope, row.label) for row in decisions):
            raise ValueError("A source control or missing label cannot become an alias")
        self.resolver = IdentityResolver(
            decisions, source_names=_roche_definitions()[0], paired_names=get_paired_names()
        )
        self.listings = load_products(products)
        keys = {(e.product.supplier.casefold(), e.product.code) for e in self.listings}
        for product in additions:
            key = product.supplier.casefold(), product.code
            entry = link_product(product)
            if key in keys or entry.status != "linked":
                raise ValueError(f"Unverified or duplicate product {key}")
            self.listings += (entry,)
            keys.add(key)
        self.forms = _forms(self.listings)
        self.material_forms = get_material_forms()
        self.registry_version = condition_registry_definition_versions()[
            "substances.v2.jsonl"
        ]
        digest = hashlib.sha256(products.read_bytes())
        for product in additions:
            digest.update(json.dumps(asdict(product), sort_keys=True).encode())
        self.product_version = "sha256:" + digest.hexdigest()
        self.reviews_version = (
            "sha256:"
            + hashlib.sha256(
                Path(__file__).with_name("roche_labels.v1.json").read_bytes()
                + condition_registry_definition_versions()["paired_names.v1.json"].encode()
                + json.dumps([asdict(d) for d in decisions], sort_keys=True).encode()
            ).hexdigest()
        )

    def products(
        self,
        text: str = "",
        *,
        supplier: str = "",
        form: str = "",
        role: str = "",
    ) -> tuple[Listing, ...]:
        """Browse catalog names and codes. Substring hits are discovery only."""
        results = []
        for entry in self.listings:
            p = entry.product
            if supplier and p.supplier.casefold() != supplier.casefold():
                continue
            if form and form != p.form:
                continue
            if role and (
                not entry.substance_id
                or role not in _chemical(entry.substance_id).possible_roles
            ):
                continue
            terms = (
                p.code,
                p.name,
                p.cas or "",
                p.ligand or "",
                p.details,
                *p.components,
                *p.aliases,
            )
            if any(text.casefold() in term.casefold() for term in terms):
                results.append(entry)
        return tuple(results)

    def search(
        self,
        text: str = "",
        *,
        role: str = "",
        limit: int = 20,
        offset: int = 0,
        stock: bool = False,
    ) -> tuple[SearchHit, ...]:
        """Browse the full registry by possible role or partial name."""
        items = get_registry().search(text, role=role, limit=limit, offset=offset)
        hits = []
        with (
            StockChecker(StockSources.configured()) if stock else nullcontext()
        ) as checker:
            for item in items:
                sid = item.substance_id
                links = tuple(
                    (e.product.supplier, e.product.code, e.status)
                    for e in self.listings
                    if e.substance_id == sid
                )
                evidence = _stock(sid, item.smiles, checker) if checker else None
                hits.append(SearchHit(_chemical(sid), links, evidence))
        return tuple(hits)

    def _identity(
        self,
        query: str = "",
        *,
        scope: str = "",
        supplier: str = "",
        cas: str = "",
        smiles: str = "",
        mfcd: str = "",
    ) -> tuple[MaterialIdentity, tuple[Listing, ...], list[str]]:
        raw = query.strip()
        if supplier and not raw:
            raise ValueError("Supply the product code with its supplier")
        codes = tuple(
            e
            for e in self.listings
            if e.product.code == raw
            and (not supplier or supplier.casefold() == e.product.supplier.casefold())
        )
        warnings = []
        params = dict(scope=scope, cas=cas, smiles=smiles, mfcd=mfcd)
        marker = (
            source_marker(scope, raw)
            if not supplier and (raw or not (cas or smiles or mfcd))
            else None
        )
        if marker:
            identity = self.resolver.resolve(**params)
            identity = replace(
                identity,
                status="conflict" if identity.claims else marker,
                substance_id=None,
            )
            if identity.claims:
                warnings.append("IDENTIFIER_ON_SOURCE_MARKER")
        elif supplier or codes:
            if supplier and codes and codes[0].substance_id:
                identity = self.resolver.resolve(
                    substance_id=codes[0].substance_id, **params
                )
            else:
                identity = self.resolver.resolve(**params)
                held = (
                    identity.status
                    if identity.status in ("invalid_identifier", "conflict")
                    else "review"
                )
                if (
                    supplier
                    and codes
                    and cas
                    and codes[0].product.cas
                    and codes[0].product.cas != cas
                ):
                    warnings.append("CAS_MISMATCH")
                    held = "conflict"
                if supplier and not codes and not identity.claims:
                    held = "unresolved"
                identity = replace(identity, status=held, substance_id=None)
                warnings.append(
                    "SUPPLIER_REQUIRED"
                    if not supplier
                    else "PRODUCT_IDENTITY_UNCONFIRMED"
                    if codes
                    else "UNKNOWN_PRODUCT"
                )
        elif re.fullmatch(r"[0-9]{2,7}-[0-9]{2}-[0-9]", raw):
            if cas and raw != cas.strip():
                raise ValueError("Provide one CAS number per query")
            identity = self.resolver.resolve(
                cas=raw, scope=scope, smiles=smiles, mfcd=mfcd
            )
        elif re.fullmatch(r"MFCD[0-9]{8}", raw, re.IGNORECASE):
            if mfcd and mfcd.strip().upper() != raw.upper():
                raise ValueError("Provide one MFCD number per query")
            identity = self.resolver.resolve(
                cas=cas, scope=scope, smiles=smiles, mfcd=raw
            )
        elif raw and get_registry().resolve_id(raw).substance:
            identity = self.resolver.resolve(substance_id=raw, **params)
        else:
            identity = self.resolver.resolve(query, **params)
        # A disconnected source often records one ion per component. Even a
        # unique graph alias for an ion cannot establish the commercial salt.
        if smiles and identity.status not in {"conflict", "invalid_identifier"}:
            mol = Chem.MolFromSmiles(smiles.strip())
            if mol is not None and Chem.GetFormalCharge(mol) != 0:
                warnings.append("CHARGED_FRAGMENT_CHECK_WHOLE_FORM")
                identity = replace(identity, status="review", substance_id=None)
        if identity.substance_id:
            record = get_registry().resolve_id(identity.substance_id).substance
            problem = graph_warning(identity.substance_id, record.smiles)
            if identity_conflict(identity.substance_id, record.canonical_name):
                warnings.append("DISPUTED_REGISTRY_IDENTITY")
                identity = replace(identity, status="conflict", substance_id=None)
            elif problem:
                warnings.append(problem)
                if smiles:
                    identity = replace(identity, status="review", substance_id=None)
        key = normalize_chemical_name(raw)
        if supplier or codes:
            listings = codes
        else:
            listings = tuple(
                e
                for e in self.listings
                if (identity.substance_id and e.substance_id == identity.substance_id)
                or (
                    key
                    and any(
                        key == normalize_chemical_name(label)
                        for label in (e.product.name, *e.product.aliases)
                    )
                )
                or (e.product.cas and e.product.cas == (cas.strip() or raw))
            )
        if any(e.status == "composition_only" for e in listings):
            warnings.append("COMPOSITION_IS_NOT_ONE_SUBSTANCE")
            if identity.status not in ("invalid_identifier", "conflict"):
                identity = replace(identity, status="review", substance_id=None)
        return identity, listings, warnings

    def _relationships(
        self, sid: str | None, source_label: str
    ) -> tuple[tuple[CatalystForm, ...], tuple[CatalystForm, ...]]:
        bound = tuple(
            f
            for f in self.forms
            if (sid and sid in (f.substance_id, f.ligand_id))
            or (not sid and source_label == f.name)
        )
        anchors = [f for f in bound if sid and sid == f.substance_id]
        alternatives = tuple(
            f
            for f in self.forms
            if f.substance_id
            and any(
                a.precursor == f.precursor
                and a.ligand_id
                and f.ligand_id
                and f.ligand_id != a.ligand_id
                and f.substance_id != sid
                for a in anchors
            )
        )
        return bound, alternatives

    def lookup(
        self,
        query: str = "",
        *,
        scope: str = "",
        supplier: str = "",
        cas: str = "",
        smiles: str = "",
        mfcd: str = "",
        stock: bool = False,
    ) -> ReagentReport:
        """Resolve a literal, ID or supplier code with optional independent evidence."""
        identity, listings, warnings = self._identity(
            query, scope=scope, supplier=supplier, cas=cas, smiles=smiles, mfcd=mfcd
        )
        review = None
        if smiles:
            standalone = len(identity.claims) == 1 and identity.claims[0].kind == "smiles"
            review = source_graph_review(smiles, single_claim_scope=scope if standalone else "")
        if review:
            warnings.append("SOURCE_GRAPH_REVIEW")
            if identity.status not in {"conflict", "invalid_identifier"}:
                identity = replace(identity, status="review", substance_id=None)
        sid = identity.substance_id
        substance = _chemical(sid) if sid else None
        status = identity.status
        if any(e.status == "conflict" for e in listings):
            warnings.append("PRODUCT_CONFLICT")
            if supplier or not sid:
                status = "conflict"
        if any(e.status == "active_ingredient" for e in listings):
            warnings.append("FORMULATION_DISTINCT_FROM_ACTIVE_INGREDIENT")
        components = ()
        literal = "" if supplier or smiles or cas or mfcd else query.strip()
        if scope == ROCHE_SCOPE and status == "unresolved" and literal:
            components = tuple(
                self.lookup(part, scope=scope, stock=stock)
                for part in _source_parts(literal)
            )
            if components:
                status = (
                    "components"
                    if all(c.status == "resolved" for c in components)
                    else "partial"
                )
                warnings.append("RATIO_AND_PREMIX_UNKNOWN")
                if any("PRODUCT_CONFLICT" in c.warnings for c in components):
                    warnings.append("PRODUCT_CONFLICT")
        reported_form = None if supplier else self.material_forms.match(identity, scope)
        if reported_form and not sid:
            warnings.append("FORM_EVIDENCE_ONLY")
            if reported_form.conflicting_claims:
                status = "conflict"
                warnings.append("FORM_COMPONENT_CONFLICT")
            elif status == "unresolved":
                status = "review"
        if scope != ROCHE_SCOPE and (ROCHE_SCOPE, literal) in _roche_definitions()[0]:
            # A Roche spelling cannot establish a relationship outside Roche.
            literal = ""
        bound, alternatives = self._relationships(sid, literal)
        if bound:
            warnings.append("BOUND_LIGAND_IS_NOT_AN_EXTRA_ADDITION")
        if alternatives:
            warnings.append("FORM_MATCH_ONLY_COMPATIBILITY_UNTESTED")
        inventory = None
        if stock:
            if substance and substance.smiles:
                with StockChecker(StockSources.configured()) as checker:
                    inventory = _stock(
                        substance.substance_id, substance.smiles, checker
                    )
            if inventory is None:
                warnings.append("STOCK_UNCHECKED_NO_UNIQUE_GRAPH")
        other = tuple(
            _chemical(i)
            for i in dict.fromkeys(identity.candidates + identity.suggestions)
            if i != sid
        )
        return ReagentReport(
            query,
            scope,
            status,
            identity,
            substance,
            other,
            listings,
            bound,
            alternatives,
            components,
            inventory,
            tuple(warnings),
            self.registry_version,
            self.product_version,
            self.reviews_version,
            source_review=review,
            reported_form=reported_form,
        )
