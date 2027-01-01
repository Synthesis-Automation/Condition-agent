"""Local curation over immutable demand observations and reviewed product links."""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterable
from dataclasses import asdict, replace
from datetime import date
from functools import lru_cache
import re
from typing import Any

from condition_registry import get_registry, make_name_decision
from condition_registry.identity import NameDecision
from rdkit import Chem

from .graph_checks import graph_warning, identity_conflict
from .library import ROCHE_SCOPE, ReagentLibrary, source_marker
from .pipeline import SCHEMA, definition_digest, digest, resolve_demand
from .salts import SaltContext, assess_observation
from .products import Product, link_product
from .verification import CHECK_VERSION

_STATES = {"accept": "accepted", "reject": "rejected", "correct": "corrected"}
USABLE_GRAPH_STATES = frozenset({"matched", "no_match", "missing_index"})
_FIELDS = {"supplier", "code", "form", "name", "cas", "details", "url", "as_of"}
_CHECK_FILTERS = {
    "supplier_matches": "corroborated",
    "supplier_holds": "hold",
    "supplier_incomplete": "incomplete",
    "supplier_unchecked": "unchecked",
}


@lru_cache(maxsize=8192)
def _net_charged(smiles: str) -> bool:
    """Check one reported graph without joining separate claims into a salt."""
    mol = Chem.MolFromSmiles(smiles.strip())
    return mol is not None and Chem.GetFormalCharge(mol) != 0


def _by_usage(row: dict) -> tuple[int, int, str]:
    return -row["occurrences"], -row["parents"], row["id"]


def _chemical(sid: str) -> dict:
    item = get_registry().resolve_id(sid).substance
    if item is None:
        raise ValueError(f"Unknown substance ID {sid}")
    return {
        "substance_id": sid,
        "name": item.canonical_name,
        "cas": item.cas,
        "smiles": None if graph_warning(sid, item.smiles) else item.smiles,
    }


def _product(fields: dict, sid: str) -> Product:
    """Only exact, evidenced product links qualify for interactive publication."""
    if set(fields) != _FIELDS or any(
        not isinstance(s, str) or not s.strip() for s in fields.values()
    ):
        raise ValueError(
            "Provide the complete supplier record, including name, CAS, form and dated source."
        )
    if fields["form"] not in {"substance", "complex", "hydrate"}:
        raise ValueError("A formulation or composition needs separate review.")
    product = Product(**fields)
    if identity_conflict(sid, _chemical(sid)["name"]):
        raise ValueError("The registry identity is disputed.")
    graph = _chemical(sid)["smiles"]
    if graph:
        parts = Chem.MolToSmiles(Chem.MolFromSmiles(graph)).split(".")
        if (len(parts) > 1 and "O" in parts) != (product.form == "hydrate"):
            raise ValueError(
                "Check the hydrate form against the registered water components."
            )
    if date.fromisoformat(product.as_of) > date.today():
        raise ValueError("The observation date cannot be in the future.")
    identity = get_registry().resolve_identifier(product.name, identifier_type="name")
    if (
        not identity.substance
        or identity.substance.substance_id != sid
        or link_product(product).substance_id != sid
    ):
        raise ValueError(
            "The supplier name and CAS must independently resolve to this material."
        )
    return product


class ReviewBoard:
    """Reconcile a frozen catalog with the latest applicable local decisions."""

    def __init__(
        self, snapshot: dict, revision: str, decisions: dict[str, dict]
    ) -> None:
        base = ReagentLibrary()
        if (
            snapshot["schema_version"] != SCHEMA
            or snapshot.get("definition_sha256") != definition_digest()
            or snapshot["registry_version"] != base.registry_version
            or snapshot["product_version"] != base.product_version
        ):
            raise ValueError(
                "The registry or product definitions changed. Rebuild the demand catalog."
            )
        self.snapshot = snapshot
        mixed = (snapshot.get("salt_recovery") or {}).get("mixed_ions", {})
        self._whole_graphs = {
            entry["materials"][0]["smiles"]: entry["materials"][0]["substance_id"]
            for entry in mixed.get("groups", [])
            if entry["reason"] == "intact_graph_only"
        }
        self.revision = revision
        self.panel = snapshot["panel"]["members"]
        self.materials = {m["substance_id"]: m for m in snapshot["suppliers"]["rows"]}
        self._checks = {
            (check["supplier"].casefold(), check["code"]): check
            for check in snapshot["supplier_checks"]
        }
        self._roche_uses: Counter[str] = Counter()
        for row in snapshot["rows"]:
            if row["scope"] == ROCHE_SCOPE and row["status"] == "resolved":
                self._roche_uses[row["substance_id"]] += row["occurrences"]
        self.proposals: dict[str, list[dict]] = defaultdict(list)
        for proposal in snapshot["proposals"]:
            if (
                not proposal["collision"]
                and proposal["status"] == "linked"
                and proposal["product"]["form"] in {"substance", "complex", "hydrate"}
            ):
                self.proposals[proposal["substance_id"]].append(proposal["product"])
        self.original = {e.substance_id for e in base.listings if e.status == "linked"}
        self.tasks: dict[str, list[dict]] = defaultdict(list)
        self._product_tasks: dict[str, str] = {}
        self._index(snapshot["rows"])
        names = []
        valid = {}
        for key, event in decisions.items():
            if not event.get("mapping") or key not in self.tasks:
                continue
            mapping = NameDecision(**event["mapping"])
            try:
                current = make_name_decision(
                    scope=mapping.scope,
                    label=mapping.label,
                    substance_id=mapping.substance_id,
                    verdict="accept",
                    reviewer=mapping.reviewer,
                    reviewed_on=mapping.reviewed_on,
                    evidence=mapping.evidence,
                )
            except ValueError:
                continue
            if current == mapping:
                names.append(mapping)
                valid[key] = mapping
        # A reviewed single name can complete a mixture or create a new product
        # task. Neither should inflate the source occurrence denominator.
        observed = {r["substance_id"] for r in snapshot["rows"]}
        supplemental = (set(self.panel) | set(self.proposals)) - observed
        if names or supplemental:
            library = ReagentLibrary(decisions=tuple(names))
            refreshed = [
                resolve_demand(r, library)
                if r["component_ids"]
                and any(
                    n.scope == r["mapping_scope"] and n.label in r["label"]
                    for n in names
                )
                else r
                for r in snapshot["rows"]
            ]
            supplemental.update(
                n.substance_id
                for n in names
                if n.substance_id not in self._product_tasks
            )
            for sid in sorted(supplemental):
                material = self.materials.setdefault(
                    sid, {"offers": [], "status": "not_checked"}
                )
                if material["status"] == "unknown_id":
                    continue
                row = resolve_demand(
                    dict(
                        scope="supplemental",
                        corpus="supplemental",
                        role=self.panel.get(sid, "Unspecified"),
                        identifiers=[{"identifier_type": "name", "value": sid}],
                        occurrences=1,
                        parents=0,
                        examples=[],
                    ),
                    library,
                )
                refreshed.append(
                    dict(row, occurrences=0, supplemental=True, panel_id=sid)
                )
            self.tasks.clear()
            self._product_tasks.clear()
            self._index(refreshed)
        self.decisions = {
            k: v
            for k, v in decisions.items()
            if k in self.tasks and (not v.get("mapping") or k in valid)
        }
        self.stale = len(decisions) - len(self.decisions)
        products = []
        for record in self.decisions.values():
            if record.get("product"):
                fields, sid = record["product"], record["substance_id"]
                product = _product(fields, sid)
                for proposal in self.proposals.get(sid, []):
                    if all(proposal[key] == fields[key] for key in _FIELDS):
                        # Keep sourced precursor relations only for the exact
                        # proposal the reviewer checked, never a corrected SKU.
                        product = replace(
                            product,
                            ligand=proposal.get("ligand"),
                            precursor=proposal.get("precursor"),
                        )
                        break
                products.append(product)
        self.library = ReagentLibrary(decisions=tuple(names), additions=tuple(products))
        self.linked = {
            e.substance_id for e in self.library.listings if e.status == "linked"
        }

    def _index(self, rows: list[dict]) -> None:
        """Deduplicate product tasks across aliases, retaining every demand group."""
        groups = defaultdict(list)
        for row in rows:
            if row["params"].get("query"):
                groups[row["mapping_scope"], row["label"]].append(row)
        name_keys: dict[tuple[str, str], str] = {}
        products = self._product_tasks
        for row in sorted(
            rows, key=lambda x: (-x["parents"], -x["occurrences"], x["label"])
        ):
            sid, kind = row["substance_id"], row["kind"]
            if kind == "product":
                if sid in self.original:
                    kind = "covered"
                if sid not in products:
                    m = self.materials[sid]
                    # Volume, ordering and other materials' changes never reopen a decision.
                    leads = sorted(
                        (e["supplier"], e["supplier_record_id"]) for e in m["offers"]
                    )
                    proposals = sorted(
                        digest({k: v for k, v in p.items() if k != "as_of"})
                        for p in self.proposals.get(sid, [])
                    )
                    # A substantive change in supplier evidence reopens this SKU.
                    # A date-only refresh with the same findings preserves review.
                    evidence = []
                    for check in self.supplier_checks(sid):
                        if check["source"]:
                            source = dict(check["source"])
                            source.pop("as_of")
                            evidence.append(digest(dict(check, source=source)))
                    products[sid] = digest(
                        [kind, _chemical(sid), leads, proposals, *sorted(evidence)]
                    )
                key = products[sid]
            elif kind == "name":
                identity = row["mapping_scope"], row["label"]
                if identity not in name_keys:
                    claims = sorted(
                        {
                            digest(
                                [
                                    r["identifiers"],
                                    r["corpus"],
                                    r["status"],
                                    r["candidate_ids"],
                                    r["substance_id"],
                                    r["warnings"],
                                    r.get("bound_examples", []),
                                ]
                            )
                            for r in groups[identity]
                        }
                    )
                    name_keys[identity] = digest([kind, identity, claims])
                key = name_keys[identity]
            else:
                key = digest(
                    [
                        kind,
                        row["mapping_scope"],
                        row["corpus"],
                        row["identifiers"],
                        row["candidate_ids"],
                        row["warnings"],
                        row["conflicts"],
                        row.get("bound_examples", []),
                    ]
                )
            self.tasks[key].append(dict(row, id=key, kind=kind))
        self._name_groups = groups

    def _effective(self, row: dict) -> tuple[str, str]:
        decision = self.decisions.get(row["id"])
        if decision and decision.get("mapping"):
            return "resolved", decision["substance_id"]
        return row["status"], row["substance_id"]

    def _state(self, row: dict) -> str:
        decision = self.decisions.get(row["id"])
        if decision:
            return _STATES[decision["verdict"]]
        return "covered" if row["kind"] == "covered" else "pending"

    def _item(self, row: dict, check_filter: str = "") -> dict:
        status, sid = self._effective(row)
        out = {k: v for k, v in row.items() if k not in {"params", "candidate_ids"}}
        proposed = self.proposals.get(sid, [])
        if check_filter:
            proposed = [
                p
                for p in proposed
                if self._checks[p["supplier"].casefold(), p["code"]]["status"]
                == check_filter
            ]
        check = None
        if proposed:
            first = proposed[0]
            check = self._checks[first["supplier"].casefold(), first["code"]]
        return dict(
            out,
            status=status,
            state=self._state(row),
            substance_id=sid,
            name=_chemical(sid)["name"] if sid else "",
            candidates=[_chemical(i) for i in row["candidate_ids"]],
            in_panel=row.get("panel_id", sid) in self.panel,
            offers=self.offers(sid),
            proposed_product=proposed[0] if proposed else None,
            supplier_check=check,
            roche_uses=self._roche_uses[sid],
            decision=self.decisions.get(row["id"]),
        )

    def offers(self, sid: str) -> list[dict]:
        """Return graph leads separately from reviewed supplier forms."""
        return self.materials.get(sid, {}).get("offers", [])

    def pending_products(self, sid: str) -> list[dict]:
        """Return imported listings only while the material is still awaiting review."""
        key = self._product_tasks.get(sid)
        if not key or sid in self.linked or key in self.decisions:
            return []
        return self.proposals.get(sid, [])

    def supplier_checks(self, sid: str) -> list[dict]:
        """Return dated SKU checks independently of any human review decision."""
        return [
            self._checks[p["supplier"].casefold(), p["code"]]
            for p in self.proposals.get(sid, [])
        ]

    def _panel_status(self, sid: str) -> str:
        if sid not in self.panel or not self.pending_products(sid):
            return ""
        statuses = {c["status"] for c in self.supplier_checks(sid)}
        return next(status for status in _CHECK_FILTERS.values() if status in statuses)

    def _supplier_summary(self) -> dict:
        """Count each pending panel material once, even with multiple SKUs."""
        groups = {
            status: Counter(materials=0, roche_uses=0)
            for status in _CHECK_FILTERS.values()
        }
        for sid in self.panel:
            # At least one corroborated SKU suffices for material-level coverage.
            if best := self._panel_status(sid):
                groups[best].update(materials=1, roche_uses=self._roche_uses[sid])
        return dict(
            schema_version=CHECK_VERSION,
            panel_pending=groups,
            by_sku=dict(Counter(c["status"] for c in self._checks.values())),
        )

    def _identity_gap(self, row: dict) -> bool:
        """Return source identity work, excluding product and fragment reviews."""
        status, sid = self._effective(row)
        if (
            sid
            or row["kind"] in {"product", "covered"}
            or row.get("supplemental")
            or status in {"resolved", "components", "missing", "control"}
            or source_marker(row["scope"], row["label"])
            or "CHARGED_FRAGMENT_CHECK_WHOLE_FORM" in row["warnings"]
        ):
            return False
        # Conflicting or repeated identifiers can bypass the lookup charge warning.
        return not any(
            claim["identifier_type"] == "smiles" and _net_charged(claim["value"])
            for claim in row["identifiers"]
        )

    def queue(
        self,
        *,
        scope: str = "",
        role: str = "",
        kind: str = "",
        state: str = "pending",
        text: str = "",
        offset: int = 0,
        limit: int = 30,
    ) -> dict:
        """Page distinct tasks, selecting representative rows after applying filters."""
        if offset < 0 or not 1 <= limit <= 100:
            raise ValueError("Invalid review page")
        needle = text.casefold().strip()
        check_filter = _CHECK_FILTERS.get(kind, "")
        selected, seen = [], set()
        for group in self.tasks.values():
            if kind == "gaps" and len(group) > 1:
                group = sorted(group, key=_by_usage)
            for row in group:
                sid = row.get("panel_id", row["substance_id"])
                if kind == "gaps":
                    if (role and role != row["role"]) or not self._identity_gap(row):
                        continue
                elif check_filter or kind in {"panel", "leads", "proposals"}:
                    if not sid or sid in seen:
                        continue
                    if kind == "panel" and sid not in self.panel:
                        continue
                    if kind == "leads" and not self.offers(sid):
                        continue
                    if kind == "proposals" and not self.proposals.get(sid):
                        continue
                    if check_filter and self._panel_status(sid) != check_filter:
                        continue
                    if (
                        role
                        and (self.panel[sid] if kind == "panel" else row["role"])
                        != role
                    ):
                        continue
                elif (kind and kind != row["kind"]) or (role and role != row["role"]):
                    continue
                if (
                    scope
                    and scope != row["scope"]
                    or state
                    and state != self._state(row)
                ):
                    continue
                if needle:
                    terms = [
                        row["label"],
                        sid,
                        self.materials.get(sid, {}).get("name") or "",
                    ]
                    if review := row.get("source_review"):
                        terms.append(review["title"])
                    if form := row.get("reported_form"):
                        terms.extend((form["name"], form["kind"]))
                        terms.extend(form[k] for k in ("concentration", "loading") if form.get(k))
                        terms.extend(c["name"] for c in form["components"])
                    terms.extend(i["value"] for i in row["identifiers"])
                    terms.extend(e["supplier_record_id"] for e in self.offers(sid))
                    terms.extend(e["code"] for e in self.proposals.get(sid, []))
                    terms.extend(
                        c["source"]["name"]
                        for c in self.supplier_checks(sid)
                        if c["source"]
                    )
                    if not any(needle in s.casefold() for s in terms):
                        continue
                selected.append(row)
                seen.add(sid)
                break

        # Put actionable evidence first, keeping large patent fragment counts
        # from displacing source-name and supplier review.
        def priority(row: dict) -> tuple:
            sid = row["substance_id"]
            if check_filter or kind == "proposals":
                return (
                    sid not in self.panel,
                    -self._roche_uses[sid],
                    -row["parents"],
                    sid,
                )
            return (
                row["kind"] == "identifier",
                not bool(self.proposals.get(sid)),
                sid not in self.panel and row["kind"] == "product",
                -row["parents"],
                -row["occurrences"],
                row["id"],
            )

        selected.sort(key=_by_usage if kind == "gaps" else priority)
        return {
            "revision": self.revision,
            "total": len(selected),
            "items": [
                self._item(row, check_filter)
                for row in selected[offset : offset + limit]
            ],
        }

    def salt_context(self, row: dict) -> SaltContext | None:
        """Check the original row and any linked, same-reaction slot evidence."""
        return assess_observation(
            row,
            witnesses=self.snapshot.get("salt_witnesses"),
            partitions=self.snapshot.get("salt_partitions"),
            whole_graphs=self._whole_graphs,
        )

    def reported_groups(self) -> Iterable[tuple[str, str, dict]]:
        """Yield effective status, selected ID and original demand, excluding panel extras."""
        for group in self.tasks.values():
            for row in group:
                if not row.get("supplemental"):
                    status, sid = self._effective(row)
                    yield status, sid, row

    def resolved_materials(self) -> tuple[tuple[str, dict], ...]:
        """List effective single-material assignments for a derived evidence index."""
        return tuple(
            (sid, row) for status, sid, row in self.reported_groups()
            if status == "resolved" and sid
        )

    def resolved_groups(self, sid: str) -> tuple[dict, ...]:
        """Return the source groups currently assigned to one whole substance."""
        return tuple(
            row for group in self.tasks.values() for row in group
            if not row.get("supplemental") and self._effective(row) == ("resolved", sid)
        )

    def coverage(self) -> dict[str, Any]:
        """Count retained occurrences, distinct review items and frozen IDs separately."""
        fields = defaultdict(Counter)
        by_status = defaultdict(Counter)
        corpora = defaultdict(Counter)
        by_group = defaultdict(Counter)
        capabilities: dict[str, bool] = {}
        totals = Counter(
            dict.fromkeys(("pending", "accepted", "rejected", "corrected"), 0)
        )
        for group in self.tasks.values():
            totals[self._state(group[0])] += 1
            for row in group:
                if row.get("supplemental"):
                    continue
                status, sid = self._effective(row)
                field = fields[row["scope"], row["role"]]
                n = row["occurrences"]
                source = corpora[row["scope"], row["corpus"], row["role"]]
                resolved = status == "resolved"
                material = self.materials.get(sid, {})
                usable = resolved and material.get("status") in USABLE_GRAPH_STATES
                if usable and sid not in capabilities:
                    item = get_registry().resolve_id(sid).substance
                    capabilities[sid] = bool(item and item.roles)
                complete = usable and capabilities[sid]
                source.update(
                    labels=1, resolved_groups=int(resolved), graph_groups=int(usable),
                    occurrences=n, resolved=n * resolved, graph_uses=n * usable,
                    graph_role_groups=int(complete), graph_role_uses=n * complete,
                    form_uses=n * bool(row.get("reported_form")),
                    form_component_uses=n * bool(row.get("reported_form", {}).get("component_claims")),
                    components=n * (status == "components"), linked=n * (sid in self.linked),
                )
                field["labels"] += 1
                field["occurrences"] += n
                by_status[row["scope"], row["role"]][status] += n
                by_group[row["scope"], row["role"]][status] += 1
                field["resolved"] += n * (status == "resolved")
                field["components"] += n * (status == "components")
                field["linked"] += n * (sid in self.linked)
                field["review"] += n * (
                    status not in {"resolved", "components"} or bool(row["conflicts"])
                )
        panel = defaultdict(Counter)
        for sid, role in self.panel.items():
            status = self.materials[sid]["status"]
            stats = panel[role]
            stats["materials"] += 1
            stats["matched"] += int(bool(self.offers(sid)))
            stats["linked"] += int(sid in self.linked)
            stats["proposed"] += int(bool(self.pending_products(sid)))
            stats["with_any_evidence"] += int(
                bool(
                    self.pending_products(sid) or self.offers(sid) or sid in self.linked
                )
            )
            stats["missing_graph"] += int(
                status
                in {
                    "missing_graph",
                    "unknown_id",
                    "invalid_graph",
                    "disputed_graph",
                    "incomplete_graph",
                }
            )
        for counts in panel.values():
            totals.update(counts)
        sources = []
        for scope, meta in self.snapshot["sources"].items():
            included = sum(
                v["occurrences"] for (s, _), v in fields.items() if scope == s
            )
            sources.append(dict(scope=scope, included=included, **meta))
        return {
            "ready": True,
            "message": "",
            "revision": self.revision,
            "totals": dict(totals),
            "fields": [
                dict(
                    scope=s,
                    role=r,
                    **v,
                    status_counts=dict(sorted(by_status[s, r].items())),
                    group_status_counts=dict(sorted(by_group[s, r].items())),
                )
                for (s, r), v in sorted(fields.items())
            ],
            "sources": sources,
            "corpus_fields": [
                dict(scope=s, corpus=c, role=r, **counts)
                for (s, c, r), counts in sorted(corpora.items())
            ],
            "panel": [dict(role=r, **v) for r, v in sorted(panel.items())],
            "catalog_size": len(self.library.listings),
            "stale_decisions": self.stale,
            "supplier_summary": self.snapshot["suppliers"]["summary"],
            "supplier_verification": self._supplier_summary(),
            "salt_recovery": self.snapshot.get("salt_recovery"),
            "panel_sha256": digest(self.snapshot["panel"]),
            "proposals": sum(map(len, self.proposals.values())),
            "proposal_inputs": len(self.snapshot["proposals"]),
        }

    def validate(
        self,
        *,
        id: str,
        verdict: str,
        reviewer: str,
        evidence: str,
        substance_id: str = "",
        product: dict | None = None,
    ) -> dict:
        """Validate a human decision without allowing it to overrule contradictory chemistry."""
        if id not in self.tasks or verdict not in _STATES:
            raise ValueError("Unknown task or verdict")
        row = self.tasks[id][0]
        if not reviewer.strip() or not evidence.strip() or row["kind"] == "covered":
            raise ValueError(
                "Review needs an open task, reviewer and supporting evidence."
            )
        sid = substance_id.strip() or row["substance_id"]
        reviewed_on = date.today().isoformat()
        result = dict(
            id=id,
            verdict=verdict,
            reviewer=reviewer.strip(),
            evidence=evidence.strip(),
            reviewed_on=reviewed_on,
            substance_id=sid,
            schema_version="reagent_decision.v1",
        )
        if verdict == "reject":
            if (
                product
                or (row["substance_id"] and sid != row["substance_id"])
                or (sid and not get_registry().resolve_id(sid).substance)
            ):
                raise ValueError("Invalid rejection evidence")
            return result
        if row["kind"] == "name":
            if product or not sid:
                raise ValueError("Select an exact registry identity for this label.")
            if verdict == "accept" and not any(
                sid in r["candidate_ids"] for r in self.tasks[id]
            ):
                raise ValueError("Use Correct to supply a different registry identity.")
            mapping = make_name_decision(
                scope=row["mapping_scope"],
                label=row["label"],
                substance_id=sid,
                verdict="accept",
                reviewer=reviewer.strip(),
                reviewed_on=reviewed_on,
                evidence=evidence.strip(),
            )
            previous = [
                NameDecision(**v["mapping"])
                for k, v in self.decisions.items()
                if k != id and v.get("mapping")
            ]
            test = ReagentLibrary(decisions=(*previous, mapping))
            for sibling in self._name_groups[row["mapping_scope"], row["label"]]:
                if any(
                    p["bound_ligand_id"] != sid
                    for p in sibling.get("bound_examples", [])
                ):
                    raise ValueError("This identity contradicts a co-reported complex.")
                if sibling["kind"] in {"identifier", "conflict", "covered"}:
                    raise ValueError(
                        "Other source claims for this label require independent review."
                    )
                report = test.lookup(**sibling["params"], scope=row["mapping_scope"])
                if report.status != "resolved" or report.identity.substance_id != sid:
                    raise ValueError(
                        "The supplied identity contradicts the recorded claims."
                    )
            result["mapping"] = asdict(mapping)
        elif row["kind"] == "product" and sid == row["substance_id"] and product:
            entry = _product(product, sid)
            code = entry.code
            by_name = get_registry().resolve_identifier(code)
            if (
                get_registry().resolve_id(code).substance
                or by_name.substance
                or by_name.candidates
                or re.fullmatch(r"[0-9]{2,7}-[0-9]{2}-[0-9]", code)
                or any(name == code for _, name in self._name_groups)
            ):
                raise ValueError(
                    "The supplier code would mask a chemical name or identifier."
                )
            key = entry.supplier.casefold(), entry.code
            for check in self._checks.values():
                if (check["supplier"].casefold(), check["code"].casefold()) != (
                    key[0],
                    code.casefold(),
                ):
                    continue
                if check["substance_id"] != sid or check["status"] == "hold":
                    raise ValueError(
                        "Supplier evidence conflicts with this SKU. Recheck the listing before approval."
                    )
                source = check["source"]
                if source and source["form"] not in {"unknown", entry.form}:
                    raise ValueError(
                        "The submitted form differs from the supplier evidence."
                    )
            previous = self.decisions.get(id, {}).get("product")
            for listing in self.library.listings:
                current = listing.product
                if (current.supplier.casefold(), current.code) == key and not (
                    previous
                    and (previous["supplier"].casefold(), previous["code"]) == key
                ):
                    raise ValueError(
                        "This supplier code already exists. Review the source catalog."
                    )
            result["product"] = product
        else:
            raise ValueError(
                "This task requires exact product evidence or upstream identifier review."
            )
        return result
