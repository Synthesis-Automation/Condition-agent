"""Independent, role-aware neighborhoods over a resolved offline reagent library."""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from threading import Lock
from typing import TYPE_CHECKING

from rdkit import rdBase

from condition_registry import get_registry
from condition_registry.identity import MaterialIdentity
from condition_registry.screening import REAGENT_ROLES, screening_anchor_issue, screening_issue
from condition_registry.similarity import (
    Descriptor,
    DescriptorComparison,
    ProfileComparison,
    SubstanceProfile,
    compare_profiles,
    substance_profile,
)

from .behavior import (
    ROCHE_ROLES,
    BehaviorEvidence,
    BehaviorIndex,
    BehaviorSourceError,
    load_behavior,
)
from .library import Chemical, ReagentLibrary, ReagentReport
from .products import Product
from .source import DEFAULT_SOURCE

if TYPE_CHECKING:
    from .workbench import ReviewBoard

ROLES = ("ligand", "base", "solvent", *REAGENT_ROLES)
SORTS = ("structure", "donor_similarity", "properties", "context", "outcome")


@lru_cache(maxsize=4096)
def _shared_graph(smiles: str) -> tuple[str, ...]:
    """Keep distinct registry identities even if the deposited graph omits stereo."""
    resolution = get_registry().resolve_identifier(smiles, identifier_type="smiles")
    return resolution.candidates if resolution.status == "ambiguous" else ()


def similarity_roles(report: ReagentReport) -> tuple[str, ...]:
    """Offer comparisons only for one resolved, undisputed substance."""
    substance = report.substance
    if report.status != "resolved" or not substance or substance.caution:
        return ()
    if any(form.substance_id == substance.substance_id for form in report.bound_forms):
        return ()
    return tuple(role for role in ROLES if role in substance.possible_roles
                 and (role not in REAGENT_ROLES or not screening_anchor_issue(
                     substance_profile(substance.smiles, role))))


@dataclass(frozen=True)
class Material:
    """One exact substance and its own listings, excluding ingredient-only links."""

    substance_id: str
    name: str
    cas: str | None
    smiles: str | None
    formula: str | None
    form: str
    donor_environments: tuple[str, ...]
    shared_graph_ids: tuple[str, ...]
    products: tuple[Product, ...]
    supplier_status: str
    warnings: tuple[str, ...]


@dataclass(frozen=True)
class Neighbor(Material):
    """Scores are separate. Missing values never contribute zero to a ranking."""

    structure: float | None
    donor_similarity: float | None
    properties: float | None
    components: tuple[DescriptorComparison, ...]
    context: float | None
    outcome: float | None
    behavior: BehaviorEvidence | None


@dataclass(frozen=True)
class NeighborReport:
    """Rank one evidence axis within a registry role, retaining the other axes."""

    query: str
    scope: str
    identity: MaterialIdentity
    anchor: Material
    anchor_descriptors: tuple[Descriptor, ...]
    role: str
    sort: str
    available_sorts: tuple[str, ...]
    linked_only: bool
    minimum_experiments: int
    eligible: int
    scored: int
    neighbors: tuple[Neighbor, ...]
    warnings: tuple[str, ...]
    registry_version: str
    product_version: str
    reviews_version: str
    catalog_revision: str | None
    definition_version: str
    rdkit_version: str
    source_sha256: str | None
    schema_version: str = "reagent_neighbors.v1"


class SimilarityEngine:
    """Keep the verified screen index local to one registry and review snapshot."""

    def __init__(
        self,
        library: ReagentLibrary | None = None,
        *,
        board: ReviewBoard | None = None,
        source: Path | None = DEFAULT_SOURCE,
    ) -> None:
        if board is not None and library is not None and board.library is not library:
            raise ValueError("Use the library associated with this catalog revision.")
        self.board = board
        self.library = board.library if board else library or ReagentLibrary()
        self.source = source
        self._lock = Lock()
        self._index: BehaviorIndex | None = None
        self._stamp: tuple[int, int, int] | None = None
        self._complexes = {form.substance_id for form in self.library.forms}
        self._products: dict[str, list[Product]] = {}
        for listing in self.library.listings:
            if listing.status == "linked" and listing.substance_id:
                self._products.setdefault(listing.substance_id, []).append(
                    listing.product
                )

    def behavior_index(self) -> BehaviorIndex | None:
        """Return the verified screen for this revision, if available."""
        if self.source is None:
            return None
        with self._lock:
            try:
                info = self.source.stat()
                stamp = (info.st_ino, info.st_size, info.st_mtime_ns)
                if self._stamp != stamp:
                    self._index = load_behavior(self.library, self.source)
                    self._stamp = stamp
            except (OSError, BehaviorSourceError):
                self._index = self._stamp = None
            return self._index

    def linked_products(self, sid: str) -> tuple[Product, ...]:
        """Return the exact listings for a whole material, excluding ingredients."""
        return tuple(self._products.get(sid, ()))

    def supplier_status(self, sid: str) -> str:
        """Label the strongest available commercial evidence for a substance."""
        if sid in self._products:
            return "Linked product"
        if self.board:
            if self.board.pending_products(sid):
                checks = {c["status"] for c in self.board.supplier_checks(sid)}
                if "corroborated" in checks:
                    return "Corroborated proposal · pending review"
                if "hold" in checks:
                    return "Proposal on hold"
                if "incomplete" in checks:
                    return "Proposal · incomplete evidence"
                return "Unchecked proposal"
            if self.board.offers(sid):
                return "Supplier graph match only"
        return "No linked product"

    def _material(
        self,
        chemical: Chemical,
        profile: SubstanceProfile,
        warnings: tuple[str, ...] = (),
    ) -> dict:
        sid = chemical.substance_id
        shared = _shared_graph(profile.smiles) if profile.smiles else ()
        if shared:
            warnings += (
                "Several registry IDs share this drawing. Verify stereochemistry "
                "and material form separately.",
            )
        return dict(
            substance_id=sid,
            name=chemical.name,
            cas=chemical.cas,
            smiles=profile.smiles,
            formula=profile.formula,
            form=profile.form,
            donor_environments=profile.donor_environments,
            shared_graph_ids=shared,
            products=self.linked_products(sid),
            supplier_status=self.supplier_status(sid),
            warnings=tuple(dict.fromkeys((*profile.warnings, *warnings))),
        )

    def role_candidates(
        self, role: str, anchor_id: str, linked_only: bool = False
    ) -> Iterator[Chemical]:
        """Iterate all same-role entries before scoring, excluding holds and complexes."""
        offset = 0
        while page := self.library.search(role=role, limit=100, offset=offset):
            for hit in page:
                chemical = hit.substance
                sid = chemical.substance_id
                if sid == anchor_id or sid in self._complexes or chemical.caution:
                    continue
                if linked_only and sid not in self._products:
                    continue
                yield chemical
            offset += len(page)
            if len(page) < 100:
                break

    def neighbors(
        self,
        query: str,
        *,
        role: str = "",
        scope: str = "",
        sort: str = "structure",
        linked_only: bool = False,
        limit: int = 10,
        minimum_experiments: int | None = None,
    ) -> NeighborReport:
        """Discover leads, without predicting compatibility, yield or availability.

        A minimum ELN count is applied only when sorting by measured outcome.
        Ties in empirical scores favor more independent supporting evidence.
        """
        if type(limit) is not int or not 1 <= limit <= 100:
            raise ValueError("Choose a limit from 1 to 100.")
        if minimum_experiments is None:
            minimum_experiments = 3 if sort == "outcome" else 1
        if type(minimum_experiments) is not int or minimum_experiments < 1:
            raise ValueError("Choose at least one experiment.")
        if minimum_experiments != 1 and sort != "outcome":
            raise ValueError("Experiment support applies only to outcome comparisons.")
        report = self.library.lookup(query, scope=scope)
        roles = similarity_roles(report)
        chemical = report.substance
        if not roles or chemical is None:
            raise ValueError(
                f"Cannot compare this material ({report.status}). Look up a single "
                "undisputed material with a supported screening role. For a complex, select its ligand."
            )
        if not role and len(roles) == 1:
            role = roles[0]
        if role not in roles:
            raise ValueError(
                "Choose a supported role for this material from " + ", ".join(roles)
            )
        axes = tuple(s for s in SORTS if (role == "ligand" or s != "donor_similarity")
                     and (role in ROCHE_ROLES or s not in {"context", "outcome"}))
        if sort not in axes:
            raise ValueError("Choose a comparison from " + ", ".join(axes))

        profile = substance_profile(chemical.smiles, role)
        anchor = Material(**self._material(chemical, profile))
        index = self.behavior_index() if role in ROCHE_ROLES else None
        warnings = []
        if role not in ROCHE_ROLES:
            warnings.append("No dedicated Roche field for this role. Only graph comparisons are available.")
        elif index:
            warnings.append(
                "Only matching readout labels qualify for LC area comparisons. "
                "Missing labels exclude nearly all zero-area wells, biasing results toward positive readings."
            )
        else:
            warnings.append(
                "The local Roche v2.1 screen is missing or unverified. "
                "Context and outcome scores are unavailable."
                if self.source
                else "Roche screen comparisons are disabled."
            )

        eligible = 0
        rows = []
        for other in self.role_candidates(role, anchor.substance_id, linked_only):
            right = substance_profile(other.smiles, role)
            if role in REAGENT_ROLES and screening_issue(profile, right):
                continue
            eligible += 1
            if profile.smiles and profile.smiles == right.smiles:
                # The graph cannot describe what distinguishes these identities.
                comparison = ProfileComparison(
                    None,
                    None,
                    None,
                    (),
                    (
                        "The same drawing represents both IDs. Graph comparisons were withheld.",
                    ),
                )
            else:
                comparison = compare_profiles(profile, right)
            evidence = (
                index.compare(role, anchor.substance_id, other.substance_id)
                if index
                else None
            )
            row = Neighbor(
                **self._material(other, right, comparison.warnings),
                structure=comparison.structure,
                donor_similarity=comparison.donor_similarity,
                properties=comparison.properties,
                components=comparison.components,
                context=evidence.context_similarity if evidence else None,
                outcome=evidence.behavior_similarity if evidence else None,
                behavior=evidence,
            )
            if getattr(row, sort) is None:
                continue
            if sort == "outcome" and (
                not evidence or evidence.experiments < minimum_experiments
            ):
                continue
            rows.append(row)

        def order(row: Neighbor) -> tuple:
            evidence = row.behavior
            support = 0
            if evidence and sort == "outcome":
                support = evidence.experiments
            if evidence and sort == "context":
                support = evidence.shared_contexts
            return (
                -getattr(row, sort),
                -support,
                row.name.casefold(),
                row.substance_id,
            )

        rows.sort(key=order)
        return NeighborReport(
            query=query,
            scope=scope,
            identity=report.identity,
            anchor=anchor,
            anchor_descriptors=profile.descriptors,
            role=role,
            sort=sort,
            available_sorts=axes,
            linked_only=linked_only,
            minimum_experiments=minimum_experiments,
            eligible=eligible,
            scored=len(rows),
            neighbors=tuple(rows[:limit]),
            warnings=tuple(warnings),
            registry_version=report.registry_version,
            product_version=report.product_version,
            reviews_version=report.reviews_version,
            catalog_revision=self.board.revision if self.board else None,
            definition_version=profile.definition_version,
            rdkit_version=rdBase.rdkitVersion,
            source_sha256=index.source_sha256 if index else None,
        )
