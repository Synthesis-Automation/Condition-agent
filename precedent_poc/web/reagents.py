"""Local reagent searches, paired Roche screen evidence and explicit review actions."""

from __future__ import annotations

from dataclasses import asdict, replace
from itertools import combinations
from math import dist
from pathlib import Path
import sqlite3
from statistics import median
from threading import Lock
from typing import TYPE_CHECKING, Literal

from fastapi import APIRouter, HTTPException
from pydantic import BaseModel, ConfigDict, Field, model_validator
from rdkit import Chem
from rdkit.Chem import rdDepictor

from .draw import _row, product_molecule

if TYPE_CHECKING:
    from reagent_poc.library import ReagentReport
    from reagent_poc.similarity import SimilarityEngine
    from reagent_poc.workbench import ReviewBoard


_SCREEN_WARNING = (
    "The local Roche screen is missing or could not be verified. "
    "Structural comparisons remain available."
)


class _Body(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True, str_max_length=512)


class _Lookup(_Body):
    query: str = Field(default="", max_length=1024)
    scope: str = ""
    cas: str = ""
    smiles: str = Field(default="", max_length=12000)
    mfcd: str = ""
    supplier: str = ""
    stock: bool = False
    ligand: str = ""


class _Search(_Body):
    text: str = ""
    role: str = ""
    offset: int = Field(default=0, ge=0)
    limit: int = Field(default=20, ge=1, le=100)
    stock: bool = False


class _Precedents(_Body):
    query: str = Field(min_length=1, max_length=1024)
    reactant: str = Field(default="", max_length=4096)
    limit: int = Field(default=3, ge=1, le=20)


class _Neighbors(_Body):
    query: str = Field(min_length=1, max_length=1024)
    role: str = ""
    sort: str = "structure"
    linked_only: bool = False
    limit: int = Field(default=10, ge=1, le=25)
    minimum_experiments: int | None = Field(default=None, ge=1)


class _HteContexts(_Body):
    query: str = Field(min_length=1, max_length=1024)
    role: str = ""
    precursor: str = ""
    reaction_smiles: str = Field(default="", max_length=4096, pattern=r"^$|\S")


class _ReactionPanel(_HteContexts):
    frequency_fallback: bool = False
    reaction_smiles: str = Field(min_length=1, max_length=4096, pattern=r"\S")
    budget: int = Field(default=4, ge=1, le=96)
    sourcing: str = "all"
    exclude: list[str] = Field(default_factory=list, max_length=200)


class _Hte(_HteContexts):
    reaction: str = Field(default="", pattern=r"^$|\S")
    partners: list[str] = Field(default_factory=list, min_length=2, max_length=2)
    catalyst: str = Field(default="", pattern=r"^$|\S")
    ligand: str = Field(default="", pattern=r"^$|\S")
    budget: int = Field(default=8, ge=1, le=96)
    objective: Literal["balanced", "performance", "exploration", "frequency"] = "balanced"
    sourcing: str = "all"
    minimum_experiments: int = Field(default=3, ge=1)
    exclude: list[str] = Field(default_factory=list, max_length=200)

    @model_validator(mode="after")
    def _context(self) -> _Hte:
        if bool(self.reaction) != bool(self.partners) or any(
            not label.strip() for label in self.partners
        ):
            raise ValueError("Provide the source reaction and both partner labels together.")
        if (self.catalyst or self.ligand) and not self.reaction:
            raise ValueError("A fixed system requires a source reaction and both partner labels.")
        return self


class _Products(_Body):
    text: str = ""
    role: str = ""
    supplier: str = ""
    form: str = ""


class _Ligand(_Body):
    ligand: str = Field(min_length=1)


class _Compare(_Ligand):
    reaction: str = Field(min_length=1)
    partners: list[str] = Field(min_length=2, max_length=2)
    form: str | None = None


class _Queue(_Body):
    scope: str = ""
    role: str = ""
    kind: str = ""
    state: str = "pending"
    text: str = ""
    offset: int = Field(default=0, ge=0)
    limit: int = Field(default=30, ge=1, le=100)


class _Decision(_Body):
    revision: str
    id: str
    verdict: str
    reviewer: str = Field(max_length=120)
    evidence: str = Field(max_length=2000)
    substance_id: str = ""
    product: dict[str, str] | None = None


def _spacing(mol: Chem.Mol) -> float:
    """Measure closest atom separation in units of the median drawn bond."""
    if not mol.GetNumBonds():
        return float("inf")
    points = mol.GetConformer().GetPositions()
    length = median(
        dist(points[b.GetBeginAtomIdx()], points[b.GetEndAtomIdx()])
        for b in mol.GetBonds()
    )
    nearest = min(dist(a, b) for a, b in combinations(points, 2))
    return nearest / length if length else 0.0


def _layout(mol: Chem.Mol) -> None:
    """Retry crowded layouts locally, copying only improved drawing coordinates."""
    rdDepictor.Compute2DCoords(mol, forceRDKit=True)
    spacing = _spacing(mol)
    # Bulky biaryl ligands can place entire rings on top of each other.
    if spacing < 0.5:
        from rdkit.Chem import rdCoordGen

        alternate = Chem.Mol(mol)
        params = rdCoordGen.CoordGenParams()
        params.minimizerPrecision = params.sketcherStandardPrecision
        rdCoordGen.AddCoords(alternate, params)
        rdDepictor.NormalizeDepiction(alternate)
        if _spacing(alternate) > spacing:
            mol.RemoveAllConformers()
            mol.AddConformer(alternate.GetConformer())
    rdDepictor.StraightenDepiction(mol)


def _illustration(smiles: str | None) -> str:
    """Render the registered structure, retaining salt and hydrate components."""
    if not smiles or smiles.count(".") >= 24:
        return ""
    try:
        molecules = [product_molecule(part) for part in smiles.split(".")]
        for mol in molecules:
            _layout(mol)
        row = _row(molecules, 26, False)
    except (ImportError, ValueError, RuntimeError):
        return ""
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" '
        f'viewBox="-6 {-row.height / 2 - 6} {row.width + 12} {row.height + 12}">'
        f"{row.svg}</svg>"
    )


def _display_check(check: dict) -> dict:
    """Illustrate both complete graphs without changing the saved evidence."""
    if not check.get("source"):
        return check
    supplier = check["source_smiles"]
    registry = check["registry_smiles"]
    return dict(
        check,
        supplier_svg=_illustration(supplier),
        registry_svg=_illustration(registry) if supplier != registry else "",
    )


class _Workspace:
    """Defer optional imports and all snapshot reads until the first request."""

    def __init__(self) -> None:
        import reagent_poc
        from condition_registry import load_condition_vocabulary
        from reagent_poc.enrich import CatalogStore
        from reagent_poc.products import FORMS
        from reagent_poc.source import DEFAULT_SOURCE

        self.domain = reagent_poc
        self.store = CatalogStore()
        self.library = reagent_poc.ReagentLibrary()
        self.catalog = reagent_poc.load_catalog()
        self.source = DEFAULT_SOURCE
        self.roles = sorted(load_condition_vocabulary().role_ids)
        self.forms = FORMS
        self._engine: SimilarityEngine | None = None
        self._engine_lock = Lock()

    def comparisons(self) -> SimilarityEngine:
        """Share a verified screen only for the currently published decisions."""
        board = self.board()
        with self._engine_lock:
            if (
                self._engine is None
                or self._engine.board is not board
                or self._engine.source != self.source
            ):
                self._engine = self.domain.SimilarityEngine(
                    board.library if board else self.library, board=board, source=self.source
                )
            return self._engine

    def board(self, *, required: bool = False) -> ReviewBoard | None:
        """A missing or stale local build must not disable base catalog lookup."""
        try:
            board = self.store.current()
        except (ValueError, KeyError, OSError, sqlite3.Error) as exc:
            if required:
                raise HTTPException(
                    503,
                    "Rebuild the local catalog with python -m reagent_poc.enrich build.",
                ) from exc
            return None
        if required and board is None:
            raise HTTPException(
                503,
                "Run python -m reagent_poc.demand then python -m reagent_poc.enrich build.",
            )
        return board

    def panel_ligand(self, report: ReagentReport) -> str:
        """Only navigate to a free or bound ligand via a resolved identity."""
        sid = report.identity.substance_id
        if not sid:
            return ""
        ligand_ids = {
            form.ligand_id
            for form in report.bound_forms
            if form.substance_id == sid and form.ligand_id
        }
        names = [
            item.name
            for item in self.catalog.ligands
            if item.substance_id == sid or item.substance_id in ligand_ids
        ]
        return names[0] if len(names) == 1 else ""


def reagent_router(review_home: Path | None = None) -> APIRouter:
    """Keep synchronous reagent work off the event loop and pilot database thread."""
    router = APIRouter(prefix="/api/reagents")
    lock = Lock()
    workspace: _Workspace | None = None

    def session() -> _Workspace:
        nonlocal workspace
        with lock:
            if workspace is None:
                try:
                    workspace = _Workspace()
                    if review_home is not None:
                        from reagent_poc.enrich import CatalogStore

                        workspace.store = CatalogStore(review_home)
                except (
                    ImportError,
                    OSError,
                    KeyError,
                    ValueError,
                    RuntimeError,
                ) as exc:
                    raise HTTPException(
                        503,
                        "Reagents are unavailable. Check the local catalog and "
                        "requirements-web.txt dependencies.",
                    ) from exc
            return workspace

    @router.post("/coverage")
    def coverage(payload: _Body) -> dict:
        try:
            return session().board(required=True).coverage()
        except HTTPException as error:
            return {"ready": False, "message": error.detail}

    @router.post("/queue")
    def queue(payload: _Queue) -> dict:
        page = session().board(required=True).queue(**payload.model_dump())
        for item in page["items"]:
            if item.get("supplier_check"):
                item["supplier_check"] = _display_check(item["supplier_check"])
        return page

    @router.post("/decide")
    def decide(payload: _Decision) -> dict:
        data = session()
        from reagent_poc.enrich import StaleReview

        try:
            return data.store.decide(**payload.model_dump())
        except StaleReview as exc:
            raise HTTPException(409, str(exc)) from exc
        except (sqlite3.Error, OSError) as exc:
            raise HTTPException(
                503, "Cannot write to the local review database."
            ) from exc

    @router.post("/lookup")
    def lookup(payload: _Lookup) -> dict:
        if not any(
            v.strip()
            for v in (payload.query, payload.cas, payload.smiles, payload.mfcd)
        ):
            raise ValueError(
                "Provide a reagent name, supplier code, CAS, MFCD or SMILES."
            )
        data = session()
        board = data.board()
        library = board.library if board else data.library
        report = library.lookup(**payload.model_dump(exclude={"ligand"}))
        result = asdict(report)
        sid = report.identity.substance_id
        result["supplier_leads"] = board.offers(sid) if board and sid else []
        result["pending_products"] = (
            board.pending_products(sid) if board and sid else []
        )
        result["supplier_checks"] = (
            [_display_check(c) for c in board.supplier_checks(sid)] if board and sid else []
        )
        result["svg"] = _illustration(
            report.substance.smiles if report.substance else None
        )
        result["panel_ligand"] = data.panel_ligand(report)
        result["similarity_roles"] = data.domain.similarity_roles(report)
        result["precedents_available"] = bool(board and sid and report.substance
                                                and not report.substance.caution)
        options = data.domain.hte_options(report, library)
        result["hte_options"] = asdict(options) if options else None
        if payload.ligand.strip():
            other = library.lookup(payload.ligand, scope=payload.scope)
            result["ligand_observation"] = asdict(
                data.domain.ligand_observation(report, other)
            )
        return result

    @router.post("/reaction-panel")
    def reaction_panel(payload: _ReactionPanel) -> dict:
        data = session()
        proposal = data.domain.reaction_panel(
            engine=data.comparisons(), exclude=tuple(payload.exclude),
            **payload.model_dump(exclude={"exclude"}),
        )
        return {**asdict(proposal), "csv": data.domain.reaction_panel_csv(proposal)}

    @router.post("/hte-contexts")
    def hte_contexts(payload: _HteContexts) -> dict:
        data = session()
        return asdict(
            data.domain.panel_contexts(engine=data.comparisons(), **payload.model_dump())
        )

    @router.post("/hte")
    def hte(payload: _Hte) -> dict:
        data = session()
        panel = data.domain.design_panel(
            engine=data.comparisons(),
            partners=tuple(payload.partners),
            **payload.model_dump(exclude={"partners"}),
        )
        result = asdict(panel)
        result["csv"] = data.domain.panel_csv(panel)
        for well in result["wells"]:
            svg = _illustration(well["material"]["smiles"])
            kind = "material"
            if not svg and well["ligand"]:
                svg = _illustration(well["ligand"]["smiles"])
                kind = "ligand"
            well.update(svg=svg, svg_kind=kind if svg else "")
        return result

    @router.post("/precedents")
    def precedents(payload: _Precedents) -> dict:
        data = session()
        return asdict(data.domain.reported_uses(
            board=data.board(required=True), **payload.model_dump()
        ))

    @router.post("/neighbors")
    def neighbors(payload: _Neighbors) -> dict:
        data = session()
        engine = data.comparisons()
        result = asdict(engine.neighbors(**payload.model_dump()))
        result["precedents_available"] = data.board() is not None
        for material in (result["anchor"], *result["neighbors"]):
            material["svg"] = _illustration(material["smiles"])
        return result

    @router.post("/search")
    def search(payload: _Search) -> dict:
        data = session()
        board = data.board()
        library = board.library if board else data.library
        params = dict(text=payload.text, role=payload.role)
        # The registry caps each call at 100. Only a full last page needs a probe.
        hits = library.search(
            **params,
            stock=payload.stock,
            offset=payload.offset,
            limit=min(100, payload.limit + 1),
        )
        more = len(hits) > payload.limit
        if len(hits) == payload.limit == 100:
            more = bool(library.search(**params, offset=payload.offset + 100, limit=1))
        return {"hits": [asdict(h) for h in hits[: payload.limit]], "has_more": more}

    @router.post("/products")
    def products(payload: _Products) -> dict:
        data = session()
        board = data.board()
        library = board.library if board else data.library
        matches = library.products(**payload.model_dump())
        return {
            "listings": [asdict(e) for e in matches],
            "suppliers": sorted({e.product.supplier for e in library.listings}),
            "roles": data.roles,
            "forms": data.forms,
        }

    @router.post("/ligand")
    def ligand(payload: _Ligand) -> dict:
        data = session()
        anchor = data.catalog.get(payload.ligand)
        result = {
            "neighbors": [
                asdict(n) for n in data.domain.structural_neighbors(anchor.name)
            ],
            "forms": [form for form, _ in anchor.forms],
            "contexts": [],
        }
        try:
            counts = data.domain.available_contexts(anchor.name, path=data.source)
        except (OSError, ValueError):
            result["warning"] = _SCREEN_WARNING
        else:
            result["contexts"] = [
                {**asdict(context), "anchor_wells": count}
                for context, count in sorted(
                    counts.items(),
                    key=lambda x: (-x[1], x[0].reaction, x[0].partners),
                )
            ]
        return result

    @router.post("/compare")
    def compare(payload: _Compare) -> dict:
        data = session()
        anchor = data.catalog.get(payload.ligand)
        if not data.source.is_file():
            raise HTTPException(503, _SCREEN_WARNING)
        try:
            report = data.domain.compare_ligands(
                anchor.name,
                reaction=payload.reaction,
                partners=tuple(payload.partners),
                form=payload.form or None,
                path=data.source,
            )
        except OSError as exc:
            raise HTTPException(503, _SCREEN_WARNING) from exc
        # Bound the nested records before serialization, retaining all statistics.
        rows = tuple(
            replace(row, evidence=row.evidence[:3]) for row in report.comparisons
        )
        return asdict(replace(report, comparisons=rows))

    return router
