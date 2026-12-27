"""Compare supplier observations with proposals without granting review or stock."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from datetime import date
import json
from pathlib import Path
import re
from urllib.parse import urlsplit

from rdkit import Chem, rdBase

from condition_registry import get_registry
from condition_registry.normalization import normalize_cas

from .graph_checks import graph_warning, identity_conflict, source_graph_review
from .products import FORMS

EVIDENCE = Path(__file__).with_name("supplier_evidence.v1.json")
SOURCE_VERSION = "supplier_evidence.v1"
CHECK_VERSION = "supplier_check.v1"
_EXACT = {"complex", "substance", "hydrate"}


@dataclass(frozen=True)
class SupplierObservation:
    """Dated facts from a specific listing, separate from the proposed mapping."""

    supplier: str
    code: str
    url: str
    source_url: str
    as_of: str
    name: str
    cas: str
    form: str
    details: str
    smiles: str
    inchikey: str
    issues: tuple[str, ...]
    inchi: str = ""
    source_code: str = ""
    mfcd: str = ""

    def __post_init__(self) -> None:
        for field, value in asdict(self).items():
            if field == "issues":
                if not isinstance(value, tuple) or not all(
                    isinstance(x, str) and x.strip() for x in value
                ):
                    raise ValueError("Invalid supplier notes")
            elif (
                not isinstance(value, str)
                or value != value.strip()
                or (
                    not value
                    and field
                    not in {"cas", "smiles", "inchikey", "inchi", "source_code", "mfcd"}
                )
            ):
                raise ValueError(f"Invalid supplier evidence field {field}")
        for url in (self.url, self.source_url):
            parsed = urlsplit(url)
            if (
                parsed.scheme != "https"
                or not parsed.hostname
                or parsed.username
                or parsed.password
                or any(c.isspace() for c in url)
            ):
                raise ValueError("Expected HTTPS supplier evidence")
        if self.form not in (*FORMS, "mixture", "unknown"):
            raise ValueError("Unknown supplier form")
        if self.cas and normalize_cas(self.cas) != self.cas:
            raise ValueError("Invalid supplier CAS")
        if self.mfcd and not re.fullmatch(r"MFCD[0-9]{8}", self.mfcd):
            raise ValueError("Invalid supplier MFCD")
        if self.inchikey and not re.fullmatch(
            r"[A-Z]{14}-[A-Z]{10}-[A-Z]", self.inchikey
        ):
            raise ValueError("Invalid supplier InChIKey")
        if date.fromisoformat(self.as_of) > date.today():
            raise ValueError("Future supplier observation")


def _unique_fields(pairs: list[tuple[str, object]]) -> dict:
    if len(dict(pairs)) != len(pairs):
        raise ValueError("Duplicate supplier evidence field")
    return dict(pairs)


def load_evidence(path: Path) -> dict[tuple[str, str], SupplierObservation]:
    """Require one unambiguous observation per supplier and catalog number."""
    data = json.loads(path.read_text("utf-8-sig"), object_pairs_hook=_unique_fields)
    if (
        not isinstance(data, dict)
        or data.get("version") != SOURCE_VERSION
        or not isinstance(data.get("records"), list)
        or not data["records"]
    ):
        raise ValueError("Expected a nonempty supplier_evidence.v1 snapshot")
    observations = {}
    for i, record in enumerate(data["records"], 1):
        try:
            if not isinstance(record, dict) or not isinstance(
                record.get("issues"), list
            ):
                raise ValueError("Invalid observation")
            source = SupplierObservation(**dict(record, issues=tuple(record["issues"])))
        except (ValueError, TypeError) as exc:
            raise ValueError(f"Invalid supplier evidence row {i}: {exc}") from exc
        key = source.supplier.casefold(), source.code
        if key in observations:
            raise ValueError(f"Duplicate supplier evidence for {key}")
        observations[key] = source
    return observations


def _same_listing(source: SupplierObservation, product: dict) -> bool:
    """Permit locale changes only on a known supplier's product path."""
    proposed, observed = urlsplit(product["url"]), urlsplit(source.source_url)
    if source.url != product["url"] or proposed.netloc != observed.netloc:
        return False
    if source.supplier in {"Sigma-Aldrich", "Ambeed via Sigma-Aldrich"}:
        host, marker = "www.sigmaaldrich.com", "/product/"
    elif source.supplier == "TCI":
        host, marker = "www.tcichemicals.com", "/p/"
    else:
        return source.url == source.source_url
    path = proposed.path.partition(marker)[2]
    return (
        proposed.hostname == host
        and bool(path)
        and path == observed.path.partition(marker)[2]
        and path.rsplit("/", 1)[-1].casefold() == source.code.casefold()
    )


def _source_graph(source: SupplierObservation, conflicts: list[str]) -> str:
    """Preserve salts, isotope, charge and stereo. A key alone is insufficient."""
    with rdBase.BlockLogs():
        params = Chem.SmilesParserParams()
        params.parseName = False
        params.allowCXSMILES = False
        mol = None
        if source.smiles:
            mol = Chem.MolFromSmiles(source.smiles, params)
        elif source.inchi:
            mol = Chem.MolFromInchi(source.inchi)
        else:
            return ""
        if not mol or not mol.GetNumAtoms():
            conflicts.append("Invalid supplier structure")
            return ""
        if source.inchi and Chem.MolToInchi(mol) != source.inchi:
            conflicts.append("Supplier InChI does not reproduce the structure")
        if source.inchikey and Chem.MolToInchiKey(mol) != source.inchikey:
            conflicts.append("Supplier InChIKey disagrees with the structure")
        for atom in mol.GetAtoms():
            atom.SetAtomMapNum(0)
        if any(
            not a.GetAtomicNum() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()
        ):
            conflicts.append("Unspecified atoms or radical fragments require review")
        if Chem.GetFormalCharge(mol):
            conflicts.append("Supplier graph has a net charge")
        return Chem.MolToSmiles(mol, isomericSmiles=True)


def check_listing(
    item: dict, material: dict, source: SupplierObservation | None
) -> dict:
    """Corroboration requires agreement on SKU, CAS, form and complete graph."""
    product = item["product"]
    sid = item["substance_id"]
    result = dict(
        supplier=product["supplier"],
        code=product["code"],
        substance_id=sid,
        schema_version=CHECK_VERSION,
        registry_smiles=material.get("canonical_smiles"),
    )
    if source is None:
        return dict(result, status="unchecked", findings=[], source=None)
    conflicts: list[str] = []
    missing: list[str] = []
    if (
        source.supplier.casefold() != product["supplier"].casefold()
        or source.code != product["code"]
        or not _same_listing(source, product)
    ):
        conflicts.append("Supplier or product URL differs from the proposed SKU")
    if source.source_code and source.source_code != product["code"]:
        missing.append("Confirm the displayed catalog number against the URL")
    if source.as_of < product["as_of"]:
        missing.append("Source predates the proposal")
    if source.form == "unknown":
        missing.append("Supplier form unavailable")
    elif source.form != product["form"] or source.form not in _EXACT:
        conflicts.append("Supplier form differs or requires composition review")
    if not source.cas:
        missing.append("Supplier CAS unavailable")
    elif source.cas != product["cas"] or source.cas != material["cas"]:
        conflicts.append("Supplier CAS differs from the proposal or registry")
    registry = get_registry()
    if source.mfcd:
        mdl = registry.resolve_identifier(source.mfcd, identifier_type="database_id")
        if mdl.substance and mdl.substance.substance_id != sid:
            conflicts.append("Supplier MDL number identifies a different material")
        elif not mdl.substance:
            missing.append("Supplier MDL number needs an independent identity check")
    name = registry.resolve_identifier(source.name, identifier_type="name")
    if (
        name.substance
        and name.substance.substance_id != sid
        or (name.candidates and sid not in name.candidates and not name.substance)
    ):
        conflicts.append("Supplier name points to a different material")
    elif not name.substance:
        missing.append("Supplier name needs an independent identity check")
    if identity_conflict(sid, material["name"]):
        conflicts.append("Disputed registry identity")
    graph = _source_graph(source, conflicts)
    if not graph:
        missing.append("Supplier structure unavailable")
    if not result["registry_smiles"]:
        missing.append("Complete registry structure unavailable")
    if material["status"] in {
        "disputed_graph",
        "ambiguous_graph",
        "incomplete_graph",
        "invalid_graph",
    }:
        conflicts.append("Registry graph is disputed, ambiguous or incomplete")
    if graph:
        if graph_warning(sid, graph) or source_graph_review(graph):
            conflicts.append("Supplier graph is under review")
        if result["registry_smiles"] and graph != result["registry_smiles"]:
            conflicts.append("Complete supplier and registry graphs differ")
        hydrated = "." in graph and "O" in graph.split(".")
        if hydrated != (source.form == "hydrate"):
            conflicts.append("Hydrate form and water components disagree")
    return dict(
        result,
        status="hold" if conflicts else "incomplete" if missing else "corroborated",
        findings=conflicts + missing,
        source=asdict(source),
        source_smiles=graph,
    )


def supplier_checks(
    proposals: list[dict], materials: list[dict], path: Path
) -> list[dict]:
    """Evaluate every eligible proposal, retaining unchecked and adverse evidence."""
    records = load_evidence(EVIDENCE)
    if path.resolve() != EVIDENCE.resolve():
        for key, source in load_evidence(path).items():
            saved = records.get(key)
            if saved and saved != source and source.as_of <= saved.as_of:
                raise ValueError(f"Conflicting or older supplier observation for {key}")
            records[key] = source
    by_id = {m["substance_id"]: m for m in materials}
    checks = []
    for item in proposals:
        product = item["product"]
        if (
            item["status"] != "linked"
            or item["collision"]
            or product["form"] not in _EXACT
        ):
            continue
        key = product["supplier"].casefold(), product["code"]
        checks.append(
            check_listing(item, by_id[item["substance_id"]], records.get(key))
        )
    return checks
