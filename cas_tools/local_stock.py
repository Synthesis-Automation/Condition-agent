"""Audit local stocking-list names and compile exact material records."""

from __future__ import annotations

import csv
import re
import tempfile
from uuid import uuid4
from collections import Counter, defaultdict
from dataclasses import dataclass, replace
from pathlib import Path

from rdkit import rdBase

from condition_registry.normalization import normalize_chemical_name

from .commercial_stock import commercial_stock_rows
from .molecule_index import MoleculeIndexBuildReport, build_canonical_molecule_index
from .stock_check import stock_identity


_INPUT_COLUMNS = ("序号", "名称", "物料.规格型号", "CAS", "SMILES")
_GENERIC_NAMES = frozenset({
    "materialname", "material", "compound", "chemical", "reagent", "unnamed",
    "unknown", "n/a", "na", "none", "null", "-", "—", "/", "物料", "化合物",
    "试剂", "未命名", "未知", "无", "其他",
})
_PROVENANCE_COLUMNS = (
    "material_id", "name", "original_name", "name_status", "name_issue",
    "name_source_material_id", "specification", "cas", "source_row",
)


@dataclass(frozen=True)
class LocalStockBuildReport:
    """Local index build statistics and outcomes of the name review."""

    index: MoleculeIndexBuildReport
    cleaned_csv: str
    name_status_counts: dict[str, int]
    structure_issue_counts: dict[str, int]
    commercial_structures: int
    overlapping_structures: int
    commercial_records_held: dict[str, str]


def build_local_stock(
    source: str | Path, destination: str | Path, cleaned_csv: str | Path,
) -> LocalStockBuildReport:
    """Keep source labels and recover names only from unambiguous exact peers."""
    source, destination, cleaned_csv = Path(source), Path(destination), Path(cleaned_csv)
    if len({path.resolve() for path in (source, destination, cleaned_csv)}) != 3:
        raise ValueError("The raw CSV, cleaned CSV and index must be different files")
    _, name_column, spec_column, cas_column, smiles_column = _INPUT_COLUMNS
    rows = []
    seen_ids = set()
    forms_by_name: dict[str, set[str]] = defaultdict(set)
    with source.open(encoding="utf-8-sig", newline="") as handle, rdBase.BlockLogs():
        reader = csv.DictReader(handle)
        if not set(_INPUT_COLUMNS).issubset(reader.fieldnames or ()):
            raise ValueError(f"Local stock CSV requires columns: {', '.join(_INPUT_COLUMNS)}")
        for number, row in enumerate(reader, 2):
            if not any(row.values()):
                continue
            if None in row or any(row[key] is None for key in _INPUT_COLUMNS):
                raise ValueError(f"Malformed local stock CSV record {number}")
            material_id = row[_INPUT_COLUMNS[0]].strip()
            if not material_id or material_id in seen_ids:
                raise ValueError(f"Missing or duplicate material ID in record {number}")
            seen_ids.add(material_id)
            raw_smiles = row[smiles_column].strip()
            identity, structure_issue = stock_identity(raw_smiles)
            form = identity.canonical_smiles if identity else ""
            original_name = row[name_column]
            name = " ".join(original_name.split())
            if form and name:
                forms_by_name[normalize_chemical_name(name)].add(form)
            rows.append(dict(
                material_id=material_id, original_name=original_name, name=name,
                specification=row[spec_column].strip(), cas=row[cas_column].strip(),
                original_smiles=raw_smiles, canonical_smiles=form, source_row=str(number),
                structure_issue=structure_issue or "",
            ))
    if not rows:
        raise ValueError("Local stock CSV contains no material records")

    candidates: dict[tuple[str, str], dict[str, tuple[str, str]]] = defaultdict(dict)
    for row in rows:
        name, form = normalize_chemical_name(row["name"]), row["canonical_smiles"]
        if not name:
            row["name_issue"] = "missing_name"
        elif name in _GENERIC_NAMES or re.fullmatch(r"[\d\s-]+", name):
            row["name_issue"] = "generic_name"
        elif len(forms_by_name[name]) > 1:
            row["name_issue"] = "shared_by_distinct_structures"
        else:
            row["name_issue"] = ""
            if form and row["cas"]:
                candidates[form, row["cas"]].setdefault(
                    name, (row["name"], row["material_id"])
                )

    for row in rows:
        row["name_source_material_id"] = ""
        if not row["name_issue"]:
            row["name_status"] = "as_listed"
            continue
        peers = candidates.get((row["canonical_smiles"], row["cas"]), {})
        if len(peers) == 1:
            row["name"], row["name_source_material_id"] = next(iter(peers.values()))
            row["name_status"] = "recovered_from_matching_record"
        else:
            row["name"] = f"Material {row['material_id']}"
            row["name_status"] = "needs_review"

    if not any(row["canonical_smiles"] for row in rows):
        raise ValueError("Local stock CSV contains no indexable structures")
    cleaned_csv.parent.mkdir(parents=True, exist_ok=True)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        dir=cleaned_csv.parent, suffix=".csv", delete=False,
        mode="w", encoding="utf-8-sig", newline="",
    ) as handle:
        temporary = Path(handle.name)
    # Windows retains the creating directory's ACL on rename. Publish an index
    # built beside its destination; keep intermediate source rows in private staging.
    staged_index = destination.with_name(f".{destination.name}.{uuid4().hex}.tmp")
    try:
        with temporary.open("w", encoding="utf-8-sig", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=(
                *_PROVENANCE_COLUMNS, "original_smiles", "canonical_smiles", "structure_issue",
            ))
            writer.writeheader()
            writer.writerows(rows)
        with tempfile.TemporaryDirectory(dir=destination.parent) as staging:
            commercial, held = commercial_stock_rows()
            local_forms = {row["canonical_smiles"] for row in rows if row["canonical_smiles"]}
            commercial_forms = {row["canonical_smiles"] for row in commercial}
            columns = (*_PROVENANCE_COLUMNS, "source_kind", "substance_id",
                       "aliases_json", "policy_version", "registry_file")
            combined = Path(staging) / "level_one.csv"
            with combined.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=(*columns, "canonical_smiles"),
                                        extrasaction="ignore")
                writer.writeheader()
                writer.writerows(dict(row, source_kind="local") for row in rows if row["canonical_smiles"])
                writer.writerows(commercial)
            index = build_canonical_molecule_index(
                combined, staged_index, smiles_column="canonical_smiles",
                provenance_columns=columns, source_provenance=source,
            )
            temporary.replace(cleaned_csv)
            staged_index.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)
        staged_index.unlink(missing_ok=True)
    return LocalStockBuildReport(
        replace(index, output_path=str(destination.resolve())), str(cleaned_csv.resolve()),
        dict(Counter(row["name_status"] for row in rows)),
        dict(Counter(row["structure_issue"] for row in rows if row["structure_issue"])),
        len(commercial_forms), len(local_forms & commercial_forms), held,
    )
