"""Convert saved English Sigma-Aldrich product text into offline review evidence."""

from __future__ import annotations

import argparse
from datetime import date
import json
from pathlib import Path, PureWindowsPath
import re
from typing import Any

from rdkit import Chem, rdBase

from condition_registry.normalization import normalize_cas
from .products import FORMS


# The same host sells third-party listings under other brand paths.
_URL = re.compile(
    r"https://www\.sigmaaldrich\.com/[A-Za-z]{2}/[A-Za-z]{2}/product/"
    r"(?:aldrich|sigma|sigald|sial|mm|supelco)/([A-Za-z0-9]+(?:-[A-Za-z0-9]+)*)/?"
)
_FIELDS = frozenset(("file", "code", "url", "as_of", "form", "details"))
_END = re.compile(
    r"^(?:description|compare|comparison|similar (?:items|products)|this item|"
    r"recommended products|related products|safety information|documentation)\b",
    re.I,
)


def _value(lines: list[str], label: str, *, optional: bool = False) -> str:
    """Read an exact heading with its value on the same line or the next."""
    pattern = re.compile(rf"(?:{label})(?:\s*[:\t]\s*(.*))?", re.I)
    values = set()
    for i, line in enumerate(lines):
        if match := pattern.fullmatch(line):
            values.add(match[1] or (lines[i + 1] if i + 1 < len(lines) else ""))
    if not values and optional:
        return ""
    if len(values) != 1 or "" in values:
        raise ValueError(f"Missing or conflicting {label}")
    return values.pop()


def _identifiers(text: str, code: str) -> dict[str, str]:
    """Require the SKU next to the product title and isolate its primary fields."""
    lines = [
        re.sub(r"^#{1,6}\s+", "", line.strip())
        for line in text.splitlines()
        if line.strip() not in ("", "\u200b")
    ]
    if "Share" not in lines:
        raise ValueError("Missing product title block")
    share = lines.index("Share")
    if (
        not share
        or lines[share - 1] != code
        or share + 1 >= len(lines)
        or "About This Item" in lines[:share]
    ):
        raise ValueError("Missing or conflicting page SKU")
    name = lines[share + 1]
    if not any(c.isalpha() for c in name) or re.match(
        r"^[≥≤<>~]?\d+(?:\.\d+)?\s*%", name
    ):
        raise ValueError("Missing product title")
    primary = []
    for line in lines[share + 2 :]:
        if _END.match(line):
            break
        primary.append(line)
    if (
        "Share" in primary
        or primary.count("About This Item") != 1
        or primary.count("Properties") != 1
        or primary.index("About This Item") >= primary.index("Properties")
    ):
        raise ValueError("Missing or ambiguous primary product section")
    sku = _value(primary, "SKU|Product Number", optional=True)
    if sku and sku != code:
        raise ValueError("Conflicting page SKU")
    properties = primary.index("Properties")
    about = primary[primary.index("About This Item") + 1 : properties]
    cas = _value(about, "CAS Number")
    if (
        not cas.isascii()
        or not normalize_cas(cas)
        or _value(primary, "CAS Number") != cas
    ):
        raise ValueError("Invalid CAS Number")
    props = primary[properties + 1 :]
    title = _value(primary, "Product Name", optional=True)
    if title and title != name and not title.startswith(name + ","):
        raise ValueError("Conflicting product names")
    smiles = _value(props, "SMILES(?: string)?")
    key = _value(props, "InChI ?key", optional=True)
    if (
        _value(primary, "SMILES(?: string)?") != smiles
        or _value(primary, "InChI ?key", optional=True) != key
    ):
        raise ValueError("Misplaced structure identifier")
    with rdBase.BlockLogs():
        mol = None if re.search(r"\s", smiles) else Chem.MolFromSmiles(smiles)
        if not mol or not mol.GetNumAtoms():
            raise ValueError("Invalid SMILES")
        if key and (
            not re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", key)
            or Chem.MolToInchiKey(mol) != key
        ):
            raise ValueError("Invalid InChIKey or conflict with page SMILES")
    result = {"name": name, "cas": cas, "smiles": smiles, "inchikey": key}
    mdl = _value(primary, "MDL number", optional=True)
    if mdl:
        if not re.fullmatch(r"MFCD[0-9]{8}", mdl) or _value(about, "MDL number") != mdl:
            raise ValueError("Invalid MDL number")
        result["mfcd"] = mdl
    return result


def _text(value: object) -> bool:
    return isinstance(value, str) and bool(value) and value == value.strip()


def _record(root: Path, row: dict[str, Any]) -> dict[str, Any]:
    if (
        not isinstance(row, dict)
        or row.keys() - _FIELDS - {"issues"}
        or not all(_text(row.get(field)) for field in _FIELDS)
    ):
        raise ValueError("Expected file, code, url, as_of, form and details")
    issues = row.get("issues", [])
    if not isinstance(issues, list) or not all(map(_text, issues)):
        raise ValueError("Expected an array of nonempty issues")
    url, code = row["url"], row["code"]
    match = _URL.fullmatch(url)
    if not match or match[1].upper() != code:
        raise ValueError("Expected a direct Sigma-Aldrich product URL matching the SKU")
    if row["form"] not in (*FORMS, "mixture", "unknown"):
        raise ValueError("Unsupported material form")
    if date.fromisoformat(row["as_of"]).isoformat() != row["as_of"]:
        raise ValueError("Expected YYYY-MM-DD")
    path = Path(row["file"])
    if path.anchor or PureWindowsPath(path).anchor or ".." in path.parts:
        raise ValueError("Expected a relative page path under the manifest directory")
    page = (root / path).resolve()
    if not page.is_relative_to(root) or not page.is_file():
        raise ValueError("Missing page or path outside manifest directory")
    return {
        "supplier": "Sigma-Aldrich",
        "code": code,
        "url": url,
        "source_url": url,
        "as_of": row["as_of"],
        **_identifiers(page.read_text(encoding="utf-8-sig"), code),
        "form": row["form"],
        "details": row["details"],
        "issues": issues,
    }


def _unique(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("Duplicate JSON field")
    return result


def read_evidence(manifest: Path) -> dict[str, Any]:
    """Validate all captures in manifest order without resolving or approving them."""
    data = json.loads(
        manifest.read_text(encoding="utf-8-sig"), object_pairs_hook=_unique
    )
    if (
        not isinstance(data, dict)
        or set(data) != {"version", "records"}
        or data["version"] != "supplier_pages.v1"
        or not isinstance(data["records"], list)
        or not data["records"]
    ):
        raise ValueError("Expected supplier_pages.v1 with nonempty records")
    root = manifest.resolve().parent
    records = []
    seen = set()
    for number, item in enumerate(data["records"], 1):
        try:
            row = _record(root, item)
            if row["code"] in seen:
                raise ValueError(f"Duplicate SKU {row['code']}")
        except (ValueError, OSError) as exc:
            raise ValueError(f"Record {number}: {exc}") from exc
        seen.add(row["code"])
        records.append(row)
    return {"version": "supplier_evidence.v1", "records": records}


def main(argv: list[str] | None = None) -> None:
    """Write a new evidence file only after the entire manifest passes."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        report = read_evidence(args.manifest)
        payload = (json.dumps(report, ensure_ascii=False, indent=2) + "\n").encode(
            "utf-8"
        )
        args.output.parent.mkdir(exist_ok=True, parents=True)
        with args.output.open("xb") as out:
            out.write(payload)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
