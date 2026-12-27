"""Use synthetic visible page text to exercise offline product capture."""

import json
from pathlib import Path

import pytest

from reagent_poc.supplier_import import main, read_evidence


_RECORD = {
    "file": "pages/ethanol.txt",
    "code": "TEST42",
    "url": "https://www.sigmaaldrich.com/GB/en/product/sigald/test42",
    "as_of": "2026-12-27",
    "form": "substance",
    "details": "Anhydrous liquid, ≥99%.",
}
_PAGE = """Products
TEST42
Skip To
Properties
Description
Compare Similar Items
TEST42
Share
Ethanol
≥99%
Select a Size
TEST42-100ML
About This Item
CAS Number:
64-17-5
Properties
Product Name
Ethanol, ≥99%
SMILES string
OCC
InChI key
LFQSCWFLJHTTHZ-UHFFFAOYSA-N
Compare Similar Items
This Item
OTHER98
CAS Number: 67-56-1
SMILES string
CO
InChI key
OKKJLVBELUTLKV-UHFFFAOYSA-N
"""


def _save(directory: Path, page: str = _PAGE, *records: dict) -> Path:
    capture = directory / _RECORD["file"]
    capture.parent.mkdir()
    capture.write_text(page, encoding="utf-8-sig")
    manifest = directory / "manifest.json"
    manifest.write_text(
        json.dumps({"version": "supplier_pages.v1", "records": records or [_RECORD]}),
        encoding="utf-8",
    )
    return manifest


def test_import_retains_source_spelling_and_refuses_overwrite(tmp_path: Path) -> None:
    manifest = _save(tmp_path)
    output = tmp_path / "out" / "evidence.json"
    args = [str(manifest), "--output", str(output)]
    main(args)
    expected = {
        "version": "supplier_evidence.v1",
        "records": [
            {
                **{k: v for k, v in _RECORD.items() if k != "file"},
                "supplier": "Sigma-Aldrich",
                "source_url": _RECORD["url"],
                "name": "Ethanol",
                "cas": "64-17-5",
                "smiles": "OCC",
                "inchikey": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
                "issues": [],
            }
        ],
    }
    assert json.loads(output.read_text("utf-8")) == read_evidence(manifest) == expected
    output.write_text("existing work", encoding="utf-8")
    with pytest.raises(SystemExit, match="2"):
        main(args)
    assert output.read_text("utf-8") == "existing work"


def test_optional_key_is_never_filled_from_comparison_or_inferred(
    tmp_path: Path,
) -> None:
    page = _PAGE.replace("InChI key\nLFQSCWFLJHTTHZ-UHFFFAOYSA-N\n", "")
    page = page.replace("SMILES string\nOCC", "SMILES: OCC")
    row = dict(_RECORD, form="solution", issues=["Check concentration."])
    result = read_evidence(_save(tmp_path, page, row))["records"][0]
    assert result["inchikey"] == ""
    assert result["form"] == "solution"
    assert result["issues"] == row["issues"]


def test_optional_mdl_number_belongs_to_the_primary_listing(tmp_path: Path) -> None:
    page = _PAGE.replace("64-17-5", "64-17-5\nMDL number:\nMFCD00003568")
    assert read_evidence(_save(tmp_path, page))["records"][0]["mfcd"] == "MFCD00003568"


@pytest.mark.parametrize(
    "old,new",
    [
        ("TEST42\nShare", "WRONG\nShare"),
        ("TEST42\nShare", "Share"),
        ("TEST42\nShare", "About This Item\nCompare Similar Items\nTEST42\nShare"),
        ("Share\nEthanol", "Share"),
        ("Share\nEthanol", "Share\nMethanol"),
        ("Select a Size", "Product Number: OTHER98"),
        ("About This Item", "Compare Similar Items"),
        ("CAS Number:\n64-17-5", ""),
        ("64-17-5", "64-17-6"),
        ("64-17-5", "64-17-5\nCAS Number: 67-56-1"),
        ("Product Name", "CAS Number: 67-56-1\nProduct Name"),
        ("Select a Size", "SMILES string: CO"),
        ("SMILES string\nOCC", ""),
        ("OCC", "OCC extra"),
        ("OCC", "C1"),
        ("OCC", "OCC\nSMILES: CO"),
        ("OCC", "CO"),
        ("LFQSCWFLJHTTHZ-UHFFFAOYSA-N", "invalid"),
        ("SMILES string", "Description\nSMILES string"),
        ("SMILES string", "Compare Similar Items\nSMILES string"),
        ("SMILES string", "This Item\nSMILES string"),
    ],
)
def test_require_consistent_identifiers_in_primary_section(
    tmp_path: Path, old: str, new: str
) -> None:
    with pytest.raises(ValueError, match="Record 1"):
        read_evidence(_save(tmp_path, _PAGE.replace(old, new, 1)))


@pytest.mark.parametrize(
    "patch",
    [
        {"url": "https://www.sigmaaldrich.com.example.com/US/en/product/a/test42"},
        {"url": _RECORD["url"].replace("https:", "http:")},
        {"url": _RECORD["url"] + "?sku=test42"},
        {"url": _RECORD["url"] + "0"},
        {"url": _RECORD["url"].replace("/product/", "/search/")},
        {"url": _RECORD["url"].replace("/sigald/", "/ambeedinc/")},
        {"code": 42},
        {"as_of": "2026-02-29"},
        {"form": "guess"},
        {"details": " "},
        {"issues": "Check water"},
        {"issues": [None]},
        {"cas": "64-17-5"},
        {"file": "../pages/ethanol.txt"},
        {"file": "/pages/ethanol.txt"},
        {"file": "missing.txt"},
    ],
)
def test_reject_invalid_observer_metadata(tmp_path: Path, patch: dict) -> None:
    with pytest.raises(ValueError, match="Record 1"):
        read_evidence(_save(tmp_path, _PAGE, {**_RECORD, **patch}))


@pytest.mark.parametrize(
    "text",
    [
        "[]",
        '{"version":"supplier_pages.v1","records":[]}',
        '{"version":"supplier_pages.v2","records":[{}]}',
        '{"version":"supplier_pages.v1","records":[{"file":"a","file":"b"}]}',
        "invalid JSON",
    ],
)
def test_reject_invalid_manifest(tmp_path: Path, text: str) -> None:
    path = tmp_path / "manifest.json"
    path.write_text(text, encoding="utf-8")
    with pytest.raises(ValueError):
        read_evidence(path)


def test_duplicate_sku_fails_before_output(tmp_path: Path) -> None:
    other_locale = dict(_RECORD, url=_RECORD["url"].replace("/GB/", "/US/"))
    manifest = _save(tmp_path, _PAGE, _RECORD, other_locale)
    output = tmp_path / "evidence.json"
    with pytest.raises(SystemExit, match="2"):
        main([str(manifest), "--output", str(output)])
    assert not output.exists()


def test_utf8_required_for_saved_text(tmp_path: Path) -> None:
    manifest = _save(tmp_path)
    (tmp_path / _RECORD["file"]).write_bytes(b"\xff\xfe")
    with pytest.raises(ValueError, match="Record 1"):
        read_evidence(manifest)
