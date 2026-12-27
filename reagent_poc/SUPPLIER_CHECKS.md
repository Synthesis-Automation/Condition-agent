# Supplier verification and ligand structures

The v0.7 workbench checks dated supplier observations against the proposed
product and the condition registry. Open [Coverage](http://127.0.0.1:8017/#coverage)
and select a group under **Supplier checks**. In the review queue, open
**Compare supplier and registry** to see the supplier link, dates, identifiers,
form, drawings and limitations. The same check appears when identifying
a material with a pending proposal.

## What the status means

| Group | Evidence | Review action |
|---|---|---|
| Source matches | The product code, source URL, resolved name, CAS, form and complete graph agree. Any supplied MDL number and InChIKey also agree. | Confirm the formulation, grade, stereochemistry, package and intended use before approving. |
| On hold | There is a contradiction, a disputed identity or a structure requiring separate interpretation. | Inspect both drawings. Approval of that SKU is blocked while the discrepancy is open. Correct the source data or supply a different supported listing. |
| Incomplete evidence | An observation exists, but an independent check is missing, ambiguous or stale. | Check the outstanding claim on the cited page. |
| Unchecked | No captured supplier record for this proposal. | Import a capture or inspect the original source. |

These are checks of reported supplier data. A listing may have package-specific
limits or additives. Grade, purity and suitability are recorded for the reviewer
and are outside the automated comparison. A source may also be the basis of
a registry correction. Agreement is a consistency check, with no independent
precision estimate. The local review ledger is the only way to approve an
interactive proposal. No status establishes availability, stock, compatibility
or dispensing instructions.

## Results on 27 December 2026

The [frozen panel](commercial_panel.v1.json) still has 300 materials,
including 25 exact product links and 220 other materials with pending proposals.
The [40 supplier observations](supplier_evidence.v1.json) cover the 30 most
frequent pending panel proposals by Roche demand and ten additional ligand
proposals with graph gaps. There are 401 proposals across the whole catalog.

| Pending panel materials | Materials | Roche field uses |
|---|---:|---:|
| Source matches | 23 | 73,161 |
| On hold | 10 | 18,126 |
| Incomplete evidence | 7 | 8,410 |
| Unchecked | 180 | 41,421 |

The top 20 covered 74,190 uses. Sixteen passed all checks across 64,514
uses. Three had structural discrepancies and one lacked a structure on the
supplier page. Each material's total sums resolved source identifiers across
aliases and fields in the frozen Roche demand. A ligand field can describe a
bound ligand. These counts do not measure wells, separate additions, whole
recipes or experimental outcomes.

The registry regained 11 ligand structures, including
[APhos / AmPhos](https://www.sigmaaldrich.com/US/en/product/aldrich/677264).
All 13 free ligands in the Pd comparison now have fingerprints.
[Josiphos SL-J009-1](https://www.sigmaaldrich.com/US/en/product/aldrich/88733)
remains held because the disconnected drawing loses coordination and planar
stereochemistry. A matching InChIKey for the drawing cannot repair that loss.

The [saturated ester](https://www.sigmaaldrich.com/US/en/product/sigald/537462)
and the [alkene](https://www.sigmaaldrich.com/US/en/product/aldrich/117781)
had shared a registry graph. Restoring the double bond of isopropenyl acetate
removed the collision. The two CAS numbers, structures and MDL numbers now
resolve separately. See [identity evidence](identity_evidence.v1.jsonl) for
the sources of the six MDL identifiers and the condensed formula CH3CN.

| Measure | Previous catalog | v0.7 |
|---|---:|---:|
| Fixed panel without usable structures | 40 | 29 |
| Panel materials with local supplier graph matches | 170 | 179 |
| Exact panel product links | 25 | 25 |
| Resolved single-identity uses of 6,443,954 | 4,865,675 | 4,867,628 |

The gain of 1,953 uses includes 745 from ligand structures, 193 from paired
MDL and ligand structure claims, 421 from acetate ester disambiguation, 423
from acetonitrile and 171 from sodium tert-butoxide. A further 24 ester
claims moved from ambiguous to review because their abbreviations were
unverified. The four input snapshots, 8,337 demand groups, panel membership,
supplier proposals and salt recovery results stayed fixed.

## Refreshing the evidence

Rebuild after updating the registry or supplier records. The existing demand
snapshot can be reused. Restart Precedent Lab after publication.

```powershell
python -m reagent_poc.enrich build
python -m reagent_poc.enrich queue --kind supplier_matches --limit 5
python -m reagent_poc.enrich queue --kind supplier_holds --limit 5
python -m precedent_poc.web --port 8017
```

For a new saved Sigma-Aldrich page, use UTF-8 visible text with English
headings. Place it under the manifest directory. The observer supplies the
form, details, capture date and optional issues from the actual listing.
For example, save this as `manifest.json` alongside a `pages` directory,
using the date on which the page was inspected.

```json
{
  "version": "supplier_pages.v1",
  "records": [
    {
      "file": "pages/791962.txt",
      "code": "791962",
      "url": "https://www.sigmaaldrich.com/US/en/product/sial/791962",
      "as_of": "2026-12-27",
      "form": "substance",
      "details": "Anhydrous cyclopentyl methyl ether, inhibitor-free, at least 99.9%."
    }
  ]
}
```

```powershell
python -m reagent_poc.supplier_import manifest.json --output observations.json
```

The importer checks the standalone SKU above Share, the product name,
CAS and optional MDL number under About This Item, and SMILES and optional
InChIKey under Properties. It stops before related products. It refuses to
overwrite an output file. Use authorized local captures. The importer does
not fetch pages, infer omitted values or process third-party marketplace
layouts. Other suppliers can supply the same `supplier_evidence.v1` JSON
format as the bundled file.

For new products include their entries in the complete proposal snapshot.
Rebuild with the additional observations. Keep using the extra file on future
builds to retain local observations.

```powershell
python -m reagent_poc.enrich build --evidence observations.json
```

Use `--proposals proposals.json` as well if replacing the bundled proposal list.
The additional file supplements the bundled observations. A changed record
for an existing supplier and code requires a later observation date. Inspect
equal-date discrepancies before combining them. A substantive evidence
change reopens the affected review. Date-only refreshes with identical
findings preserve the decision. Supplier observations are keyed by supplier
and code. Missing source data stays visible. The full catalog is rebuilt
offline and retains each observed value for the reviewer.

## Agent and API

```python
from reagent_poc.enrich import CatalogStore

board = CatalogStore().current()
for check in board.supplier_checks("cas:932710-63-9"):
    print(check["code"], check["status"], check["findings"])
```

Precedent Lab chat exposes `reagents.supplier_checks(substance_id)`.
The existing coverage API returns `supplier_verification.panel_pending`
per material and `by_sku` for eligible proposals across the catalog.
Queue filters are `supplier_matches`, `supplier_holds`, `supplier_incomplete`
and `supplier_unchecked`. Where several SKUs exist, each pending panel
material enters only its first applicable group in that order. The lookup
API reports all the SKU checks. For an exact listing inspect the separately
reviewed product links. The original source records and commercial proposals
remain unchanged.
