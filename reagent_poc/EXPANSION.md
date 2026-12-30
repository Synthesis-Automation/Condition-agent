# Commercial reagent workbench v0.2

See the [complete audit](COMPLETE_AUDIT.md) for current measurements.
The [earlier identity report](FREQUENT_IDENTITIES.md) used a limited extraction.

The workbench answers three questions. Which materials do the local precedents
use most often? Where do the identifiers disagree? Which exact commercial
forms have a dated supplier record?

Open [Coverage](http://127.0.0.1:8017/#coverage), [pending product proposals](http://127.0.0.1:8017/#proposals)
or [Review](http://127.0.0.1:8017/#review) in Precedent Lab. The base catalog
and comparison views remain available without the workbench database.

## Rebuild locally

Use the repository Python environment from the project root. The extraction
requires the [pinned Roche v2.1 Parquet](README.md#sources-and-extension) and
`precedent_poc/data/{full,expanded-conditions,patent-routes}/precedents.sqlite`.
Run `python -m reagent_poc fetch` once if the Roche file is missing.
The local CSV loses well references and differs on some ligand labels.

```powershell
python -m reagent_poc.demand
python -m reagent_poc.enrich build
python -m reagent_poc.enrich coverage
python -m reagent_poc.enrich queue --kind proposals --limit 5
python -m reagent_poc.enrich queue --scope roche-v2.1 --role Catalyst --kind name
python -m reagent_poc.enrich queue --scope roche-v2.1 --text BINAP --kind conflict
python -m reagent_poc lookup XantPhos --published
python -m precedent_poc.web --port 8017
```

The first command scans the source records read-only and writes
`results/ai_native/reagent_v02/demand.json`. The build reads the local
supplier portfolio configured by `cas_tools`. Pass `build --portfolio PATH` to
choose a different supplier-only SQLite index. With no index, listing review
still works and supplier graph matches are unavailable. A malformed or
private inventory index fails validation. All enrichment runs offline.

The build publishes an immutable snapshot inside
`results/ai_native/reagent_v02/reagent_workbench.sqlite` and preserves the
local decision history. Keep that file private and backed up. Run
`python -m reagent_poc.enrich build` after refreshing proposals or registry
definitions. Rerun extraction after a source update. Use
`python -m reagent_poc.enrich --home PATH build --demand PATH_TO_JSON` for an
isolated trial. Only the default location feeds the local web app.

## How to review

The [v0.7 supplier checks](SUPPLIER_CHECKS.md) add dated listing evidence
and structure comparisons. The measurements below describe the v0.2 baseline.

1. **Start with a source and field.** In Coverage, choose the source field
   report and click a row. Its raw identifier groups keep the reported role,
   source examples and counts. A source field can suggest what to inspect.
   It cannot establish a substance identity or its role in another reaction.
2. **Check a name.** Inspect the candidates and original evidence. Accept a
   supported candidate or choose Correct and find an exact registry ID. Local
   aliases apply only to that spelling and source. Expanded sources have
   independent scopes for CbyD, HiTEA and cleaned USPTO records. A contradictory
   claim, net-charged fragment or unsupported identifier needs upstream
   investigation. Preserve the uncertainty if the evidence is inconclusive.
3. **Check a product.** Open its cited supplier page. Confirm the catalog code,
   CAS, full identity, stereochemistry, salt or hydrate, bound ligand and
   actual form. Use Correct if fields need editing. A graph lead supplies only
   the source and record ID. Provide the full dated listing before saving.
   Interactive approval covers substances, complexes and hydrates. Solutions,
   supported catalysts, kits and premixes require the richer composition fields
   in [the base product format](products.v1.json).
4. **Save the evidence.** Supply the reviewer's name and rationale. Reject
   unsupported links or leave them pending. Filter by decision state and open
   **Revise decision** to supersede an earlier entry. A stale browser revision
   requires reloading the evidence. Changes appear in local lookup and the
   dashboard. The source databases and checked-in definitions stay unchanged.
5. **Use the agent for investigation.** Research in chat prepares a draft.
   Inspect its source identifiers before sending. The agent can read
   `reagents.lookup`, `reagents.supplier_leads` and `reagents.pending_products`.
   Pending proposals carry no human sign-off. The review endpoint requires a
   local session token and a current revision.

A Roche example illustrates why the scope needs checking. The same BINAP label
occurs with rac-BINAP Pd G3 in 756 wells and (R)-BINAP Pd(allyl)Cl in 533.
The queue preserves the two assignments and prevents a source-wide merge.
These observations alone cannot establish separate free-ligand dosing.

## Refreshing product evidence

The [proposal file](proposals.v1.json) uses the versioned `products.1` format.
Prepare a complete proposed snapshot. Each exact listing needs supplier, code,
name, CAS, form, details, HTTPS URL and observation date (`as_of`). For a
characterized complex, include both ligand and precursor or neither. Preserve
the original source description in the details when the registry spelling
differs. Check for collisions before publication.

```powershell
python -m reagent_poc.suppliers --proposals reagent_poc/proposals.v1.json --output results/ai_native/reagent_v02/import-check.json
python -m reagent_poc.enrich build --proposals reagent_poc/proposals.v1.json
```

Choose a fresh output filename for the preflight. The build flag replaces the
bundled proposal input for that build. Proposal validation checks IDs, supplier
codes and form. Review prioritizes one product gap per material. The bundled
batch has one proposed SKU per distinct material. Volume and ranking changes
preserve reviews. Changed identity or conflicting evidence can reopen a task.
The dashboard reports stale decisions separately. A new accepted alias can
open a product gap. Run the next build to enrich newly mapped IDs.

## What coverage measures

- **Demand** counts each observation once per corpus, source role and exact
  set of typed claims. The extractor preserves repeated mentions separately.
  The default includes every group. For a preview use
  `--limit 2500 --output results/ai_native/preview.json` with the extractor.
  The limit applies per precedent snapshot and keeps all Roche groups.
  The first occurrence wins for duplicate observation IDs in the
  order full, expanded, patent routes. Other cross-corpus overlap can remain.
- **Identity** uses the existing condition registry. Field percentages use
  included occurrences. Identity details also show distinct groups. An
  identified component list can still lack ratios, amounts or a commercial
  premix identity. The review indicator can overlap a resolved name when
  supplier evidence conflicts. Unresolved patent fragments stay visible.
- **Panel selection** ranks each material by the best-supported individual
  mention within each source, first by distinct parent records and then by
  occurrences. Source ranks are interleaved. Up to 20 entries per registered
  role are chosen first, then remaining places are filled by demand. A panel
  role is a reporting group. A substance can have other possible roles.
  The [frozen panel](commercial_panel.v1.json) contains IDs, roles and hashes
  only. Both the original and complete extraction hashes replay this cohort. Later
  builds keep existing members even if the registry changes. Only use
  `build --refreeze` to start a new benchmark and record the changed hash.
- **Commercial coverage** counts distinct panel materials with an exact linked
  product. A dated graph match from the local supplier portfolio is a lead.
  It can overlap both an exact link and a pending proposal. Identity coverage,
  commercial coverage and current availability are different measurements.
  No live stock check is made.

## Development baseline on 26 December 2026

The four-source scan retained **6,443,954 of 6,542,556 occurrences** in 8,337
groups from 2,180,896 observations and wells after exact-ID deduplication.
Expanded conditions excluded 257,499 observations shared with full. Roche
excluded 145,347 blank fields, 17,022 controls and 357 explicit missing
markers. The earlier label audit retained the missing marker as a separate
group.

| Source | Included uses | Eligible uses | Included groups |
| --- | ---: | ---: | ---: |
| Full literature | 911,095 | 937,751 | 2,500 |
| Expanded conditions | 1,137,691 | 1,148,909 | 2,500 |
| Patent routes | 4,125,042 | 4,185,770 | 2,500 |
| Roche v2.1 | 270,126 | 270,126 | 837 |

| Roche field | Single identity | Component list | Exact product link |
| --- | ---: | ---: | ---: |
| Ligand | 85.5% | 0.2% | 4.9% |
| Catalyst | 73.2% | 1.2% | 31.5% |
| Base | 95.1% | 2.8% | 43.7% |
| Solvent | 97.6% | 0.0% | 18.5% |
| Coupling reagent | 97.1% | 0.0% | 25.7% |
| Additive | 79.9% | 6.8% | 0.8% |

The base catalog has 37 records. The separate proposal batch contains 401
materials across 11 supplier labels. The local portfolio matched 938 of
1,748 checked identities. On the fixed panel, 25 of 300 have exact product
links, 220 more have pending proposals, 16 more have only structure leads and
39 lack all three. No review decisions were included in this baseline.
The 139 panel graph matches overlap the other categories.

The [documented holds](graph_checks.v1.json) quarantine specific conflicting
name records and structures from automatic use. Examples include a
[trimethylphosphine](https://www.sigmaaldrich.com/US/en/product/aldrich/901443)
entry with no phosphorus in its graph and a
[chloroform adduct](https://www.sigmaaldrich.com/US/en/product/aldrich/366315)
missing its chloroform. A later corrected structure does not match the held
graph. Any remaining automatic link still needs independent validation.

These are development coverage counts. The [release targets](PLAN.md) for
90% demand coverage and 80% exact commercial coverage in each category remain
open. Blind precision, whole-recipe coverage and HTE performance have yet to
be measured. The local review workflow does not establish reaction
compatibility or authorize dispensing.
