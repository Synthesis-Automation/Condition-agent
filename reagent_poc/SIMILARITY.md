# Comparing reagents for an HTE screen

The comparison tool answers “What else should I investigate, and why?” Start with a
resolved ingredient, choose a role and inspect several kinds of evidence
independently. A structural neighbor can lack experimental data. A pair with
similar LC areas may have performed poorly in both wells. Check the reaction,
partners, precursor, reagent form and compatibility before proposing experiments.

## Additional roles in v0.12

For coupling reagents, oxidants, reductants, acids and additives, the
[screening rules](../condition_registry/definitions/screening.v1.json) require
an assigned possible role and a single supported family of reactive sites.
Their counts, material form and hydration must agree. Crown ether ring size
can vary. Additive similarity and panel diversity use Morgan count fingerprints
to distinguish repeated features. Other roles retain binary fingerprints.
A shared motif alone cannot establish equivalent reactivity or selectivity.

See the [complete audit](COMPLETE_AUDIT.md) for scope and experiment counts.
The historical examples below describe the original ligand, base and solvent screens.

## Try it in Precedent Lab

1. Open **Reagent library → Identify**, look up **XPhos** and choose **Find alternatives**.
   The first structural matches in this snapshot are RuPhos, tBuXPhos, SPhos
   and BrettPhos. Choose a name to check identity and supplier evidence.
2. Select **Roche usage context**. SPhos ranks first for XPhos by overlap of
   reported backgrounds. Select **Roche matched outcomes** for pairs measured
   side by side. **Compare details** shows example ELNs, plates, well coordinates,
   LC areas and the unchanged fields. Check signed differences as well as proximity.
3. For an individual Pd complex, open its bound ligand to explore free structures.
   Use **Compare ligands** to restrict the original Pd panel to one reported
   reaction, pair of partner labels and precursor form. A recorded bound ligand
   does not establish a separate addition.
4. Repeat with **K2CO3** or **THF**. Compare the structure and property orderings.
   **Linked products only** requires an exact supplier listing for the candidate.
   A blank result indicates a sourcing or coverage gap.

A draft prepared with **Add to chat draft** can be edited before sending.
The agent has the same read-only comparison via `reagents.neighbors(...)`.

## CLI, Python and HTTP

```powershell
python -m reagent_poc neighbors XPhos --sort donor_similarity --limit 3 --no-screen
python -m reagent_poc neighbors K2CO3 --sort properties --linked-only
python -m reagent_poc neighbors THF --sort context --published
python -m reagent_poc neighbors MeCN --sort outcome --minimum-experiments 5
```

The `neighbors` command now emits a `reagent_neighbors.v1` object with
`anchor`, `neighbors`, support, methods and versions. Scripts needing only
the original Pd panel can call `structural_neighbors("XPhos")`. Pass
`--published` for the reviewed local mappings, proposals and supplier leads.
Use `python -m reagent_poc fetch` once for the pinned Roche source if needed.
All comparisons are offline. An absent or failed source check leaves the
graph-based views usable and the experimental scores empty.

```python
from reagent_poc import SimilarityEngine
from reagent_poc.enrich import CatalogStore

engine = SimilarityEngine(board=CatalogStore().current())
report = engine.neighbors("XPhos", role="ligand", sort="context", limit=5)
print(report.warnings)
for row in report.neighbors:
    print(row.name, row.structure, row.context, row.outcome, row.supplier_status)
    if row.behavior and row.behavior.examples:
        print(row.behavior.experiments, row.behavior.examples[0])
```

Reuse one engine per library revision. For base definitions alone use
`SimilarityEngine()`. Use `source=None` to skip loading the screen.
Resolve ambiguous names and multiple identifiers with `ReagentLibrary.lookup`
first. Pass the selected ID explicitly. A scoped alias can also be supplied
with `scope="roche-v2.1"` for that source only.

The local session token protects `POST /api/reagents/neighbors`.
The lookup response includes `similarity_roles`. A typical request is

```json
{"query":"cas:564483-18-7","role":"ligand","sort":"outcome","minimum_experiments":3,"limit":10,"linked_only":false}
```

The web endpoint adds SVG drawings. It accepts up to 25 rows, while Python
and CLI accept up to 100. `eligible` counts active same-role entries after
excluding the reference, complexes, holds and optional sourcing filter.
`scored` counts those with a score on the chosen axis and enough support
before applying the row limit. A dash in the UI represents a null score.
A measured zero or a computed zero remains a number. Ties use support for
empirical axes, followed by canonical name and ID.

## Evidence and limits

| Ordering | Calculation | Interpretation |
| --- | --- | --- |
| `structure` | Tanimoto similarity of chiral Morgan radius-2, 2,048-bit fingerprints on complete graphs | Binary fingerprints can hide repeated ions. Check formula and hydration. |
| `donor_similarity` | Multiset Jaccard overlap of potential N, O, P and S donor environments | Ligands only. Nearest neighbors, aromaticity and hydrogen counts describe local contacts. Zero means no exact environment overlap. Coordination and denticity remain unknown. |
| `properties` | Mean of available descriptor scores, each `max(0, 1 − abs(difference) / scale)` | Scales are exploratory. Each component includes values, unit, calculation method, scale and weight. |
| `context` | Intersection divided by union of distinct recorded backgrounds, after removing the varied ingredient | Repeated wells do not increase overlap. Zero means both have observations but no common context. |
| `outcome` | One minus the median absolute LC area gap across plates divided by 100 | Measures proximity. A signed gap gives direction. No inference of isolated yield or success on new substrates. |

The [registry definitions](../condition_registry/definitions/substance_similarity.v1.json)
select descriptors by role. Neutral ligands use mass, polar surface area,
rotatable bonds, fraction of sp³ carbon and rings. Neutral bases use mass,
polar surface area, hydrogen-bond counts and fraction of sp³ carbon.
Solvents use calculated logP in place of the carbon fraction. Carbon-free
molecules omit carbon-based descriptors. Ionic bases have their own model
using formula mass, anion size, charge magnitude, cation count and water count.
Salt comparisons require the same elements bearing negative charge. Property
scores are withheld across incompatible forms. The pilot has no experimental
pKa, solvent dielectric constant, ligand cone angle or electronic parameters.

A name, CAS or exact ID selects a resolved substance. Graph conflicts and
identity holds stay out of the candidate list. Distinct IDs may have the
same stored graph when a drawing omits stereochemistry or form information.
Inspect `shared_graph_ids`. The comparison withholds all three graph scores
between such IDs, retaining their individual observations. Supplier evidence
stays with each substance. An ingredient in a solution or capsule, a proposed
listing and a graph match do not count as linked products. The linked status
does not establish stock or availability.

## What counts as a matched experiment

The [pinned Roche v2.1 snapshot](source.py) supplies ELN, plate, well,
`AREA_TOTAL_REDUCED` and the readout label. This view uses the primary
solvent, base or a co-reported ligand linked to an unambiguous complex.
The registry must support the varied role. A repeated target in another
resolved field is excluded. No hand-maintained reaction-family label is
required.

A usage context keeps the source reaction and ordered partner labels,
unchanged condition fields and, for ligand comparisons, the verified
precursor form. Other fields, including additional solvents, are matched
literally. Missing recorded co-conditions remain unknown. Matched outcomes
also require the same ELN, plate and explicit readout label. Replicate
areas are reduced to a median for each material in each background.
Candidate minus reference gives the signed difference. Compute medians
of signed and absolute differences separately within each plate, then
take the respective medians across plates. The summary spans source
contexts and can include several precursor forms, with each pair matched
within form. Up to three examples from different ELNs are returned.

**Selection bias matters.** Among 72,142 wells, 20,779 of 20,782 zero-area
wells lack a readout label. Another 147 positive wells have an unknown or
partly unknown label. These wells can support usage contexts. The stricter
matched view excludes them and retains zeros with usable readouts. Missing
readout counts are exposed for each side. The original, narrower Pd
`compare` view allows equal missing readouts, so the two views can report
different support. The default outcome ordering requires three distinct
ELNs to limit one-experiment extremes. This exploratory setting can be
lowered to one. It cannot correct selection bias or establish exact
substrate matches.

## Development audit

The local snapshot gave the following counts. A role entry is counted once
by registry ID. Two disputed ligand records and one disputed base record
are withheld from comparison. The [HTE audit](HTE.md#development-audit)
documents the two latest holds, which removed one graph in each of those
roles without changing measured pairs. Both sides of an experimental pair
must be observed.

| Role | Registry entries | Usable graphs | With Roche contexts | Linked products by ID | Pairs with matched outcomes | Pairs at ≥3 ELNs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Ligand | 165 | 101 | 25 | 1 | 53 | 30 |
| Base | 63 | 52 | 37 | 4 | 336 | 158 |
| Solvent | 77 | 73 | 49 | 3 | 594 | 293 |

| Reference and candidate | Graph | Shared contexts | Matched backgrounds | Plates | ELNs | Median absolute LC area gap in points |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| XPhos and SPhos | 0.543 | 510 | 326 | 58 | 49 | 5.86 |
| K2CO3 and Cs2CO3 | 0.750 | 879 | 357 | 48 | 42 | 10.29 |
| THF and MeCN | 0.000 | 948 | 568 | 82 | 70 | 7.02 |

THF and MeCN illustrate why the axes are separate. Their fingerprints share
no set bits, yet the Roche data contain many matched comparisons. A new
registry entry with an eligible role participates automatically. A new
complex requires an unambiguous form mapping before it can support ligand
comparisons. The results are development checks. Independent chemistry review
and held-out whole-experiment evaluation remain necessary for performance claims.
