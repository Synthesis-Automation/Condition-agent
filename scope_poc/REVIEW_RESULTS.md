# Should scope evidence move a retrosynthesis candidate up?

30 December 2026 · [Offline viewer](../results/ai_native/scope_review_20261230/index.html) · [Run instructions](REVIEW.md) · [Plan](REVIEW_PLAN.md) · [Preceding study](RESULTS.md)

**Keep the current search order and show the evidence alongside it.** A proposal can have very close analogues and still be a poor choice for a new combination of substrates. The clearest practical gain in this pilot was finding directly tested alternatives, including one that a diversity search had set aside.

## What the searches revealed

Three ordinary `disconnect_target` calls returned 30 realizations across the main and displaced lists. All 30 are preserved. The examples below are demonstrations with access to the indexed sources. They are separate from the held-out tests.

| Viewer | Finding |
|---|---|
| Search 1, aminopyridine linkage | The first chloride candidate had four low readings and eight readings of at least 20%. Its iodide alternative had twelve readings of at least 20%. Different recipes can favour different choices. |
| Search 2, ethoxycoumarin | The first option used ethyl iodide. The ethyl bromide alternative had an exact 88% literature record, 31-008-CAS-7322361. Other substrates from the same paper and recipe are shown as separate controls. |
| Search 3, amide | The displaced 4.1 alternative coupled 4-methoxybenzoic acid with benzylamine. Four matching records reported 71%, 83%, 84% and 95% across different recipes. Select **Direct records only** to find it. |
| Step 4, aryl alkynylation | The source screen SCRN_82 contained 162 zeros and 30 nonzero UV-area readings for this target. The highest was 95% UV area. These readings cannot establish isolated yield. |
| Step 5, ethoxycoumarin | A direct literature record alongside analogues that hold either reactant fixed. |
| Step 6, bromopyridine | The same reactants gave low and high readings under different recipes. The review exposes the conditions and source rows. |
| Step 7, substituted aryl bromide | Row 22232 reported zero. Under the same listed recipe with the same amine, comparable substrates in rows 22141 and 22063 gave 31.81% and zero. The adjacent carbon association varies substantially between screens. |
| Step 8, arene borylation | The same starting materials have reports for two different ring positions. The recorded protocols differ. |
| Step 9, two amines | Two source entries assign 80% to products at different nitrogen sites under one listed protocol. Verify the paper before inferring selectivity. These values cannot be added or treated as a measured ratio. |

These observations come from the local sources. The structural index verifies identity and replay where supported. It cannot certify the primary publications. No laboratory experiment or external literature search was performed.

## Test 1 · Recovery with the target and its references withheld

I reused the original-library candidate lists from the earlier 320-product development and 160-product replication panels. The review excluded all 480 target structures including stereo and isotope variants, all 480 known references and all 480 source reaction IDs across the entire panel. No direct observation survived for an evaluation candidate. Orders were saved before scoring against the reported precursor sets. Recovery counts the reported contributors, including specified stereochemistry, irrespective of component order. It does not measure whether another proposal would also work.

| Panel | Original top 1 / 3 / 5 | Experimental top 1 / 3 / 5 | Changed lists |
|---|---:|---:|---:|
| Development, 320 | 89 / 140 / 157 | 89 / 136 / 156 | 85 |
| Replication, 160 | 42 / 70 / 81 | 40 / 67 / 80 | 44 |
| **Total, 480** | **131 / 210 / 238** | **129 / 203 / 236** | **129** |

The experimental order first prefers repeated support on both sides in a shared protocol, then at least two favourable analogue structures at a fixed partner. Within each level it preserves the original order. There were 19 gains and 21 losses at rank one, four gains and eleven losses at rank three. The conservative rule allowing only shared-protocol support moved one list and left all three totals unchanged.

The structural and measurement checks explain the coverage limit. Among 4,595 proposals, 2,757 passed the two-input single-join replay. Among those, 2,382 had insufficient comparable support, 35 carried analogue cautions, 339 had repeated favourable examples without a qualifying shared protocol, and **one** had qualifying support in both directions under one protocol. Screen coverage and missing experimental context limit how often we can assess transfer. No evidence that this ranking helps general retrosynthesis emerged.

The first exploratory run recovered 204 at rank three. Grouping repeat measurements and preventing stereo or isotope variants from counting as distinct analogue support tightened the final result to 203. The adjustment addressed evidence integrity. These development panels have been inspected before and are unsuitable for an untouched release evaluation.

## Test 2 · Measured alternative precursors for the same product

Among 21,335 curated C–N assay groups, eight conflicting groups were excluded. Of 5,150 distinct remaining products, only **six** had alternatives under the same source and listed recipe. They yielded 65 choice sets, with 45 having at least a 20-point difference. Sixty choices came from five Dreher Doyle products. Only four of the 65 compared different amine partners, all on the same HiTEA product.

The stress test excluded the entire product across sources, including stereo and isotope variants. It estimated each option from the median of other aryl substrates with the same anchored amine, halide, source and listed recipe. The rule fell back to the fixed iodide-first ordering when evidence was missing. Both methods selected a highest reading in 49 of 65 choices and reached 20% in 62. The analogue rule selected a higher yield seven times and a lower yield seven times. Equal weighting by product gave mean shortfalls from the best observed reading of 0.75 versus 0.97 yield points. Without fallback, all five HiTEA choices lacked sufficient evidence, including every choice of different bond construction. No general ranking advantage is established.

## Test 3 · Why the recipe matters

The separate HiTEA input contains 39,546 source rows. The audit excluded 192 missing or invalid reaction strings, 464 targets already present among the inputs and 7,401 discrepancies with separately deposited reactant fields. Missing stereochemistry and additional reactants were among the discrepancies. The index retains exclusion reasons and source IDs. The 31,489 accepted readings cover 394 full reaction structures across 277 screens. Of those readings 18,060 were zero.

Within 450 screen–reaction groups, 190 had a protocol with only zeros and another with only nonzero signals. Among 1,603 repeated protocol groups, 196 contained both zero and nonzero signals. Recipe matching uses available components, groups, stages, source quantities and UV wavelength. Even a matching listed protocol can conceal differences.

For 1,600 repeated groups with another protocol available, I withheld each reading and compared it with the median remaining reading under the same protocol and the median of other protocol medians in that screen for that reaction. Mean absolute errors, with each repeated group weighted equally, were 3.50 versus 4.95 UV-area points. This descriptive repeatability check may include duplicated source entries. It says little about a new substrate.

## What to use

Use the reported experiment, the paired control and the adverse example as separate pieces of evidence when assessing a route step. Treat a record at another site as a selectivity question. Keep untested combinations available. Further predictive testing needs measured alternatives for the same product across genuinely different bond constructions, with protocol information, failures and explicit competing outcomes.

The local artifacts include `recovery.json`, `orders.json`, `alternative_summary.json`, `alternative_choices.json`, `uv_summary.json`, the full reviews and their input hashes. The 85,969 replayed catalog records, curated C–N groups and additional HiTEA readings are different evidence streams and can overlap. They must not be added as independent experiments. This pilot does not modify production grades or establish parity with an agent using RDKit and web search.
