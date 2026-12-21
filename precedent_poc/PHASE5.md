# Phase 5 · Does the agent use a deeper literature collection?

21 December 2026 · [Inspect all 64 searches](../results/ai_native/phase5_20261221/review.html) · [Study design](../results/ai_native/phase5_20261221/PROTOCOL.md) · [Reproduction and limitations](../results/ai_native/phase5_20261221/RUN.md)

**Keep 100k for fast development and use the full library for evidence searches.** The 10k sample missed many close examples. The gain from 100k to 257,499 was smaller. Agents used new citations for familiar systems and missed most of the new chemistry available to them. On the full library no answer reached five distinct systems under the study criteria.

## What changed as the library grew?

Each search asked for up to five distinct systems, the closest literature support and transfer gaps. One fresh local-only session ran for each of 16 targets at each size. All 64 returned on their first attempt. We kept the same agent interface, model, effort, prompt template and time allowance. We did not search the web or run experiments.

| Literature rows | Target–system pairs available | Distinct supported picks / available slots | At least one nearby feature | Both nearby features | First choice supported |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 10,000 | 100 | 23 / 72 | 11 / 23 | 0 / 1 | 6 / 16 |
| 35,000 | 184 | 27 / 78 | 19 / 40 | 2 / 6 | 8 / 16 |
| 100,000 | 256 | 36 / 80 | 31 / 58 | 8 / 12 | 6 / 16 |
| 257,499 | 294 | 38 / 80 | 36 / 67 | 10 / 20 | 8 / 16 |

Each feature column has its own denominator. For each target, count qualifying systems at that level and cap at five, then sum across targets. A single cited experiment must meet both features on the same reacting bond to earn joint credit. Counts can include the same system for different targets. [Per-target results](../results/ai_native/phase5_20261221/analysis/full/by_target.csv) · [Sensitivity analysis](../results/ai_native/phase5_20261221/analysis/full/sensitivity.csv)

**The extra evidence helped proximity more than diversity.** From 10k to full, 12 targets gained choices matching at least one nearby feature and four stayed level. From 100k to full, six targets gained distinct supported choices, six stayed level and four lost choices. The two samples each retained 33 distinct choices when exact experiments were removed after the search. That check does not simulate hiding those records from the agent. [Paired changes](../results/ai_native/phase5_20261221/analysis/full/changes.csv)

Of the 43 individually supported full-library picks, 26 cited a row added after 100k. The final lists included 15 credited target–system pairs absent from the earlier answers. All 15 already had eligible evidence somewhere in the 100k index. Of 38 newly available target–system pairs, 32 had only one source title, nine matched at least one nearby feature and only one matched both. None earned a place in the full answers. Missing a rare group can be reasonable when its substrates are distant. [New records and new groups](../results/ai_native/phase5_20261221/analysis/full/incremental.csv)

## Where five choices are realistic

| Full library | Targets | Distinct supported / slots | One or both nearby | Both nearby | First choice supported |
| --- | ---: | ---: | ---: | ---: | ---: |
| C–N arylation | 8 | 19 / 40 | 17 / 30 | 4 / 5 | 4 / 8 |
| Suzuki coupling | 4 | 10 / 20 | 10 / 17 | 2 / 4 | 3 / 4 |
| Free acid and amine | 4 | 9 / 20 | 9 / 20 | 4 / 11 | 1 / 4 |

All targets had at least five systems matching the broad reacting site in the full library. Only two, both amides, had five systems matching **both** extra features. Seven targets had none at that level. Requiring two different source titles per group at the same level left just seven jointly matching groups across three targets. [Reference inventory](../results/ai_native/phase5_20261221/availability/full/systems.csv) · [Source sensitivity](../results/ai_native/phase5_20261221/availability/full/sensitivity.csv)

### Three examples worth inspecting

- **C–N 3, 4-bromoacetophenone and morpholine.** The full search cited three separately credited exact systems. Two new records were nickel bromide with zinc, `r133964.eb0bb81914`, and nickel ferrite, `r152754.27debc42ea`. Both groups already had less specific support at 100k. Another exact record, `r11635.3d045e09a5`, retained its original ingredient identifier but needed article context for the proposed semiconductor assignment. [Compare the records](../results/ai_native/phase5_20261221/review.html#3-full)
- **C–N 7, nitropyridyl piperazine.** Two selected direct substitutions with different bases count once. The full collection also contains `r156143.2bf0bc6de3`, with the nitro and N-methylpiperazine features on the required edit. Its additional phenyl group remains a transfer gap. The agent cited weaker matches for that same principal system. [Compare evidence](../results/ai_native/phase5_20261221/review.html#7-full)
- **Amide D, Boc-alanine and benzylamine.** Four of five primary citations had two declared stages. Only the BOP choice passed. The command log also contained `r101960.fa467ece3f`, a one-stage HBTU example matching both probes with a much larger aromatic amine substituent. The reported ingredients can support a group while the substrate difference limits transfer. [Inspect the missed example](../results/ai_native/phase5_20261221/review.html#D-full)

## What the searches missed

Across all four snapshots, public searches agreed with an independent graph traversal on every tested observation set and ordered endpoint set. Each snapshot had 64 observation comparisons and 48 endpoint comparisons. This establishes access for the specified probes on resolved graphs. A search still has to choose the right constraints and examine the records.

| Full-library evidence | Broad site | At least one nearby | Both nearby |
| --- | ---: | ---: | ---: |
| Available slots in the reference | 80 | 67 | 20 |
| Slots represented by citations in command output | 58 | 51 | 16 |
| Distinct supported choices in answers | 38 | 36 | 10 |

The middle row counts groups with a qualifying short reference in recorded output, capped at five per target. A printed citation alone cannot show whether the agent inspected the experiment. Only one of the 38 newly available groups appeared this way. For the full searches the agent listed 80 candidates and selected all 80. The submitted inventory provides little independent evidence about ranking. [Printed references](../results/ai_native/phase5_20261221/analysis/full/printed.csv) · [Logged alternatives](../results/ai_native/phase5_20261221/analysis/full/printed_omissions.csv)

All 80 full-library citations resolved to a source. Eight missed the frozen local probe, 13 had stage ambiguity and 16 could not be assigned a clear system. Of the 43 remaining choices, five repeated another principal group on the same target. In a separate review of the 16 identity exclusions, eight interpretations had supporting article context and eight contained unverified assignments. The records remain available for follow-up. At 35k one submitted reference failed lookup. [Citation decisions](../results/ai_native/phase5_20261221/analysis/full/evidence.csv) · [Reassessment of excluded chemistry](../results/ai_native/phase5_20261221/case_review/README.md)

The agent also made a consequential structural error at 100k. Its Suzuki answer for target 9 claimed retention of both chlorides, while the indexed product contained none. Two other unresolved observations for target 7 reconstructed exactly despite competing stereochemical correspondences. We retained the original scores and flagged the examples in the review. [Structural diagnostic](../results/ai_native/phase5_20261221/structural/diagnostic.md)

## Data and evaluation boundaries

The [source audit](../results/ai_native/phase5_20261221/integrity/final.json) verified the original bytes and projections of every observation, graph overlap and bond-index membership. All four indexes use nested ID-hash samples of the same literature intermediate. No patent or screening rows were mixed in. We reused 90,061 compatible graph analyses and computed 130,051 more. The original snapshots remain intact.

| Full library | Observations |
| --- | ---: |
| Nonempty source reference | 257,499 |
| At least one ingredient | 254,475 |
| Resolved graph | 181,458 |
| Resolved graph, single stage, source and ingredients | 116,131 |
| Unresolved graph | 76,041 |
| Unresolved with suspected missing reactant | 39,632 |

The missing-reactant warning is a hypothesis. No components were imputed. The 116,131 rows have 23,561 distinct trimmed references. These counts do not guarantee that a principal catalyst or activator can be assigned.

The [panel](../results/ai_native/phase5_20261221/rubric.md) pairs easier and more demanding variants in eight deliberately populated reaction environments. Each pair shares a broad pool. A separate model-assisted source review covered 8,692 one-stage memberships across the eight pools and qualified 6,435. Source labels alone never determine a group. The panel checks the observed bond and both partners, product continuity, source, step and defining ingredients. We preserve raw identities and exclude ambiguous assignments. Base, solvent and minor formulation changes usually count together. Neither missing yield nor missing temperature or time disqualifies a clear system. [Grouping conventions](../results/ai_native/phase5_20261221/availability/README.md)

Contextual identity review covered a fixed set of article titles seen at 100k. Using only registry-backed identities gave 33 distinct supported choices at 100k and 34 at full size. The study is a conservative development comparison, with one run per cell, differing machine load, selected targets and mostly positive literature reports. Its site probes are imperfect proxies for chemical relevance. It cannot establish experimental effectiveness, reproduce a blind human review or satisfy an untouched evaluation.

## What to improve next

Keep the public Python interface small. First test an internal change that filters an existing selection directly when scanning the whole index would cost more. On the full index, a C–N refinement over 1,065 records took a median 6.26 seconds through the current path versus 0.45 seconds when processed in slices. Two amide refinements went from 12.18 to 2.63 seconds and 9.03 to 3.15 seconds. The Suzuki comparison changed little. All four comparisons preserved exact membership, endpoint order and iteration order in four paired rounds. These timings apply to repeated refinements of selected records. [Timing measurements](../results/ai_native/phase5_20261221/structural/full/benchmark.json)

Then test whether a compact view of **one experiment, its stage count, raw principal identifiers and citation** helps agents use the closest example for each group. Measure supported systems and joint matches on fresh targets with repeated runs. Leave uncertain chemical roles visible for article review. Keep web supplementation as a separate comparison.

## Rebuild and check

Use the local source and the same RDKit and chemistry definitions. Existing snapshots are checked before reuse. This study leaves the production recommender and default web sample unchanged.

```powershell
python -m precedent_poc.checks.literature scale
python -m precedent_poc.checks.literature lit10
python -m precedent_poc.checks.literature lit35
python -m precedent_poc.checks.literature full --workers 7
python -m precedent_poc.checks.literature_audit lit10 lit35 scale full
python -m precedent_poc.web --database precedent_poc/data/full/precedents.sqlite
```

The [offline review](../results/ai_native/phase5_20261221/review.html), databases, raw transcripts and [scientific workspace](../results/ai_native/phase5_20261221/investigation/) remain local. The study documents point to those local files. The original literature data are required for reproduction.
