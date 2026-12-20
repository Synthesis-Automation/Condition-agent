# Does more literature improve the shortlist?

[Browse the 30 targets and cited reactions](data/scale/review.html) ·
[Protocol](checks/scale_protocol.md) · [Local replay notes](data/scale/RUN.md)

**Keep the expanded database for exploration.** Supported systems summed
across the 30 targets rose from 36 to 42. Suzuki accounted for five of
the six net additions. The challenging C–N panel stayed at five. Only
[S5](data/scale/cases/S5.html) reached five distinct supported systems
in either sample. This pilot cannot routinely deliver five.

## What the agents selected

Fresh agents ran the 30 questions once per sample in eight matched blocks.
One masked AI reviewer per block checked shuffled submissions against the
stored records, without seeing the sample, rank or graph score. The first
citation had to support the claimed system at the required local site
with a defensible assignment to one step. A second citation could add
context. Minor variations in base, precursor or solvent counted together
under the main catalyst and ligand or activation chemistry within a target.
These counts depend on reviewer judgment.

| Selection measure | 35k | 100k |
| --- | ---: | ---: |
| Proposals | 129 | 122 |
| Citations resolved, including secondary | 153 | 154 |
| Lead records meeting the local test | 53 | 59 |
| Leads also meeting source and stage checks | 39 | 46 |
| Distinct supported systems summed over targets | 36 | 42 |
| Systems with an additional nearby feature | 18 | 25 |
| Systems using only declared single-stage records | 32 | 40 |
| Targets with at least one supported system | 19 | 21 |
| Targets with five supported systems | 1 | 1 |

| Panel | Supported systems at 35k | Supported systems at 100k |
| --- | ---: | ---: |
| C–N | 5 | 5 |
| Suzuki | 18 | 23 |
| Amide | 6 | 7 |
| C–O | 3 | 3 |
| C–S | 4 | 4 |

Seven targets gained systems, 20 tied and three lost systems. Twenty-five
target–system pairs were common to both shortlists. All 17 newly selected
pairs relied on added records. Eleven pairs disappeared even though every
old record was still available. These are differences between two selections.
We cannot infer that the new systems were absent from the smaller corpus.
See the [case-level differences](data/scale/metrics.json).

## Where a second search helped

Of the six single-stage matches with details on both partners, all appeared
in a logged Python site selection for the relevant block. Agents cited two,
including one secondary citation. A selection can contain thousands of
records, and the [call summary](data/scale/trace.json) cannot establish
which ones an agent inspected.

We repeated three site queries using the frozen detail motifs after
scoring. We rechecked the complete matching ID sets, sampled unused
records with different ingredient lists and had two fresh agents assess
the suggested additions. These exploratory results are excluded from
the original comparison.

- [C21](data/scale/cases/C21.html#follow-up) narrowed from 16 local
  matches to five. One unused record lists triethylamine and 1,4-dioxane
  for cyclopropylamine substitution retaining the second pyrimidine
  chloride. The fused ring and absence of the target amino ester limit
  transfer. The original larger shortlist put a local analogue in a
  secondary position and scored zero.
- [S9](data/scale/cases/S9.html#follow-up) narrowed from 174 to two.
  The unused example matched both extra features but repeated Pd/PPh₃.
  It adds structural evidence without increasing condition diversity.
- [T2](data/scale/cases/T2.html#follow-up) narrowed from 453 to 50.
  A single-stage record with the same thiol lists cesium carbonate and
  dimethyl sulfoxide. The title and LED note support visible-light
  activation. The arene lacks the target's chloride and dimethylamide.

**Next test.** Repeat the difficult targets with independent sessions
on the same snapshot. Compare the original search against a second,
targeted site query when the main citation misses a nearby feature.
Measure gains against ordinary run-to-run variation before changing
the interface. The existing `at_site()` call handles all three probes.

## Available evidence

Three independent sessions designed new hypothetical targets without seeing
the sample. Each question defines both reacting partners and their retained
product bond, plus a more specific feature on each side. The two samples
use the same seeded order of literature observation IDs. All 35,000
original rows were preserved byte for byte. The original pilot also holds
15,000 non-literature rows, excluded from these comparisons.

Each cell goes from 35,000 to 100,000 literature observations. The same
record can match several targets. A single-stage match needs a reference
and one reported stage. Detail adds one or both extra structural features,
verified before and after the edit.

| Panel | Local matches | Single stage | With detail | With both details |
| --- | ---: | ---: | ---: | ---: |
| C–N (12) | 28 → 89 | 18 → 65 | 0 → 4 | 0 → 0 |
| Suzuki (8) | 1,919 → 5,458 | 1,478 → 4,233 | 48 → 172 | 1 → 6 |
| Amide (6) | 482 → 1,361 | 194 → 520 | 23 → 47 | 0 → 0 |
| C–O (2) | 142 → 382 | 96 → 258 | 3 → 5 | 0 → 0 |
| C–S (2) | 158 → 493 | 113 → 366 | 9 → 37 | 0 → 0 |
| Total (30) | 2,729 → 7,783 | 1,899 → 5,442 | 83 → 265 | 1 → 6 |

Only [C21](data/scale/cases/C21.html) and [S7](data/scale/cases/S7.html)
gained their first detailed single-stage match. Together they account for
five of the 182 added detailed matches. The other 177 went to targets with
existing detail. All six matches with both details belong to two Suzuki
questions, [S5](data/scale/cases/S5.html) and [S9](data/scale/cases/S9.html).

[C28](data/scale/cases/C28.html) gained its first single-stage local match.
C23, C24, C30, C32 and A6 still had none. C30 had one local record without
a single-stage declaration. Even allowing every matching single-stage
record to represent different chemistry, a five-per-target cap would
permit at most 115 of 150 slots on that evidence alone, up from 93.

## Retrieval and provenance

The [small](data/scale/small/reference.json) and
[large](data/scale/large/reference.json) indexed searches reproduced the
full graph scan by observation ID at all five structural levels. Both
paths share graph construction and the question definitions. Agreement
tests retrieval, leaving chemistry accuracy open. Unresolved graphs
accounted for 10,257 of 35,000 and 29,435 of 100,000 literature rows.
They remain searchable by other fields.

The [integrity check](data/scale/integrity.json) verified every stored
source payload. All 135,000 snapshot-local literature references resolved,
and the larger index rejected all 35,000 locators from the other snapshot.
Use `row.ref` for local work and `row.observation_id` for durable exports.
The [usage example](README.md) opens the larger database explicitly.

Replacing just the reference values in minified result JSON with their
full IDs increased the total from 32,803 to 42,279 tokens. Compact
citations saved 22.4% of answer tokens with the o200k_base encoding.
This excludes prompts, tool calls and returned search results. The
largest logged site selection held 4,733 rows. Median query times on
fresh database handles were 2.96 and 4.66 seconds, and immediate repeats
took 1.18 and 2.48 seconds. The machine was under varying load.

Two spot checks illustrate why original records matter. On
[A7](data/scale/cases/A7.html#B6P20), the masked reviewer overlooked the
explicit stage-one SOCl₂ solvent note. Pyridine timing remains uncertain.
On [A5](data/scale/cases/A5.html#B6P05), a duplicate identifier occurs in
both source reagent and solvent fields, explaining the agent's wording.
Those fields alone cannot establish its actual function. The review
pages preserve both original assessments with separate source checks.

## Limits

These development questions have no measured outcome or single correct
recipe. A stringent structural test can reject a useful partial analogue.
A structurally close report can also be uninformative about a new target.
Search and review used local records, without consulting the complete
papers or running reactions. Repeated observations, the scarcity of
negative data, one selection per arm per target, shared model family and
sessions covering several targets limit generalization. Independent
chemist review and untouched evaluation remain separate release steps.
