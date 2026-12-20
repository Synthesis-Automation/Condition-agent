# What the 50,000-observation pilot found

20 December 2026 · Local development study · [Python examples and reproduction](README.md)

The [follow-up investigation](FOLLOWUP.md) tested the public site query against
an exhaustive scan, added six C–N questions and reviewed paper-level evidence.
The figures below describe the initial pilot.

**Keep the existing source processing and test a simpler way to query it.**
The current catalog contained all 50,000 sampled IDs. The trusted condition index
contained 1,948 of 1,956 observations that passed the strict reaction-site check.
The larger losses came from which candidates the lookup reached, the visit limit,
and how tightly the query required the partners to match.

The read-only pilot can hold thousands of results in Python, inspect the
reacting atoms with RDKit, and return a small summary. It is an experiment
in access to evidence. It does not estimate reaction success.

## Data retained

The sample was drawn directly from intermediate observations by seeded ID hash.
Source quotas were chosen for the pilot, so percentages describe this sample.
Every stored original row was checked against the sample by hashing the complete
uncompressed stream. The database is approximately 303 MB and contains 43,424
distinct reaction strings and 80,155 distinct component structures.

| Source | Observations | Graph resolved | Ingredients present | Production trusted index |
| --- | ---: | ---: | ---: | ---: |
| Literature | 35,000 | 24,743 | 34,611 | 23,959 |
| USPTO | 10,000 | 9,885 | 10,000 | 9,900 |
| HiTEA | 5,000 | 4,481 | 4,981 | 4,423 |
| Total | 50,000 | 39,109 | 49,592 | 38,282 |

- The 10,891 observations with unresolved graphs remain searchable by source,
  ingredient and any usable component. A total of 512 observations had at least
  one side excluded from concrete component matching. These categories overlap.
- All 34,611 literature records with identifiers used CAS alone. The local
  registry supplied names for 118,631 of 127,484 mentions (93.1%), covering
  only 1,590 of 4,352 distinct numbers (36.5%). An agent encountered a garbled
  name even for a resolved entry. Keep the original label and typed record.
- 13,046 literature observations flagged unstructured multistage conditions.
  Of 2,912 literature rows with procedure text in the production catalog,
  1,235 were outside the trusted index. None of those 1,235 passed the
  strict local filter on this panel. They remain available for other questions.
- A trusted index entry is a membership fact. Graph resolution, source
  completeness, publication identity and condition reliability are separate.

[Sample manifest](data/sample_manifest.json) · [Coverage](data/coverage.json) ·
[Release comparison](data/baseline.json)

## Could the agent work with large results locally?

All 12 membership checks matched their scans by observation ID with zero missing,
extra or duplicate IDs. Component and SMARTS checks parsed the source structures
independently. Bond checks replayed cached edits, so they check indexing only.
A warm run on this machine gave the following timings while other jobs were active.

| Query | Observations | Lookup and count | Iterate all compact rows |
| --- | ---: | ---: | ---: |
| Phenylboronic acid as a reactant | 989 | 6.8 ms | 18 ms |
| Recorded CAS 14221-01-3 | 2,672 | 14 ms | 70 ms |
| Formed C–N | 15,619 | 48 ms | 349 ms |
| Formed C–N and broken C–Br | 1,836 | 58 ms | 46 ms |
| Reactant benzene SMARTS | 42,159 | 3.13 s | 1.02 s |

After the last lookup, Python summarized **5,000 rows in 132 ms**. It counted
15,560 ingredient mentions, 1,519 distinct literal labels and 4,360 distinct
nonempty reference strings. Only the counts needed to leave Python. This
timing excludes the initial SMARTS lookup, graph expansion and name resolution.
Timings will vary with machine load. [Full audit](data/audit.json)

## Which evidence was reachable?

The [frozen development panel](../docs/AI-native/condition_task_panel.json)
contains six C–N questions, two amidations and two Suzuki questions. A strict hit
requires unique matching partner anchors, the observed formed bond, and local
SMARTS on both reactants and the retained product bond. A detail match also
requires the specified nearby group on at least one partner and the corresponding
product side. Only one hit matched the detailed motifs on both sides.

The production comparison replays shared-core lookup keys in order, restricted
to the same observation IDs before truncation. It measures candidate visits before
qualification and scoring. The 512 cap is the panel setting. This experiment
cannot compare final recommendation rankings or full-corpus recall.

| Target | Strict hits in full scan | In trusted index | Reached at 512 | Reached uncapped | Strict hits with detail | Direct site check* |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| C1 | 25 | 24 | 21 | 23 | 3 | 30 |
| C2 | 17 | 17 | 12 | 12 | 0 | 17 |
| C3 | 3 | 3 | 3 | 3 | 0 | 4 |
| C4 | 8 | 8 | 5 | 7 | 4 | 8 |
| C5 | 19 | 19 | 11 | 11 | 0 | 19 |
| C6 | 8 | 8 | 8 | 8 | 0 | 12 |
| A3 | 0 | 0 | 0 | 0 | 0 | 19 |
| A4 | 627 | 623 | 188 | 305 | 102 | 709 |
| S3 | 1,234 | 1,231 | 371 | 1,177 | 163 | 1,355 |
| S4 | 15 | 15 | 6 | 14 | 4 | 25 |
| **Total** | **1,956** | **1,948** | **625** | **1,560** | **276** | **2,198** |

Across the ten questions the pilot narrowed 500,000 question–observation
pairs to 2,819 before checking the exact sites. Every strict ID and detail
level agreed with the exhaustive scan. A4 and S3 account for 95% of strict
hits. The six C–N targets together had 80 strict hits and only seven with
extra local detail. A pooled average obscures these differences.

\* The last column is a separate exploratory check within the indexed pools.
It tests each retained intercomponent bond in both orientations without
requiring equal partner keys or a unique edit between the pair. It keeps both
reactant motifs and their matching product bond together. It recovered all
strict hits and found 242 additional question–observation pairs. Of 133 extra
literature matches, 106 have unstructured multistage conditions. For A3, all
seven additional literature observations were multistage and the other twelve
came from patents. These are source-review candidates. Direct matching has
not undergone an independent full-corpus recall check.

[Strict results](data/sites.json) · [Hit IDs and visits](data/sites_hits.jsonl) ·
[Exploratory check](data/partner_check.json)

## Three agent trials

Three fresh agents used the README, Python and RDKit to find up to five leads
each, without access to the evaluation results. All 15 cited IDs reopened to
literature observations with references. All had inferred atom correspondence.
Six had unstructured multistage conditions. The references were checked against
stored records only. No papers were independently verified or reactions run.

| Trial | Strict local matches among five citations | What mattered |
| --- | ---: | --- |
| [C1, hindered aryl amination](data/trial_cn.json) | 4 | One bromide analogue explored steric similarity. None of the chloride leads reproduced the target's full ortho substitution. |
| [A3, amino alcohol amidation](data/trial_amide.json) | 0 | The agent pursued partial analogues for separate partners. None met the complete local criterion, even under direct site matching. |
| [S3, Suzuki coupling](data/trial_suzuki.json) | 5 | Two pairs reused the same catalyst. The fifth was a flow citation with unresolved identifiers. Five citations did not establish five distinct systems. |

All three agents had to connect edit references to molecular atoms manually.
The follow-up `row.atom(ref)` accessor was checked on 140 endpoints from the
15 citations. The initial trials predate the accessor. Its effect on agent effort
has not yet been measured. [Trial checks](data/trial_review.json)

## Decision

Keep the pilot isolated. Test direct site queries and exact partner queries
side by side on more difficult C–N examples. Review the papers for additional
matches before treating pooled ingredients as one condition system. Judge a
shortlist by the number of materially distinct, source-supported systems and
allow fewer than five. This development panel cannot substitute for blind
chemist review, an untouched evaluation or experimental verification.
