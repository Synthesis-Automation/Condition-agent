# Does a targeted second search improve the shortlist?

[Browse the reactions, queries and source checks](data/refine/review.html) ·
[Protocol](checks/refine_protocol.md) · [Local replay](data/refine/RUN.md)

**Keep the second search optional.** A fresh pass improved the number of
supported catalyst or activation systems on this selected panel. Asking for
a nearby feature improved structural detail in two cases, but also displaced
useful leads. Both groups already used site searches. The pilot interface
and production recommendations are unchanged.

## Comparison

Every number counts systems or targets across the same 12 questions.
Each run starts from the original larger-sample shortlists. A system counts
once within a target, even if several recipes use it. The two columns per
approach are independent repetitions. No best-of-two selection was made.

| Measure | Start | Ordinary 1 | Ordinary 2 | Targeted 1 | Targeted 2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Supported systems under frozen criteria | 15 | 18 | 19 | 17 | 16 |
| After checking amine versus lactam | 15 | 18 | 18 | 17 | 16 |
| Supported systems with nearby detail | 9 | 9 | 9 | 11 | 10 |
| Only declared single-stage sources, frozen criteria | 13 | 16 | 17 | 15 | 14 |
| Targets reaching five systems | 0 | 0 | 1 | 1 | 1 |

Under the original criteria the targeted approach won on three targets,
tied on three and lost on six, comparing mean counts per target. The
average difference was −0.17 systems per target. The mean absolute
difference between repeating the same approach was 0.25. With two repeats
these are descriptive measures. Removing one lactam match changes the
ordinary total from 18.5 to **18** on average. The targeted average remains
**16.5**. Its advantage on nearby detail, 10.5 versus nine, also remains.

A second masked review produced the same counts for every final list.
The two reviews differed on one claim's source support. It failed the
local test in either reading. Reviewers shared a model family and saw
the same stored records. Agreement cannot establish chemical validity.

## Why the results differ

- **[C21](data/refine/cases/C21.html)** gained its first supported system
  in both targeted runs. Both chose the same carbonate/ethanol precedent.
  It retains the second pyrimidine chloride. The fused ring and absence of
  the amino ester remain important differences. The reported narrow
  queries returned no eligible local record themselves. The agents
  recovered the lead elsewhere in the search session.
- **[C22](data/refine/cases/C22.html#probe)** gained a Pd/RuPhos system
  in both ordinary runs. Both targeted runs missed the required pair.
  A hydroxyl-bearing six-membered ring matched one feature but changed
  the target azetidine. Even the better spiroazetidine example lacks the
  free alcohol and primary sulfonamide combination.
- **[T2](data/refine/cases/T2.html)** reached five supported systems in
  both targeted runs. The added chemistry differed between runs. Neither
  result establishes the required chloride selectivity on the actual arene.
- **[S9](data/refine/cases/S9.html)** lost one system in each targeted
  run. A close Pd/dppf analogue pooled two stages. The record could
  support a structural comparison without establishing a full recipe.
  **[A5](data/refine/cases/A5.html)** had a similar loss despite matching
  both extra motifs.

## Two checks prompted by the results

**Nitrogen chemistry.** The original [C31](data/refine/cases/C31.html#probe)
ring motif accepts carbonyl carbon. It therefore counted an oxindole
lactam for an indoline amine. Checking for a carbonyl bonded directly
to the reacting nitrogen removed 13 of 14 C31 records, including all ten
single-stage examples. The remaining record has two stages. The cited
lactam can illustrate halide choice but is weak evidence for the amine.

We ran the same check across all 12 C–N questions from the [scale study](SCALE.md).
The 89 local matches became 73. The 65 cited single-stage matches became
54. Two other questions lost records, C22 and C27. Only one scored lead
in the current comparison changed. The [control code](checks/refine_controls.py)
checks the same observed edit and leaves a remote ester intact.

**Preserving existing evidence.** We replayed the saved edits, retaining
an existing single-stage lead whenever a replacement had multiple or
unknown stages. This reversed six edits. Together with the nitrogen
check it yielded 18 supported systems in all four runs. Nearby-detail
counts were nine in both ordinary runs and 11 in both targeted runs.
This was a post hoc simulation on the same cases. A multistage paper can
give a clear step assignment. Keep the candidate available for review.
Test this policy prospectively before automating it.

## What the tools contributed

The 16 fresh sessions made 48 follow-up attempts, 68 edits and 311
site calls. All 68 edit citations resolved. Each approach reported 24
executed queries, 22 of which also matched its own target. An analogue
query can intentionally miss the target. Of the 42 C–N edits, ten met
the original local test, 19 preserved only the electrophile motif, eight
only the amine motif and five neither. An exact reaction center alone
does not capture all transfer risks.

After scoring, we replayed the panel's core queries for C22, C29 and C31.
Both targeted sessions had missed the local pair on these questions.
The core queries retrieved 34 single-stage records. The additional
[C29 aminophenol precedent](data/refine/cases/C29.html#probe) was absent
from all submitted lists. It retains a phenol but uses a fused pyrazine.
These probes used the grading motifs. They are diagnostic examples,
excluded from both agent arms.

## Design and limits

Six difficult C–N couplings, two Suzuki couplings, three amide formations
and one C–S coupling came from the same 100,000-observation snapshot.
These include previous misses, known search opportunities and the C23
zero-local-match control. Each session saw three targets. Both approaches
could edit two entries per target, up to five systems. Only one sentence
requesting a targeted site search differed. No session saw the grading
motifs. The reviewers assessed 48 original leads and 68 proposed edits
without rank, arm or search results. The first source had to match both
reacting partners at a retained product bond and support the claim and
its stage. Minor variations counted together.

The source is a literature database with few negative examples. These
are evidence counts, with no experimental testing, original-paper audit,
independent chemist review or untouched evaluation. The
[follow-up study](RETENTION.md) tested evidence retention on fresh targets
with the reacting nitrogen checks specified before the searches.
