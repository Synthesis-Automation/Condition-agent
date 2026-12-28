# How much chemistry can we consolidate?

28 December 2026 · Single-step development experiment  
[Offline reaction viewer](../results/ai_native/retro_scope_20261228/index.html) · [Run instructions](SCOPE.md) · [Study plan](SCOPE_PLAN.md)

**Keep the current production order. For further testing, consolidate
executable queries while preserving all previously embedded examples.**
That version plus local matching recovered the most reported top-five
answers on both panels. This was an exploratory follow-up. The more
conservative practical use today is a shorter review queue with nearly
all previously recovered precursor sets still visible.

## Search results

The first panel reuses the 320 development products from the earlier study.
The second comprises 160 different products from 48 additional shards,
80 each from literature and patents. Both use the same 23,046 training
observations. Reaction IDs, known reference keys and product structures
ignoring stereo and isotope labels were disjoint across the three sets.
Publication aliases, patent families and similar series may overlap.

| Intervention | Earlier first / 320 | Earlier top 5 | Earlier top 10 | New first / 160 | New top 5 | New top 10 |
|---|---:|---:|---:|---:|---:|---:|
| Original search | 89 | 157 | 179 | 42 | 81 | 92 |
| Original + atom-state reordering | 90 | 157 | 179 | 42 | 83 | 92 |
| Original + local reordering | 89 | 156 | 179 | 44 | 81 | 92 |
| Original + strict reordering | 81 | 155 | 179 | 47 | 83 | 92 |
| Compact, eight retained examples per group at most | 70 | 128 | 169 | 35 | 71 | 84 |
| Compact + strict reordering | 61 | 133 | 169 | 40 | 75 | 84 |
| Compact + early atom-state screening | — | — | — | 37 | 73 | 89 |
| Compact with examples restored | 87 | 157 | 182 | 37 | 82 | 94 |
| Restored + atom-state reordering | 91 | 162 | 182 | 38 | 85 | 94 |
| Restored + local reordering | 90 | **165** | 182 | 40 | **85** | 94 |
| Restored + strict reordering | 78 | 152 | 182 | 43 | 84 | 94 |

A hit requires all reported contributing structures, including stereochemistry.
All targets count, even if the answer never entered the top ten. The comparison
is between the original and compact versions of a training subset. Only the
inventory audit used all 101,678 production templates.

The primary comparison on the 160 new cases was the compact search plus
strict reordering against the original. It recovered seven previously missed
top-five answers and displaced 13, a net loss of six (two-sided paired
sign test p = 0.263). Literature went from 44 to 36 of 80, patents from
37 to 39 of 80. The study does not demonstrate a gain. Compact search alone
gained three and lost 13 (p = 0.021). Strict reordering with the original
library changed first-choice recovery in opposite directions between panels.

## Where the losses came from

The two-sided mapped query check grouped 12,672 training templates into
8,304 groups. We withheld 186 proposed removals because source replay
did not satisfy the exact-match checks. The remaining 8,490 templates
include 1,831 merged groups. For 17,995 displaced links we verified both
recovery of the original contributors and equality of the generated
precursor sets. This does not guarantee identical execution on every query.

| Specificity | Before | Replay-checked |
|---|---:|---:|
| L2 | 6,939 | 4,350 |
| L1 | 3,614 | 2,659 |
| L0 | 2,119 | 1,481 |

The production inventory gave 64,555 query groups among 101,678 templates.
This measures potential redundancy. No source replay or deployment was
performed on that full inventory.

In a post-selection diagnostic we forced each representative to run on
the target of a previously recovered preparation. **All 157 earlier and
81 new top-five answers were still executable.** Of the 13 new answers
that compact search displaced, five fell to ranks 6–10 and eight left the
list. All 13 had a lower maximum product similarity among the retained
examples. The same was true for 31 of 39 earlier losses. The diagnostic
uses known answers to choose queries and cannot serve as a prediction score.

The stored IDs and observations were preserved throughout. The smaller
library reduced embedded example slots from 29,024 to 20,572. The original
and compact gzip libraries were 12.74 and 9.23 MB, respectively. A
follow-up kept the compact query count and restored the 29,024 original
example slots (10.75 MB). This experiment was designed after observing
the losses, so it is exploratory.

The restored version recovered 31 of the 39 earlier displaced top-five
answers and nine of the 13 new ones. The total rose from 128 to 157 and
from 71 to 82, respectively. These are counts of embedded examples across
templates, not unique observations. A cap of eight applied after merging
can remove relevant examples even though the underlying records survive.

When matched local neighborhoods were moved ahead within eligible slots,
top-five recovery reached 165 of 320 (17 gains, nine losses against the
original, paired p = 0.169) and 85 of 160 (seven gains, three losses,
p = 0.344). The search made 7,584 and 3,584 verification attempts, about
a quarter fewer than the original. It still returned 3,162 and 1,584
proposals. Fewer templates did not automatically mean fewer candidates.
First-choice recovery changed by +1 and −2. The selected variant needs
a new independent test before use as a ranking policy.

In the viewer choose **Compact with restored examples**. The experimental
local ordering beneath the target uses the displayed rank numbers. The
review queue remains a separate display policy.

## How many proposals actually need immediate review?

This display experiment always uses the existing first five in their original
order. It sends less-supported candidates to a separate list and does not
fill vacated slots. The protected variants keep rank one regardless of scope.
Every proposal remains inspectable.

| Review threshold | Earlier cards shown | Earlier hits kept | New cards shown | New hits kept |
|---|---:|---:|---:|---:|
| No screen | 1,600 | 157 | 800 | 81 |
| Same contributor count | 1,503 | 157 | 752 | 81 |
| Same count and reacting atom states | 1,399 | 156 | 708 | 81 |
| Same count and states, protect first | 1,421 | 156 | 718 | 81 |
| Also match local neighbors, protect first | 1,266 | 154 | 648 | 79 |
| Also require positional matches, unprotected | 968 | 126 | 498 | 73 |

The protected atom-state queue deferred 82 of 800 cards in replication
without deferring any of the 81 reported sets. In development it deferred
one reported pair at rank five, `31-246-CAS-16005835`. There were four
same-count observations for the candidate but no matching atom-state
profile. The local rule deferred two additional reported preparations on
the new panel, including `31-614-CAS-33079045`. An unsupported proposal
can be correct. These numbers measure cards shown and known answers retained.
There was no timed chemist review or agent comparison in this study.

## Concrete tests of transfer

We generated hypothetical phenol etherifications for benzyl bromide and
ethyl bromide. Their original L2 queries had separate IDs with one and
42 observations in the training subset. They both map to a pooled group
of 464 observations once the other equivalent variants are included.

| Within that group | Benzyl bromide | Ethyl bromide |
|---|---:|---:|
| Matching local environments on both reacting atoms | 140 | 175 |
| Known references represented by those matches | 106 | 141 |
| Distinct contributing input sets | 125 | 167 |
| Observations using that exact bromide | 61 | 11 |
| Observations using that bromide and phenol together | 3 | 0 |

These are nested structural checks. An analogue in a substituted benzyl
series can match the benzyl context. An ordinary alkyl bromide with a
longer chain can match the ethyl context. The absence of the exact ethyl
pair in this subset leaves an extrapolation. This example is a training
lookup and does not enter the benchmark.
[Inspect the two probes](../results/ai_native/retro_scope_20261228/probe_scope.json)

- In the earlier patent example `US20100311695A1:row-202399`, six of six
  linked observations supported the bromination edit and zero matched
  the proposed local environment. The carbon adjacent to the source site
  carried a double bond to oxygen. The corresponding target neighbor
  did not. The reported ether disconnection had 175 local matches among
  464 pooled observations. Counts are structural evidence only.
- Constructed methyl bromination probes at benzylic, ordinary alkyl and
  carbonyl-adjacent sites shared the same edit profile but had three distinct
  local profiles. The broader queue would still show a benzylic-to-ethyl
  transfer. Inspect the local warning before accepting it.
- Constructed methoxyacetophenone regioisomers shared local profiles but
  separated when substituent positions were included. This records the
  direction of a precedent without predicting a major isomer. Applying this
  strict check to all transformations discarded useful analogues.

## Screening before validation

On the new panel the isolated early gate withheld 6,265 of 21,214 generated
outcomes before ranking. Counts include repeated proposals. The verification
attempts were 4,912 for original search, 3,472 for compact search and 3,148
with early screening. The gate recovered four compact top-five misses and
lost two (p = 0.688). It did not recover the original top-five performance.
All three used the same maximum budgets. Different cache states, concurrent
jobs and long interruptions in elapsed timing preclude speed claims.

## Evidence and limits

Of 23,046 training records, 20,474 had historical mappings and 2,572 were
rebuilt and checked against both contributor and product structures. The
profiles covered 23,002 rows, including 10,994 with positive reported yield
and 12,008 without a numerical yield. The 44 unprofiled rows all contained
explicit unmapped deuterium on the product side. No reliable
negative set was available to establish which features are chemically
necessary. A profile counts configurations observed in training. In particular
a missing neighbor class cannot be interpreted as a prohibition.

The repeated comparisons are descriptive. No direct comparison with live web
search, multistep planning, independent chemistry review, untouched evaluation
or experimental confirmation took place.

[Paired scores and workload](../results/ai_native/retro_scope_20261228/summary.json)
· [Restored examples](../results/ai_native/retro_scope_20261228/union/summary.json)
· [Lost choices](../results/ai_native/retro_scope_20261228/losses.json)
· [Early screen](../results/ai_native/retro_scope_20261228/gate/results.json)
· [Full inventory](../results/ai_native/retro_scope_20261228/inventory.json)
