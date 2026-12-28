# Which supporting reactions help single-step retrosynthesis?

28 December 2026 · Development study · [Plan](PLAN.md) · [Run instructions](README.md) ·
[Offline dashboard](../results/ai_native/retro_poc_single_20261228/index.html)

**Keep the existing search order.** On this panel the closest whole-reaction
analogue frequently displaced a reported preparation. Agents made better
choices than the nearest-example rule when the reported answer was on the
shortlist. The incremental value of showing examples to the agents remains
uncertain. The experiments did not change production behavior.

## 1. Reordering the same proposals

The graph engine produced 3,064 distinct proposals across 320 targets. It
returned at least one proposal for every target. The reported precursors
appeared in 179 lists. No reordering can recover the other 141 answers.

| Rule | First | Top 3 | Top 5 | Top 10 |
|---|---:|---:|---:|---:|
| Existing graph search | **89** | **140** | **157** | 179 |
| Nearest reaction among up to eight retained examples | 48 | 91 | 131 | 179 |
| Nearest reaction among all same-template links | 50 | 100 | 139 | 179 |
| Nearest product among comparable same-template links | 71 | 117 | 144 | 179 |

All columns count targets, including misses. The existing ranking already uses
precedent similarity, specificity, support and other structural information.
The experimental sort replaces that ordering for eligible candidates with
the best geometric mean of product and individually paired precursor
similarities to one observation. See the [selection rule](comparison.py).

- Full support changed 210 first choices. It recovered 10 reported answers
  and displaced 49 (two-sided paired sign test p = 2.71 × 10⁻⁷). The drop
  occurred in both literature (49 → 22 of 160) and patents (40 → 28 of 160).
- Expanding from retained to all examples under the same sort recovered
  five and displaced three (p = 0.73). More rows alone had little effect.
- 39 of 49 losses stayed within the most specific L2 tier. 35 selected
  a different product edit site. Restricting comparisons to L2 alone would
  leave most of the problem.
- 251 proposals used a different number of contributing molecules from
  every usable linked example. A template observed in intermolecular
  reactions can propose a ring closure. Such proposals stayed in place.
- An exploratory site-level check found a matching product edit site in
  234 lists. First-position site matches fell from 139 to 96. Six cases
  recovered the precursor structures with different site identities, so
  site-level results carry additional mapping uncertainty.

[Inspect the changed choices, molecules and outcomes](../results/ai_native/retro_poc_single_20261228/main/review.html)
· [Scores](../results/ai_native/retro_poc_single_20261228/main/summary.json)
· [Site audit](../results/ai_native/retro_poc_single_20261228/main/site_summary.json)

### How a convincing analogue can mislead

For patent row `US20100311695A1:row-202399` the original search recovered
ether formation from a phenol and a dibromide. The new first choice proposed
bromination at the terminal carbon of a propoxy chain. Its closest example
(`US20050085502A1:row-14779`) brominated a carbon next to a carbonyl. An
identical brominating reagent and similar scaffold can hide a consequential
difference at the reacting carbon. After scoring, the full catalog contained
the reported contributor pair and no exact hit for the alternate proposal.
Absence alone does not establish failure.

For `US04992474:row-245`, the closest example helped choose which partner
carried the leaving group. The reported alcohol and dibromide replaced the
other proposed ether disconnection. [Post-selection lookups](../results/ai_native/retro_poc_single_20261228/example_sources.json)
were isolated from ranking and the agent packets.

## 2. Can agents use the evidence selectively?

Different fresh model sessions picked among the same shuffled structures.
The original ranks, reference labels and other reviewers' decisions were
hidden. For each target, one reviewer saw structures alone and one also
saw one closest example per comparable option, plus a reported yield if
available. The assignment alternated within source. Web and database
lookups were excluded to keep source answers hidden. Reviewers knew one
option was reported. They could use RDKit for inspection.

| Review | Targets | Structures only | With examples | Gains / losses |
|---|---:|---:|---:|---:|
| Initial check | 24 | 19 | 21 | 2 / 0 |
| Follow-up on the remaining eligible cases | 133 | 99 | 104 | 10 / 5 |
| Total | 157 | 118 (75.2%) | 125 (79.6%) | 12 / 5 |

Only 17 of 157 decisions differed (p = 0.14). Among these same 157
targets, the original first choice recovered 89 answers. This conditional
task includes only cases with the answer in the first five and at least
three eligible options. It cannot measure open-ended route quality or
establish an advantage over an agent with live web access.

In a separate follow-up the retained and full pools gave the same displayed
examples on 73 targets. Fresh paired reviews on the **84 differing packets**
recovered 65 answers with retained examples and 66 with the full pool
(five gains and four losses, p = 1). Reviewer variation and limited power
remain plausible explanations.

[Agent results](../results/ai_native/retro_poc_single_20261228/main/agent_summary.json)
· [Evidence-depth follow-up](../results/ai_native/retro_poc_single_20261228/main/depth_result.json)

## 3. What if the search sees a closer example earlier?

These are exploratory follow-ups using the same development targets.

**Template retrieval.** At least one exact reported template existed for
243 of 320 targets. Replacing the eight-product maximum with the maximum
over all training products moved an exact template into the first ten of
at least one specificity level for 153 targets, up from 103. The per-level
orders are separate. The result precedes scheduling, graph execution and
forward checks. [Retrieval audit](../results/ai_native/retro_poc_single_20261228/main/early_summary.json)

**Actual search.** The second search could append one closer example per
template using 20,474 historical training records with complete mapped
context. The 2,572 rows reconstructed only as contributing structures were
excluded from this additional pool. An appended example can change which
templates pass witness checks, precursor similarity, context and ranking.
The graph engine and search limits were unchanged.

| Intervention | First | Top 3 | Top 5 | Top 10 |
|---|---:|---:|---:|---:|
| Existing search | 89 | 140 | 157 | 179 |
| Add one closer example during search | 82 | 137 | 161 | 186 |
| Add example and reorder the final list | 56 | 106 | 146 | 186 |

The new lists recovered 14 previously missing answers and lost seven
(p = 0.19). All seven net additions came from the patent panel. First
choices gained seven and lost 14 (p = 0.19). Verification attempts rose
from 9,936 to 11,104. Summed per-target search time across workers was
4,044 seconds originally and 3,604 seconds in the second run. Concurrent
jobs and caching differed, so these timings cannot establish a speedup.
[Expanded search results](../results/ai_native/retro_poc_single_20261228/main/expanded/summary.json)

## 4. Difficult external examples

The earlier Chemistry by Design development panel had ten production
proposals per target. Only 5 of 48 contained the reported precursor set.
The original order recovered one first choice. Either nearest-example
sort recovered two. There were 18,457 linked observations, with 15,611
lacking numerical yield or UV-area measurements. In 146 proposals the
single connected precursor contrasted with two contributing molecules
in every linked example. One more had two inputs against three.

We also used the source labels **after evaluation** to ask what the
engine could generate with the answer supplied. Of 48 reactions, 28
passed the current compiler, 24 had an existing operator ID and 16 had
an exact production template ID. Directly trying those matching templates
recovered 13 of the 16, including eight original misses. The other three
matched only with stereo ignored. This diagnostic uses the answer to
choose templates. It is not a prediction score. Absence of an exact
template ID cannot rule out recovery via another template.

[Inspect the external replay](../results/ai_native/retro_poc_single_20261228/hard/review.html)
· [Diagnostic](../results/ai_native/retro_poc_single_20261228/hard/oracle_diagnostic.json)
· [Source and attribution](../results/ai_native/retro_poc_single_20261228/hard/audit.json)

## Study limits and design decision

The main panel uses 32 training shards and 24 separate test shards per
source from release `05fd3b97e436c3ba79147e26`. The library comprises
12,672 templates, 23,046 observations and 61,522 verified ID links.
Test examples come from admitted shard representatives. Reaction IDs,
known reference keys and product graphs ignoring stereo and isotope
labels were disjoint. Source aliases, patent families and similar series
may still overlap. The external replay used the full library and different
search limits. Results are reported separately.

Exact recovery preserves stereo and all contributing precursors. Several
alternatives may be valid. Among held-out observations, 157 literature
records had positive reported yields and the remaining 163 records had
no structured yield in the catalog. No independent chemistry review,
untouched release evaluation or experimental verification was performed.
The paired tests are descriptive across multiple development comparisons.

Keep inspected evidence available. Preserve the existing first choice
and prioritize checks of competing sites, the local reacting environment
and connected versus separate inputs before favoring an analogue. For
multistep work, assess strategic value and precursor accessibility separately.
