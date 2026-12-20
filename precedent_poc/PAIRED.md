# Does site matching improve condition shortlists?

20 December 2026 · [Open the offline comparison](data/paired/review.html) · [Pilot API](README.md)

**Keep `at_site()` available as an optional search.** The site-enabled
agents retrieved two more local matches, but both groups supplied 19
supported proposals. After grouping variants, the site-enabled group
supplied 14 distinct systems across the eight targets versus 16 without
the method. Neither group found five qualifying systems for any target.
This study gives no reason to switch the production retrieval path.

A **supported proposal** needs a valid literature observation ID and
reference, a local match on both partners and the newly formed bond,
and a condition claim supported for that step. A **distinct system**
counts one such proposal per principal catalyst and ligand or activation
group within a target. A system can qualify without either extra detail.
An opaque catalyst ID can support an accurately transcribed record while
its identity and suitability remain uncertain.

| Across eight targets | Without site method | With site method |
| --- | ---: | ---: |
| Proposals with valid literature IDs | 38 | 39 |
| Declared single stage | 33 | 32 |
| Local matches | 23 | 25 |
| Local matches with either detail | 12 | 13 |
| Local matches with both details | 0 | 0 |
| Local and single stage | 19 | 20 |
| Supported proposals | 19 | 19 |
| Supported proposals with either detail | 9 | 10 |
| Distinct supported systems | **16** | **14** |

| Case | Local without | Local with | Systems without | Systems with |
| --- | ---: | ---: | ---: | ---: |
| C13 | 3 | 4 | 2 | 1 |
| C14 | 5 | 5 | 4 | 4 |
| C15 | 2 | 2 | 1 | 1 |
| C16 | 2 | 4 | 2 | 3 |
| C17 | 5 | 5 | 1 | 1 |
| C18 | 2 | 2 | 2 | 1 |
| C19 | 3 | 2 | 3 | 2 |
| C20 | 1 | 1 | 1 | 1 |

The site-enabled group led on one target, tied on four and trailed on
three. The two reviewers agreed on the final system count for every
target and arm. They agreed on the stage status of all 77 proposals.
Eleven preliminary judgments differed on whether a pooled ingredient
list supported the claim as written. Both reviewers withheld step
attribution on all 12 pooled proposals, including nine local matches.

The 77 proposals cite 43 unique IDs. The two groups shared 32 target–ID
pairs. C14, C17 and C20 had identical sets. All selected local matches
also passed the stricter partner test. No agent selected one of the
additional local records uniquely accessible by relaxing that test.

## Why the differences matter

- **C13 and C17.** Four local C13 proposals in the site-enabled group
  collapsed into one base-assisted substitution group. Both C17 lists
  had five locally relevant records. Two pooled multiple stages. The
  remaining three represented one principal activation strategy. With 102 single-stage
  records, C17 illustrates how many observations can still yield few
  defensible alternatives under this grouping rule.
- **C16.** The site-enabled agent retained thermal substitution, Pd/XPhos
  and Pd/Xantphos. None of their records met the
  full extra detail on either side. An additional strategy is useful for
  investigation, with selectivity still uncertain.
- **C18.** Both groups cited the same CuI record. One preserved an
  unresolved co-component identifier. The other assigned a specific
  chemical name from publication context. Both reviewers rejected that
  identity claim. This accounts for one system of the difference and
  illustrates why exact identifiers should survive abbreviation.
- **C20.** Both groups found a report with the right dihalopyridine
  and a different amine. It contains two competing products. The scalar
  yield belongs to the first product. The product-level entries distinguish
  the two sites. The graph remains unresolved and the record is excluded
  from the score. It still gives a chemist useful selectivity evidence.

## What both searches missed

After scoring, an [omission review](data/paired/omissions.md) examined the
21 of 31 single-stage detailed records that neither group cited. Sixteen
came from C17. Many repeated the same base-assisted chemistry. C14 had
four omissions and C15 had one. These counts measure unused citations.
They do not measure additional distinct systems.

For **C15**, both agents found a Pd/RuPhos record with replacement of
bromide next to a retained chloride, using Boc-piperazine. The following
query finds the missed methylmorpholine motif with an extra phenyl
substituent and a simpler aryl bromide.

```python
from precedent_poc import Database

with Database() as db:
    lit = db.reactions(source="literature_reaction_dataset", formed_bond="C-N")
    hits = lit.at_site("[c:1]1(Br)ccccc1.[NH:2]1CC([CH3])OCC1>>[c:1]-[N:2]1CC([CH3])OCC1")
    print(hits.preview(1))
```

The [side-by-side records](data/paired/review.html#complement) have
related Pd/RuPhos chemistry but different Pd sources and solvents.
Each supports a different part of the transfer. Neither proves both
requirements together. The original task allowed one citation per
proposal. **The next comparison should allow a second complementary ID**
when it materially changes the rationale. Keep the same small Python API,
preserve which ingredient belongs to which source, and let the agent
return fewer than five systems. This example was developed after scoring
and does not change any counts.

## Study design

The [eight hypothetical C–N formations](checks/paired_questions.json) and
[comparison rules](checks/paired_protocol.md) were frozen before retrieval.
They were new to this pilot. An independent agent wrote and validated the
targets without querying the corpus. None duplicates an earlier target or
product. All passed the seven motif controls in both reactant orders.

Four pairs of fresh sessions each received the same two reactions in the
same order. The agents saw the target reaction strings and a short Python
reference. They could use RDKit, edit endpoints, component searches, raw
records and optional registry names. One session per pair could also call
`at_site()` and saw an example. The example uses an aromatic chloride and
a primary aromatic amine, which can help on related questions. Each session
was asked to use at most ten Python invocations and propose up to five
distinct systems per target. The interface and the example were tested
together. The invocation budget was advisory.

A separate full scan tested both reactant motifs and their retained product
bond on **one observed intercomponent edit**. A detail had to match before
and after the edit. The exhaustive scan and indexed route agreed by ID on
all eight questions. They shared stored graphs and definitions. This verifies
access to those observations, but mapping errors could affect both routes.

Two fresh AI reviewers judged the pooled claims independently in shuffled
order, with the session, search method, agent rationale and structural score
hidden. The primary review was assigned before scoring. The second tests
sensitivity to interpretation. Each reviewer assessed the proposal against
its stored reaction, ingredient identifiers, registry labels, citation, notes
and stage evidence. Distinct groups were counted within each target only.
The strict partner alignment used in earlier retrieval studies was measured
separately. Both methods could supply qualifying evidence.

## What the sample could support

| Target | Local | Literature | Single stage | Electrophile detail | Amine detail |
| --- | ---: | ---: | ---: | ---: | ---: |
| C13 · Fluoropyrimidine and Boc-piperazine | 16 | 13 | 11 | 1 | 2 |
| C14 · Bromo ester and fluoroaniline | 91 | 90 | 68 | 3 | 4 |
| C15 · Bromochloroarene and methylmorpholine | 21 | 21 | 18 | 0 | 1 |
| C16 · Cyanopyridine and aminoacetanilide | 31 | 19 | 13 | 0 | 0 |
| C17 · Dichloropyrimidine and dimethoxyaniline | 159 | 125 | 102 | 19 | 0 |
| C18 · Chloro amide and hydroxypiperidine | 14 | 13 | 10 | 0 | 0 |
| C19 · Bromobenzonitrile and hydroxybenzylamine | 5 | 5 | 4 | 0 | 0 |
| C20 · Bromochloropyridine and Boc-aminopyrrolidine | 10 | 1 | 1 | 0 | 1 |
| **Total** | **347** | **287** | **227** | **23** | **8** |

The last two columns count detailed matches **among single-stage literature
records**. No record from any source matched both details. C14 and C17
supplied 170 of 227 single-stage records. Counting at most five records
per target gives ceilings of 35 local and 15 detailed slots out of 40,
even before excluding unsupported claims or merging variants. These are
bounds for the single-stage subset only. A directly attributed step from
a multistage source can also qualify.

The strict partner test found 308 local records. The other 39 included
nine additional single-stage literature records, seven on C14 and two on
C17. This gain from relaxing partner alignment is a different comparison
from giving an agent access to the site method.

## Limits and replay

All four enabled sessions used `at_site()`, making 87 calls in total.
Four of the eight sessions initially omitted `side` from a substructure
query. The [quick start](README.md) now makes this required keyword
explicit. Logs cover outer database calls, previews and site queries.
They exclude iteration, custom Python and RDKit work. They cannot establish
a speed or token advantage.

The 50,000-record snapshot includes 10,891 unresolved observations.
The study measured the evidence available in stored records. Paper-level
verification, chemist adjudication and laboratory testing were outside
this run. The same model family generated and reviewed proposals. With
only four paired sessions and one attempt per arm per target, the observed
difference could reflect agent variability. The data are dominated by
reported examples. These counts cannot estimate the probability of success.

Run from the repository root with the original local pilot database.
The first command rebuilds the structural reference. The second requires
the archived local assignments, proposals and two masked reviews.

```powershell
python -B -m precedent_poc.checks.paired_reference
python -B -m precedent_poc.checks.paired
python -B -m pytest -q precedent_poc/tests
```

[Local run notes](data/paired/RUN.md) ·
[Assignments and hashes](data/paired/lock.json) ·
[Graph evidence](data/paired/reference.json) ·
[Single-stage counts](data/paired/coverage.json) ·
[Review criteria](data/paired/REVIEW.md) ·
[Scores and observation IDs](data/paired/comparison.json) ·
[Diagnostics](data/paired/diagnostics.json)

The frozen prompts, access wrappers, logs, local scripts, review records
and HTML are under `data/paired/`. Replay recomputes the scores for
the saved agent decisions. A fresh agent run may produce different results.
This investigation is separate from the release evaluation.
