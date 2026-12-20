# What does a second citation add?

20 December 2026 · [Open the offline comparison](data/complement/review.html) · [Study protocol](checks/citation_protocol.md)

**Allow a second citation when it adds evidence for a specific transfer.**
Across eight C–N questions the agents chose to provide one on 12 of 39
proposals. Six passed the combined checks. Four strengthened proposals
that already had local support. Two added context to partial analogues.
The extra citations did not increase the number of distinct locally supported
systems on any target.

Keep the pilot API unchanged. An agent can use two sources to explain
different aspects of a condition system, while preserving the original
recipe and limitations of each. A count of five is a ceiling. Only C14
reached five qualifying systems in either group.

## Compare the same proposals first

Both fresh groups had the same tools, including `at_site()`. To isolate the
effect of the extra evidence, score the optional group's own proposals
with and without their second citations. Compare those results with the
separate one-citation group to see how agent selection differed.

| Measure | One citation | Optional, first only | Optional, both allowed |
| --- | ---: | ---: | ---: |
| Proposals | 40 | 39 | 39 |
| Cited observations, including repeats | 40 | 39 | 51 |
| Proposals with supported local chemistry | 23 | 23 | 23 |
| Distinct supported systems across targets | 18 | 19 | 19 |
| Estimated tokens in compact JSON with full IDs | 5,839 | 5,815 | 7,024 |

The optional group already had 19 systems before its second citations
were counted. The difference of one system between groups reflects different
agent selections. Thirty primary observation IDs were common to both groups
when matched within target. Each group had 27 local lead citations.

| Target | Systems with one citation | Optional, first only | Optional, either | Pairs cited | Pairs credited |
| --- | ---: | ---: | ---: | ---: | ---: |
| C13 · Fluoropyrimidine | 2 | 2 | 2 | 2 | 2 |
| C14 · Bromo ester | 5 | 5 | 5 | 0 | 0 |
| C15 · Bromochloroarene | 1 | 2 | 2 | 2 | 2 |
| C16 · Cyanopyridine | 3 | 3 | 3 | 1 | 0 |
| C17 · Dichloropyrimidine | 2 | 1 | 1 | 1 | 1 |
| C18 · Hydroxypiperidine | 2 | 3 | 3 | 1 | 0 |
| C19 · Hydroxybenzylamine | 2 | 2 | 2 | 2 | 1 |
| C20 · Bromochloropyridine | 1 | 1 | 1 | 3 | 0 |
| **Total** | **18** | **19** | **19** | **12** | **6** |

A local citation matches both core motifs at one formed bond with retained
product endpoints. Counting a system also requires support for its condition
claim and reaction stage. Systems are grouped by principal catalyst and ligand
or activation chemistry within each target. Opaque identifiers can support a
faithfully transcribed record while their precise identity remains uncertain.

## What the six credited pairs contributed

The six pairs covered five distinct target–system groups. Four pairs used
different reference strings. The two C15 pairs each used observations from
the same citation. No individual citation demonstrated both full target
details. Two credited pairs added a predefined motif. The other four
depended on reviewer judgment about a narrower similarity.

- **C13 supplied both predefined gains.** In [the DIPEA pair](data/complement/review.html#L21)
  the ethanol record demonstrates substitution with Boc-piperazine on a
  pyrimidine lacking fluorine. The 1-butanol record shows 5-F retention
  with unprotected piperazine on another pyrimidine. Together they motivate
  a transfer while leaving combined Boc and fluoride retention untested.
  A second carbonate proposal also gained 5-F evidence. Both proposals
  fell in the same activation group.
- **C15 was the known example behind the study.** The optional group
  chose a different second source from the earlier diagnostic. In
  [the Pd/RuPhos pair](data/complement/review.html#L36), one source retained
  ortho chloride and the other used para CF₃. Both used Boc-piperazine
  instead of the target methylmorpholine. A separate nickel proposal
  gained para CF₃ context. Excluding C15 leaves four credited pairs out
  of ten attempts.
- **C17 and C19 each gained one narrower analogy.** [C17](data/complement/review.html#L39)
  added a dialkoxyaniline with a different alkoxy substituent. [C19](data/complement/review.html#L04)
  added a benzylic amine bearing an extra methyl group. Neither source
  in that pair establishes free phenol tolerance.

## Which pairs failed, and why?

Five pairs lacked a qualifying partner match in at least one resolved
reaction. One of those contained the unresolved two-product C20 record.
The sixth pair used a pooled three-stage observation that did not establish
the necessary step attribution. Both proposal reviewers saw potentially
useful context in all 12 pairs. The graph and source checks limited credit
to six. All six survived a sensitivity check that excluded every record
without a declared single stage. Under that stricter rule the two groups
had 16 and 18 distinct locally supported systems, respectively.

**A product constraint can hide useful one-sided evidence.** The C16
electrophile check required a product NH, reflecting the target aniline.
That condition also excluded a [cyanopyridine analogue](data/complement/review.html#L53)
coupled with a cyclic secondary amine. In a separate diagnostic, keeping
the aryl motif and formed C–N bond fixed while relaxing only the product
nitrogen hydrogen count recovered three single-stage literature matches
instead of zero. One was the excluded citation. Its amine differs, so it
cannot establish the aniline transfer.

```python
from precedent_poc import Database

with Database() as db:
    lit = db.reactions(source="literature_reaction_dataset", formed_bond="C-N")
    for nitrogen in ("NH", "N"):
        query = f"[c:1]1(Cl)ncc(C#N)cc1.[#7:2]>>[c:1]1([{nitrogen}:2])ncc(C#N)cc1"
        hits = lit.at_site(query)
        print(nitrogen, sum(r.stage_count == 1 and bool(r.reference.strip()) for r in hits))
```

This [post hoc check](data/complement/partner_probe.json) covered all eight
questions. Only the C16 secondary citation changed aryl-match status among
the 12 pairs. The original grades remain frozen. Use the existing query
flexibility for a focused follow-up on one partner and keep the full
two-partner criterion for local support.

## Cost of showing the evidence

The 12 extra entries added 1,209 tokens, about 21% over the same optional
answers with only first citations. A [local display experiment](data/complement/compact.json)
kept the full IDs in a Python list and substituted a short integer reference
in the answer. It preserved every chemistry field and reduced the optional
answers from 7,024 to 4,880 tokens, about 31%. All eight original answer
objects were reconstructed exactly and all 59 distinct observation IDs
resolved against the pilot. Short references have meaning only with their
own saved list. Use the full IDs for durable evidence.

These estimates use `o200k_base` on minified JSON. They exclude the local
lookup list, model reasoning, prompts and tool traces. This was an offline
size check. The agents used full IDs during the trials.

## Design and limits

The [eight development targets](checks/paired_questions.json) and original
50,000 records were reused from the [previous pilot](PAIRED.md). Four pairs
of fresh sessions received identical target pairs and Python access, with
only the citation allowance changed. Both groups could abstain. A separate
scan of all 10,637 literature records indexed for C–N formation reproduced
all 287 local matches and their original detail levels by ID. One-sided
evidence required a resolved, retained aryl C–N edit with at least one
frozen partner motif. Conflicting site patterns could not earn pair credit.

A masked condition reviewer checked 91 citations with 51 distinct reference
strings, including 15 multistage citations. Eleven had unclear attribution.
Two proposal reviewers separately assessed the rationale, new feature,
same-system chemistry and source separation. They agreed on the six pairs
after the checks. Both used the same condition review and model family.
A different ID and different reaction were required for incremental credit.
The two sources could use different solvents or precursors. Their ingredients
could not be combined into a new reported recipe.

One run per target and group, familiar questions, shared model biases and
stored positive examples limit generalization. There was no publication
recheck, independent chemist review or experimental validation. This is a
development comparison of evidence, without estimates of reaction success.

[Replay instructions](data/complement/RUN.md) · [Scores](data/complement/scores.json) ·
[Pair diagnostics](data/complement/metrics.json) · [Coverage](data/complement/coverage.json)

