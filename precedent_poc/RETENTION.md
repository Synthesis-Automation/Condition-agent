# Which evidence should survive a second search?

[Browse the 12 targets and citations](data/retention/review.html) ·
[Inspect the source checks](data/retention/audit.html) ·
[Protocol](checks/retention_protocol.md) · [Local replay](data/retention/RUN.md)

**Keep the original citations available when revising a shortlist.** On
this panel, accepting every edit reduced the total from 44 supported
choices to 39. Holding four replacements for review recovered two choices.
Both gains came from one target and one proposed alternative. Stage count
alone makes a poor decision rule.

**Five is a ceiling.** Only one of the 24 revised lists with holds reached
five distinct supported systems. A shorter list can show how far the
evidence goes. Keep partial analogues accessible alongside it.

## What changed in the shortlists?

Each of 12 new hypothetical targets had one starting list and two fresh
follow-ups from that same list. One pass was open-ended. The other
invited a site search for a missing nearby feature. Each could edit up to
two slots. We replayed the same edits twice, accepting all or holding
replacements of single-stage sources by multistage or unknown-stage
records. A hold leaves the original in place and keeps the proposed
alternative separately for review.

| Across lists | Lists | Start | Accept edits | With holds | Better / tied / worse vs accepting edits |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ordinary | 12 | 22 | 21 | 22 | 1 / 11 / 0 |
| Targeted | 12 | 22 | 18 | 19 | 1 / 11 / 0 |
| Total | 24 | 44 | 39 | 41 | 2 / 22 / 0 |

Counts are sums of distinct systems **within each list**. Each starting
list appears twice in the total. The 59 original proposals and 18 edits
(16 replacements and two additions) cited 73 distinct database observations.
All 77 citations resolved. A system counted once when a source matched
both reacting partners at the retained product bond and supported the
claim with defensible attribution to the step. The reviewers grouped minor
variations by principal catalyst and ligand or activation chemistry.
With holds, 33 supported systems matched at least one additional local
detail, up from 31 as submitted. Both versions covered 19 of 24 lists
with at least one supported system.

### What did the 18 edits add?

In a [post hoc check](data/retention/changes.json), both readings gave the
same breakdown. Four edits met the local criteria. Three repeated systems
already on the starting list and only one added a new supported choice.
Of the other 14, nine matched just the electrophile motif, two just the
other partner and three neither. A partial analogue can still inform a
specific question such as functional-group tolerance. Keeping its citation
separate avoids losing the strongest support for both partners.

- **[C35](data/retention/cases/C35.html#B1P11)**. Both passes proposed the
  same CuI / DL-proline precedent for different slots. It preserved a
  nearby ester but used morpholine in place of piperidine. Its two-stage
  ingredient list also lacked step assignments. Retaining the originals
  protected a different copper system in each pass. The structural mismatch
  alone disqualified the replacement, so the gains cannot be attributed
  to stage count alone.
- **[A11](data/retention/cases/A11.html#B4P16)**. Both passes proposed the
  same three-stage record. Its procedure explicitly assigns HBTU and
  DIPEA to amidation before debenzylation. Neither this fused diamine
  nor the starting analogue matched the required local pair. The two
  holds were ties. All 12 local matches in the database were multistage.
- **[C37](data/retention/cases/C37.html#passes)**. Both passes replaced a
  copper precedent with another direct substitution. That option was
  already represented. All the records involved were single-stage.
  The targeted passes on [C33](data/retention/cases/C33.html#passes)
  and C35 also lost a local match. These four losses survived the holds.
- **[A12](data/retention/cases/A12.html#B4P12)**. The ordinary pass added
  the first supported system for this target. The HATU precedent retains
  the hydroxyethyl group but lacks the target's pyridyl chloride.
  This was the only net gain over a starting list after holds.

## Can the tool distinguish an amine from a lactam?

The broad queries deliberately shared the same local motifs within each
C–N pair. The [pilot check](checks/retention.py) adds one constraint to
the existing `at_site` query. At the specific nitrogen forming the new
bond, it tests whether a carbonyl carbon was directly attached **before**
the reaction. A distant carbonyl or a new amide bond cannot satisfy it.

| C–N pair | Shared broad hits per target | Amine hits | Lactam hits |
| --- | ---: | ---: | ---: |
| Indoline / oxindole | 7 | 4 | 3 |
| Piperidine / 2-piperidone | 26 | 17 | 9 |
| Pyrrolidine / [2-pyrrolidone](data/retention/cases/C38.html) | 29 | 28 | 1 |

To reproduce the last row from the repository root, keep the selections
in Python and change only the constraint on the incoming N. The two
selections below returned the same observation IDs as the frozen queries.

```python
from precedent_poc import Database

with Database("precedent_poc/data/scale/precedents.sqlite") as db:
    cn = db.reactions(formed_bond="C-N")
    query = "[c:1]1(Cl)ncccc1.[NH;{}:2]1CCCC1>>[c:1]1(-[NH0:2]2CCCC2)ncccc1"
    amine = cn.at_site(query.format("!$([#7]-C=O)"))
    lactam = cn.at_site(query.format("$([#7]-C=O)"))
    print(len(amine), len(lactam))  # 28 1
```

The 124 broad target–record matches count each shared pool twice by
design. The control split those pools into 62 matches. This fraction
cannot be generalized to the database. The three Suzuki and three amide
queries kept all 1,495 and 433 matches respectively. A full scan of
100,000 literature observations reproduced both query results by ID
for every target. Graph resolution failed for 29,435 observations,
which could not contribute a confirmed match.

All 34 proposals that met the broad motifs also passed the nitrogen
check. **The narrower query exposed sparse coverage without changing
any trial score.** Agents could use the existing site search. They
did not see the grading motifs. This comparison measures retrieval
and scoring, with no test of forcing agents to use the narrower query.

## How much can we infer from the records?

Two masked AI readings agreed on the final counts and qualifying
citations. They disagreed about the proposed identity of one catalyst
in [C33](data/retention/cases/C33.html#B1P20), outside the local motif.
Two additional readers agreed with all 16 sampled nitrogen assignments.

For a separate diagnostic, we paired single-stage and multistage
observations for the same target by rank on additional structural detail.
The two records in each pair describe different reactions.

| Assignable conditions in 15 pairs from 8 targets | Reader 1 | Reader 2 |
| --- | ---: | ---: |
| Single-stage source only | 11 | 10 |
| Multistage source only | 0 | 0 |
| Both | 2 | 3 |
| Neither | 2 | 2 |

Both readers accepted explicit step evidence for
[POCl3 addition](data/retention/audit.html#E24) and
[catalyst preparation and use](data/retention/audit.html#E25).
They differed on [E15](data/retention/audit.html#E15), where a note
identifies the Suzuki step but leaves the ingredients pooled. Seven
of the 30 diagnostic records also appeared in the submitted citations.
The diagnostic votes contributed nothing to the shortlist scores.

This development study follows the [earlier comparison](REFINE.md).
The panel was selected for specific challenges. Sessions shared blocks
of three questions and the reviewers used the same model family.
We checked stored literature records without a full-paper audit, bench
experiments, independent chemist review or untouched evaluation.
The pilot API, production recommendations and database are unchanged.
