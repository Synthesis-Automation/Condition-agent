# Single-step selection experiment, v1

The question is whether the reactions used to extract a template help select
the reported precursors when the target and proposed disconnections are fixed.
This is development research. Do not select or tune on the project's untouched
evaluation set.

## Before scoring

- Build the historical operator library on 32 literature and 32 USPTO shards
  selected by a seeded hash of source file names. Merge the original ledgers.
  Require the local evidence links to match the training support table exactly.
- Sample 160 targets per source from retained examples in 24 other shards per
  source. Select 10–36 heavy atoms, distinct reaction IDs, one per known
  reference, distinct products even ignoring stereo and isotope labels.
  Exclude all such overlaps with training before candidate generation.
  This measures previously admitted chemistry. Document aliases, patent
  families and related series may still cross the split.
- Freeze ten or fewer proposals from the existing specificity ladder with
  50 template applications and 16 verification attempts per level. Record
  no-hit cases. Every comparison uses the same proposals and candidate IDs.
- Separately replay the 48 previously evaluated Chemistry by Design development
  targets using their saved production lists and the corresponding full
  library. Confirm provenance, source labels and known overlap exclusions.
  Do not pool the panels. The search budgets and training sets differ.

## Selection rules

Compare the existing order with two identical nearest-analogue rules. One
sees the up-to-eight retained examples, the other sees the complete training
links for that candidate's exact template. Score the product and each
contributing precursor against **one** observation. Use the existing Morgan
fingerprints and Tanimoto similarities. Take the geometric mean across
molecules, assigning precursors one-to-one for maximum agreement. Use one
to three components per side of the precursor comparison. Other arities,
unresolved contributor sets and transfer-blocked rows give no score.
Keep candidates in place when evidence is unavailable, the signature is
unverified or a compatibility warning applies. Break ties with the original
order. Include a product-only comparison to isolate what the partners add.

The primary endpoint is exact, stereo-sensitive precursor-set recovery at
rank 1. Report paired gains and losses, top 3, top 5, reciprocal rank and
coverage of the frozen list, including misses. A different valid route
can lose this test. Similarity and observed yields are not calibrated
probabilities. No yield or number of papers enters the selection rule.

## Agent check

For a small masked crossover, choose up to 12 cases per source by a fixed
hash, each with at least three eligible distinct proposals and a reported
answer among the first five. Randomize the display order deterministically.
Show the same structures with or without the closest source reactions and
their available experimental context. Use separate reviewers without the
answer key, file access beyond their assigned packet, or web searches.
Counterbalance the treatment by source and reviewer. This conditional task
tests choice among proposals. It cannot measure end-to-end coverage or
establish an advantage over an agent with live web access.

Keep scores, misses and changed decisions inspectable. A positive point
estimate alone does not justify changing the production ranking. Revisit
generation if the correct precursor set seldom enters the list.
