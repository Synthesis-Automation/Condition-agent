# Retrosynthesis research — recent findings and future directions

19 December 2026 · Development studies · Independent chemist review pending

## 1. Overall conclusion

**Let the agent draft independently, then use local data and web search to
find overlooked construction strategies and verify the evidence for each one.**

Our goal is to maximize the number of genuinely different, chemically
plausible routes per target with experimental support for the steps that
distinguish them. Changing a reagent or reordering the same bond formations
usually adds little strategic diversity.

The strongest baseline is an agent with RDKit and web access, including the
option to try again independently. Local precedents have helped in specific
cases. These small studies have yet to demonstrate a consistent advantage
from supplying them by default.

## 2. What we learned

| Investigation | Main finding |
|---|---|
| [Local precedent retrieval](../../results/ai_native/route_evidence_20261219/index.html) | Both groups passed both model reviews on 8 of 10 targets. Local leads were available for 4 targets. |
| [Exact intermediate search](../../results/ai_native/intermediate_finder_20261219/index.html) | Across 77 drafts for 29 targets, only 21 of 189 selected intermediates appeared in indexed route trees. |
| [Alternative intermediate preparation](../../results/ai_native/intermediate_finder_20261219/branch.html) | One verified upstream replacement emerged, on a known positive control. It retained the downstream strategy. |
| [Analogue-based alternative construction](../../results/ai_native/analogue_constructions_20261219/index.html) | Web + RDKit passed the development criteria on 7 of 8 targets. Adding local analogues passed on 6 of 8. Both passed on 5 of 6 drug-like targets. |
| [Second independent attempt](../../results/ai_native/analogue_constructions_20261219/methods.html) | Among four targets with local leads, analogue assistance and a second independent web attempt each added a qualifying strategy on two targets. The targets differed between approaches. |

### Preserve independent generation

The agent can generate sophisticated synthetic ideas from pretrained
knowledge. RDKit helps check structures and reason about bond changes. Local
datasets and original publications provide experimental observations.

In the analogue trial, an agent first drafted a route using RDKit without
web access. Two new sessions received the same draft, RDKit, live web access
and 360 seconds each. One also received local analogue leads when available.
Median time charged was 94 seconds for web and RDKit alone and 133 seconds
with analogue retrieval.

The one additional failure in the assisted group occurred on a Seed target
for which no local lead was supplied. The route omitted a stereochemical
separation from its sequence of structures. The trial does not establish
that retrieval suppresses creativity. The second-attempt comparison was
added after the trial began and remains exploratory.

### Local data can reveal a different construction

**Apararenone was the clearest success.** The original draft closed an
aliphatic C–O bond. The assisted proposal closed an aryl C–O bond using a
different oxygen source and changed the sulfonamide disconnection.
[US8541404B2, Synthesis Examples 13–15](https://patents.google.com/patent/US8541404B2/en)
reports three steps to the relevant bromo intermediate. The proposed change
in ring-closure conditions and the later steps remain unverified.

Exact searches remain useful when an intermediate is already known. In the
29-target study, a reported two-step preparation of 5-fluorooxindole replaced
three proposed steps while preserving five others. Track this kind of
upstream improvement separately from a new strategy for assembling the target.

### Measuring genuine diversity is difficult

Two routes can look substantially different while ultimately constructing
the same strategic bonds. Both alternative FX-909 submissions changed the
sequence but repeated the strategic bonds of the initial draft.

Of the 13 proposals that passed the analogue trial's development criteria,
**one** had a complete graph comparison confirming a different strategic
construction. **Twelve** comparisons remained indeterminate. Those cases may
contain genuine alternatives. The available atom histories could not resolve
them. The two masked reviews used the same model with proposal order reversed.

### A citation can support less than the agent claims

The [source audit](../../results/ai_native/analogue_constructions_20261219/evidence.html)
examined 16 claimed distinctive reactions. Six had exact experimental support
at the stated scope. Ten relied on related substrates or evidence covering a
different part of a sequence.

Examples included a different positional isomer, a different amino ester
and an intermediate inferred from the endpoints of a multistep sequence.
Even an exact substrate and product match leaves proposed changes to
conditions and the rest of the route to be assessed separately.

## 3. Tool development priorities

| Priority | Tool | Purpose |
|---|---|---|
| 1 | Experimental precedent verifier | Establish precisely what the original publication demonstrates. |
| 2 | Strategic route diversity analyzer | Determine whether routes construct the target differently. |
| 3 | Analogue-based alternative construction finder | Discover overlooked strategic joins when exact examples are scarce. |
| 4 | Precedent-based feasibility scorer | Promote routes with strong, relevant experimental support. |
| 5 | Condition recommendation | Help translate promising proposals into experiments. |
| 6 | Larger retrosynthesis template library | Supply additional disconnection ideas where useful. |

The first two tools also make it possible to measure the value of the others.

The **precedent verifier** should compare the proposed step against the
original experiment, preserving substrate identity, regioselectivity,
stereochemistry, conditions, outcome and source location. It should distinguish
exact observations, close analogues, more distant transfers, contradictory
or adverse evidence, and insufficient evidence.

**Strong positive evidence should promote a route. Missing coverage should
remain neutral.** Flag explicit contradictions and adverse outcomes separately.
Keep reported yields and confidence in transfer to a new substrate distinct.

The **diversity analyzer** should trace the origins of atoms and strategic
bonds through the entire route, identify repeated constructions and retain
unresolved comparisons whenever correspondence is ambiguous.

## 4. Recommended workflow

1. **Generate independently.** Produce several drafts with the agent and RDKit.
2. **Compare strategies.** Group routes by the major bonds and rings they form.
   Preserve the original drafts and flag incomplete comparisons.
3. **Search selectively.** When proposals converge, search for alternative
   constructions. When a difficult intermediate or step lacks support, search
   the route database, related substrates and original literature.
4. **Verify the evidence.** Check the experiment behind each distinguishing
   step and explain any transfer to the proposed substrate.
5. **Select a diverse portfolio.** Retain promising distinct strategies, show
   their strongest evidence and identify the assumptions still to be tested.

## 5. Next investigation

### Phase 1 — Improve verification

Use the 16 audited literature claims to test the precedent verifier and
the 12 unresolved route comparisons to improve strategic bond tracing.
Keep these cases in the development set.

### Phase 2 — Run a controlled evaluation

Select fresh targets with an emphasis on drug-like compounds and include
challenging natural-product-like controls. Keep the evaluation separate
from development examples by scaffold and publication.

| Group | Method |
|---|---|
| A | Multiple independent agent attempts with RDKit and web access |
| B | Independent drafting followed by local analogue searching, with RDKit and web access |
| C | Independent drafting followed by diversity-guided retrieval and experimental verification, with RDKit and web access |

Use the same model and comparable total budgets. Count retrieval time and
allow the baseline to spend its budget on additional independent attempts.
Apply the same final assessment to all groups. Use blinded independent
chemist review and allow reviewers to reject every proposal.

**Primary metric — number of genuinely distinct, chemically credible,
precedent-supported strategies per target.**

Report exact and transferred support separately, together with additional
strategies discovered, false endorsements, unresolved comparisons, cost and
time. Keep yield as a secondary consideration.

## 6. Longer-term direction

Continue investing in structured experimental knowledge, particularly
accurate reaction structures and atom correspondence, complete experimental
sequences, original publication and patent provenance, substrate scope,
limitations, unsuccessful reactions and indexing by construction strategy.

**Build the precedent verifier and strengthen the diversity analyzer next.**
Those capabilities will help us determine when analogue search, templates
or another independent attempt gives the chemist a genuinely useful option.

## Investigation reports

These links open the generated reports in the local workspace.

- [Route evidence and agent comparison](../../results/ai_native/route_evidence_20261219/index.html)
- [Exact intermediate alternatives — 29 targets](../../results/ai_native/intermediate_finder_20261219/index.html)
- [Analogue-based alternative construction — 8 targets](../../results/ai_native/analogue_constructions_20261219/index.html)
- [Side-by-side route review](../../results/ai_native/analogue_constructions_20261219/routes.html)
- [Original experimental evidence audit](../../results/ai_native/analogue_constructions_20261219/evidence.html)
