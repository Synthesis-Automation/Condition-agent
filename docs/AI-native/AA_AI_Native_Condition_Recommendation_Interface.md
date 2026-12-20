# An AI-native Python interface for reaction condition recommendation

19 December 2026 · Concept proposal · The Python examples illustrate a proposed API

[Start with the current workspace](readme.md#start-with-one-question) for
executable examples. The [interface audit](workspace_discovery.md) describes
the default tools and when to reach for specialized views.

[Try the implemented Python example](readme.md#search-by-a-missing-partner-feature)
to compare two reactions, reuse a missing feature in a search and inspect the
resulting observations. The [shared precedent library](precedent_library.md)
now exposes RDKit graphs, bond searches, source reports and route navigation
through `w.precedents()`. The wider `reactiondb` interface below remains a proposal.
The [condition review guide](condition_reviews.md) shows how to resume a search,
test a SMARTS pattern at an edited atom and check each source recipe against the target.
The implemented review also supports exact ingredient inventories, caller-defined
groups and [source export by row ID](condition_reviews.md#export-evidence-by-review-row-id).
The agent can describe what a selected report supports while the tool attaches
its original ingredients, outcome and citation.

## 1. The central idea

**Give an agent the same freedom to investigate experimental evidence that
RDKit gives it to investigate molecular structures.**

The agent chooses which chemical question to ask next. Deterministic software
establishes what the structures show, retrieves observations, checks proposed
recipes and preserves the evidence. A chemist can then inspect the reasoning
behind a recommendation and decide whether the evidence is sufficient.

The most important interface property is that **an observation can become the
input to the next query**. If a comparison finds that a precedent lacks a nearby
ring nitrogen, the agent should be able to pass that exact feature back into
the search. It should not have to reconstruct the feature from a sentence,
guess atom indices or write a new search algorithm.

## 2. What to borrow from RDKit

RDKit gives Python users familiar chemical objects. Starting from a molecule,
an agent can inspect atoms and bonds, select a substructure, calculate a
descriptor and use the result in a custom analysis. The package authors do
not need to anticipate every question a chemist might ask.

The equivalent objects for reaction evidence would be a reaction, an edited
site, a local environment, an experiment, a measured outcome, a recipe and a
collection of precedents. They should work together in ordinary Python.

| Design principle | What the agent should be able to do |
|---|---|
| Small operations | Inspect one site or compare two experiments without running an entire recommendation workflow. |
| Composability | Pass an object returned by one operation directly into another. |
| Inspectability | See matched, missing and unresolved features, including how they were derived. |
| Discoverability | Learn the interface through predictable names, type hints, docstrings, examples and useful errors. |
| Programmability | Use loops, filters, RDKit and DataFrames to test an unanticipated hypothesis. |
| Fast feedback | Reuse a session, batch comparisons and continue a bounded search from where it stopped. |
| Compact results | See decisive facts first and retrieve the full record or source passage on demand. |
| Traceability | Recover the precise observation, source location, measurement basis, software version and search scope behind a claim. |

## 3. A worked C–N coupling investigation

Suppose a chemist wants to couple 2-aminopyridine with an aryl bromide while
retaining an aryl chloride and a nearby nitrile. Does an experiment using
aniline establish enough of the chemistry to justify its conditions?

In development case D03, our existing partner comparison found the chloride
and nitrile in matching positions on the aryl partner. It also found that the
aniline example lacked a ring nitrogen two bonds from the reacting nitrogen.
The example informs halide selectivity. Transfer to 2-aminopyridine remains an
open question.

The following sketches use the placeholder package name `reactiondb`. They
describe the desired interaction and are not executable against today's API.

### Start with the graph and inspect the search

```python
import reactiondb as rdb

db = rdb.open()
rxn = rdb.Reaction.from_smiles(
    "N#Cc1cc(Cl)ccc1Br.Nc1ccccn1>>N#Cc1cc(Cl)ccc1Nc1ccccn1"
)

for center in rxn.reaction_centers:
    print(center.bond_changes)
    print(center.environment(radius=3))

exact = db.search(reaction=rxn, match="exact")
print(exact.summary(), exact.coverage)
```

An exact result should expose the reaction partners, material forms,
stereochemistry, measured outcomes and source. An empty result should say
whether the search completed, hit a bound, timed out or lacked an index.

### Turn the missing feature into a follow-up search

If exact evidence is insufficient, the agent can inspect close analogues,
identify a gap and search for examples that address it.

```python
analogues = db.search(reaction=rxn, match="local_environment")
follow_ups = []

for experiment in analogues.take(5):
    comparison = rxn.compare(experiment.reaction)
    print(experiment.id, comparison.covered, comparison.unresolved)

    for feature in comparison.missing:
        if feature.kind == "heteroaryl_nitrogen" and feature.distance_to_edit == 2:
            focused = db.search(
                reaction=rxn,
                required_features=[feature],
                exclude_observations=[experiment.id],
            )
            follow_ups.append(focused)
            print(focused.summary(), focused.coverage)
```

The feature should carry its originating reaction, corresponding partner,
atom references, graph distance, certainty and definition version. If partner
alignment is ambiguous, expose the ambiguity. A group on the wrong partner
cannot satisfy the requirement.

The agent could also hold the electrophile fixed while varying the amine,
hold the amine fixed while varying the electrophile, or relax one local
constraint at a time. Evidence from two complementary partial matches should
remain two observations. Neither demonstrates that both challenges were
solved together.

### Inspect outcomes before selecting a recipe

```python
for focused in follow_ups:
    for experiment in focused.take(3):
        print(experiment.source.locator)
        print(experiment.recipe, experiment.outcomes)
        print(experiment.procedure.missing_fields)

        check = db.assess_recipe(reaction=rxn, recipe=experiment.recipe)
        print(check.compatibility, check.experimental_evidence)
```

Each outcome should identify the product, value, measurement method and
stage. The agent should be able to inspect poor yields, zero, trace,
unmeasured outcomes and products formed at competing sites.

In development case T05, one N-methyl pyridone preparation gave **15% at the
desired site and 51% at a competing site**. Both observations matched the
stated recipe fields. They belong to one preparation, as documented in
[CA2899967A1, pyridone substitution, step 3](https://patents.google.com/patent/CA2899967A1/en).
The proposed substrate was N-ethyl. A useful answer should surface the
unfavorable selectivity and explain why the proposed substrate remains
uncertain. Matching recipe fields alone cannot establish that relationship.

## 4. How this fits our codebase

Keep the current high-level recommender available as a convenient starting
point. Add a thin Python interface over the existing domain packages. The
same underlying operations can also serve the CLI, MCP and REST clients.

| Existing layer | Responsibility |
|---|---|
| [reactive_taxonomy](../../reactive_taxonomy/) | Parse structures, derive edits, align partners and describe local environments and competing sites. |
| [condition_registry](../../condition_registry/) | Resolve substance identities, contextual roles, quantities and recipe variants while preserving raw identifiers and uncertainty. |
| [condition_recommender](../../condition_recommender/) | Retrieve and qualify observations, apply compatibility rules, compare recipes and rank candidates. |
| [Scientific workspace](../../chem_coworker/scientific_workspace/) | Expose Python objects, record calls and custom analyses, preserve source evidence and support resuming an investigation. |
| Agent | Form hypotheses, choose searches, challenge weak evidence, explain transfer and decide when to abstain. |

The current workspace already supports sessions, help, compact call summaries,
artifact inspection and recorded Python execution. Build on those capabilities.
Keep chemistry rules in their owning packages and retain one canonical
recommendation path. Named reaction families remain optional annotations.

## 5. What to build first

1. **Make comparisons reusable.** Extend the existing
   [condition evidence inspection](../../condition_recommender/investigation.py)
   with [partner-specific comparisons](../../reactive_taxonomy/step_precedent_context.py).
   Return typed features with stable identifiers alongside readable summaries.
   Preserve unknowns and distinguish unavailable correspondence from a mismatch.
2. **Make experimental collections programmable.** Support exact searches,
   joint local matches, fixed-partner searches, competing outcomes and explicit
   relaxation of selected features. Provide pagination, exclusions, source
   grouping and a DataFrame export that preserves observation and preparation
   IDs. Keep admission and compatibility gates for positive recommendations.
3. **Expose recipe-specific evidence.** Wrap the existing
   [recipe evidence assessment](../../condition_recommender/step_recipe_evidence.py)
   in the workspace. Separate chemical compatibility, agreement with reported
   conditions and observed outcomes. Bind the check to the complete proposal.
   A changed solvent, quantity, stage or temperature requires a new check.
4. **Improve access to original procedures.** Retrieve bounded page ranges,
   adjacent pages and scheme images from supporting information. Link each
   claim to a source locator. Keep conflicting accounts visible and distinguish
   a whole-reaction match from a separately identified product in a mixture.
5. **Make iteration inexpensive.** Prepare the existing search worker once per
   pinned session, report readiness and separate startup cost from query cost.
   Preserve cancellation and record incomplete searches. Keep large results
   outside the agent's prompt until requested.

## 6. How to evaluate the interface

The earlier benchmark supplied selected leads before the agent could choose
its searches. A new experiment should measure what agents accomplish when
they control the investigation.

Compare three interfaces to the same underlying chemistry and data.

| Group | Interface |
|---|---|
| A | Current high-level recommendation functions |
| B | Individually callable operations with structured JSON inputs and outputs |
| C | A composable Python object interface with the same underlying operations as B |

Hold the model, RDKit access, source access, candidate eligibility, time
budget and answer limits constant. Include initialization in the total cost.
Comparing B and C isolates the effect of the programming interface more
closely. Comparing A with the others also tests the value of finer-grained
access.

Measure source-verified relevance, time to the first verified example,
important adverse evidence found, unsupported endorsements, justified
abstentions, token use, API errors and recovery. Have independent chemists
review the evidence without seeing the interface assignment. Reserve some
questions that were never used in designing the interface.

**The strongest test is whether the agent can answer a new chemical question
by composing existing operations, without asking a developer to add another
special-purpose tool.**

## Related work

- [Scientific workspace and available operations](readme.md)
- [AI-native scientific tools architecture](AI_Native_Scientific_Tools_Design.md)
- [Retrosynthesis findings and future directions](AA_retrosynthesis_findings_and_future_directions.md)
- [Implementation roadmap and release gates](../new/type_agnostic_reaction_recommendation_implementation.md)
- [Local 30-reaction development study](../../results/ai_native/medchem_conditions_20261219/REPORT.md)
- [Local interface replay and worked examples](../../results/ai_native/condition_tool_design_20261219/DESIGN.md)

The local investigation files live under `results/ai_native/` and may be
absent from other checkouts. The examples describe development observations.
Independent chemistry review and experimental validation remain pending.
