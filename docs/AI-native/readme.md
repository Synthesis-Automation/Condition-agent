# Scientific workspace and local agent conversations

Status: local development implementation; independent chemistry review remains pending.

## Start with one question

[Create a local investigation](#start-an-investigation) or open an existing one.
The three starting examples are available without running a scientific call.

```python
from chem_coworker.scientific_workspace import ScientificWorkspace

w = ScientificWorkspace("results/ai_native/my_investigation")
print(w.help())
```

| What do you need? | Start here | Inspect |
|---|---|---|
| [Conditions for a reaction](condition_reviews.md) | `q = w.conditions(reaction_smiles)` | `pool = q.search()`, then `review = q.review(pool)` |
| [Reported chemistry for a compound](precedent_library.md) | `db = w.precedents()` | `page = db.find_molecule(smiles)` |
| [Material and stock evidence](materials.md) | `m = w.materials()` | `checks = m.check_many(inputs)` |

For one entry use `w.help("conditions")`. The same lookup accepts up to ten
public workspace method or operation names, including `w.help("capabilities")`.
For a method on a returned object,
use Python `help(pool.at_site)` or `help(db.get_observations)`. For example,
`w.help("get_observations")` describes the underlying operation that shares
that name. Check `w.capabilities()` if an index is missing.

## Inspect a few results at a time

Print `result.preview()` and expand a displayed row with `result.get(id)`.
Use `columns=[...]`, `offset=10` or `limit` up to 50. Keep the records in
Python for filtering and RDKit checks. Read a saved call via `w.preview(ref)`,
`w.call_summary(ref)` or `w.inspect_artifact(ref, path=...)`.

Use the same examples and views from the command line.

```powershell
python -m chem_coworker.scientific_workspace help $workspace
python -m chem_coworker.scientific_workspace help $workspace conditions
python -m chem_coworker.scientific_workspace preview $workspace $reviewRef --columns source ingredients yield --limit 5
```

In a condition review, compare the reacting site and both partners. If a
filtered search has already been reviewed, `review.for_leads(subset)` restores
the review IDs. Only these IDs and their original review reference belong
in [the evidence export](condition_reviews.md#export-evidence-by-review-row-id).
Open [ingredient groups](condition_reviews.md#inspect-literal-ingredients-and-tentative-groups)
only when they help distinguish a crowded set of reports.

See the [interface audit](workspace_discovery.md) for how the different IDs
work and the [paired pilot](compact_interface_pilot.md) for the measured cost
of each view and how to expand a compact record.

The [ten-reaction evaluation](condition_task_panel.md) compares two fresh
agent selections with the first five indexed reports per target. It covers
six difficult C–N reactions and three examples where checking the publication
clarified an ingredient or its role.

## Retrosynthesis in scientific chat

For open route design, start with independent drafts. Compare
the rings and large fragment joins made throughout each route before showing
the agent more leads. Use local data and web search selectively to challenge
convergent proposals or investigate a critical step. A question about a
specific reported experiment can start at its source.

The [short route guide](../../chem_coworker/scientific_workspace/task_playbooks/retrosynthesis.md)
and [search reference](../../chem_coworker/scientific_workspace/task_playbooks/retrosynthesis_search.md)
are advisory. Every scientific chat uses the same workflow with project
tools, task guidance and structured answers. The main prompt includes the
decision guidance. Detailed guides remain available on demand.

Prefer distinct strategies with relevant experimental support. Keep exact
structure matches, measured outcomes, recipe changes and analogue transfers
separate. Inspect the original experiment and the full exact lookup for
critical steps, including blocked records and unverified stereo. The comparison
shows exact zero or trace results separately, even with supporting analogues.
Keep search gaps neutral and incomplete bond histories unresolved. Neither
the comparison nor the agent's preference certifies feasibility.

The default scientific chat launcher checks the optional local route indexes
at startup. See [setting up both indexes](alternative_constructions.md#use-both-indexes-in-scientific-chat).
The **Agent & environment** panel shows file availability for new chats.
Each prompt marks operations with missing or incompatible prerequisites
according to the saved workspace. Scientific checks still run on use.

For a single optional tool alongside Python, RDKit and web search, see
[Experiment A · finding how a scaffold was built](scaffold_pilot.md).
The agent selects a connected core. The search groups source reactions by
which bonds they formed there and shows possible placements on the target.

For multistep plans, [Experiment B · searching source routes](route_pilot.md)
adds one optional operation, `find_similar_routes`. It returns source-linked
reaction sequences for analogues of a target or proposed intermediate.
The evaluation includes a second independent baseline for each target.

When proposals converge, [search for alternative constructions](alternative_constructions.md)
with one optional operation, `find_alternative_constructions`. It searches both
mapped fragment examples and steps inside multistep trees, with exclusions for
previously proposed joins. This requires an additional route-step index.

After an independent first proposal, use
[`find_alternative_branches`](alternative_constructions.md#after-an-independent-draft)
to ask for a previously unused bond site in a chosen core and for source
preparations of specific intermediates. It uses the same indexes. Check
peripheral document leads for earlier experiments on the core. None of
these results affect feasibility scores.

To change how an existing intermediate is made, try
[`find_intermediate_alternatives`](alternative_constructions.md#replace-an-intermediate-preparation).
It selects products from the drafts, compares their complete upstream
preparations with indexed examples and checks how a replacement would
connect. Review the experimental products at their sources before requesting
the combined proposal. The original drafts stay available.

When exact coverage is sparse, use
[`find_analogue_constructions`](alternative_constructions.md#search-related-substrates-after-drafting).
It selects up to four cores from the target or one draft intermediate and
compares the observed joins and substituent environments across possible
placements. Each lead needs a check of the cited experiment and a separate
argument for transfer to the proposed substrate.

For an experiment from a patent or DOI, try
[`trace_experimental_sequence`](alternative_constructions.md#trace-an-experiment-back-to-its-precursors)
to see which earlier observations in the same source could supply its inputs.
This needs only the evidence catalog. The results flag mapped ring constructions,
substantial fragment joins, and breaks in the evidence. Verify the proposed
connections in the original document.

### Reviewing competing retrosynthesis routes

Use `check_route_consistency` to check a proposed route before or after a repair.
It works without a dataset or template library. Supply one forward reaction
SMILES per step, in preparation order, including branches. The optional target
lets the checker compare the final product with the intended structure.

```python
audit = w.run_summary("check_route_consistency", {
    "reactions": ["CCBr.N>>CCN", "CCN>>CCNC"],
    "target_smiles": "CCNC",
})
review = audit["result_summary"]
print(review["status"], review["target_match"], review["severity_counts"])
for item in review["findings"]:
    print(item["step"], item["message"])
    print(w.inspect_artifact(audit["event"]["artifact_ref"],
                             ["result", "findings", item["finding_index"]]))
```

In this draft the final product matches the target, but the second step lacks
a source for its extra carbon. Confirm the intended reaction and the actual
inputs before revising the drawing. Update affected downstream structures and
rerun the complete route. The brief view shows up to four findings, errors and
review items first. The saved call retains all findings and step observations.
An `invalid` report is a completed structural assessment. A `review` finding
can have a legitimate chemical explanation. A `no_findings` result leaves
feasibility open. This operation never alters route ranking.

The checker compares the full isomeric product with the target. An additional
stereo assignment at a position left unspecified by the target is reported as
`more_specific_stereo`. This does not establish that the proposed selectivity
can be achieved. Use plain reaction SMILES, including counterions on each side.
Put any auxiliary agents in the middle field. Names, procedures, CXSMILES and
wildcards are outside this input contract. The last product represents the
target, and every preceding product must occur as a complete input material
in the chain of dependencies feeding it. List one product material per step.

Two useful review prompts are `ADDITIONAL_SKELETAL_EDIT` and
`RETAINED_CENTER_INVERSION`. The first asks whether a supposed single cleavage
would also require insertion or deletion of an internal carbon. The second
compares relative ligand order. When `basis` is `inferred_single_cleavage`, the
assignment is conditional on loss of one terminal fragment. Verify this
assumption against the intended step. An alkene geometry warning likewise
needs review for intentional isomerization.

The full record distinguishes carbon counts, carbon skeleton changes, ring
inventories, distant mapped bond edits, stereochemical reversals and broken
material handoffs. Some warnings reflect real chemistry such as a rearrangement.
Partial or conflicting atom maps are flagged and cannot support inferred stereo
comparisons. For unmapped reactions, the stereo screen requires a single
product, coverage of every product atom and agreement on the local ligands
across a bounded search of at most 80 reactant atoms and 64 distinct matches.
An unassigned or ambiguous site may yield no finding. See
`reactive_taxonomy.route_consistency.check_route_consistency` for direct use
without a workspace. Step numbers start at one. Component and atom coordinates
start at zero within the submitted side and parsed RDKit component.

Restart the scientific chat server and start a new investigation to use the
updated search and evidence contracts. Existing saved answers remain readable.
No index rebuild is needed. Ask for alternatives that address
different synthetic risks and for a step-by-step check of the closest supporting
and adverse experiments. The agent chooses branches and explains its preference.

In Python, request a diverse shortlist for the target or a pivotal intermediate.
The first strategy keeps its usual priority. Further slots favor verified,
symmetry-distinct scaffold joins and ring closures. Remaining slots can hold
variants. The limits on templates and validations apply to **each** specificity
tier, so this option can increase total work. A separate focused search can
probe a particular bond.

```python
search = w.run("disconnect_target", {
    "target_smiles": "COc1ccc(C(=O)NCc2ccccc2)cc1", "top_k": 3,
    "diverse_constructions": True,
})
shortlist = w.call_summary(search)["result_summary"]
print(shortlist["search_diagnostics"]["construction_diversity"])
for item in shortlist.get("construction_proposals", []):
    if "proposal" in item:
        print(item["strategy_rank"], item["status"], item["target_atom_pairs"])
        # Choose whether to keep this step after inspecting its evidence.
        check = w.run("assess_route_step", {"proposal": item["proposal"]})
        print(w.call_summary(check)["result_summary"])
```

The summary offers up to five reusable proposals. Check `displaced_baseline`
for ordinary choices displaced by the diversity preference. They retain their
original ranks and reusable proposals. Their substrate evidence may be better
than that of the additional constructions. Use the same assessment on them.
Each `saved_candidate`
identifies the search, strategy and realization. Add `external_step_id` for a
route proposal. For a step with unresolved correspondence, passing the search
artifact inside the operation arguments as `"evidence_refs": [search.artifact_ref]`
can recover a unique reconstruction
after checks of both complete reaction sides and the structural gates.
Conflicting reconstructions stay unresolved. The recovered mapping describes
a proposal and gives no experimental support by itself.

For source-led exploration, inspect `find_synthesis_precedents` for exact
product components and constructed cores. When a route catalog is pinned,
use a lead's `get_routes_args` with `get_routes` to see adjacent reactions in
`records[].observation_context`. The catalog lookup checks up to two routes per
eligible observation. Verify reactants, retained handles and experimental
details independently. A product hit or inferred connection alone cannot
establish that a proposed step was performed.

For a Level 1 requirement, call `w.run("check_level1_stock_access", {})` in the
investigation worker. The recorded result gives the configured SQLite path and
its read status. Use `assess_starting_material` and `inspect_route_inputs` for
actual structures. For a total operation budget, pass `operation_limit` to
`route_answer`. Each step counts as one operation unless its `operation_count`
specifies more. Set each route's `final_isolation_operations` to the number of
additional final separations, or omit it when unknown. At route selection run
`w.answer_preflight(w.route_answer(proposal))`. Inspect `route_operations`
and use `pending_inspections` to review available precedents before final prose.
The saved comparison's target-bond coverage appears beside the route preference.

#### Looking up a proposed reaction directly

After drafting independent routes, pick the step whose evidence would affect
your decision. Keep any earlier web findings, including adverse reports.
Use `lookup_reported_experiments` to check the proposed forward reaction in
the workspace's pinned `evidence_catalog`.

```python
event = w.run_summary("lookup_reported_experiments", {
    "reaction_smiles": "CCOC(=O)CCc1c(Br)cncc1Br>>O=C1CCc2c(Br)cncc21",
    "limit": 20,
})
view = event["result_summary"]
print(view["status"], view["lookup_complete"], view["truncated"], view["query_warnings"])
for row in view["records"]:
    print(row["observation_id"], row.get("source_url"))
    print(w.inspect_artifact(event["event"]["artifact_ref"], row["record_path"]))
```

Supply concrete structures. Matching compares both material sides including
component multiplicity and stereochemistry. Atom order, component order and
map numbers do not define identity. A middle field must parse when present,
but conditions can differ. Check the original experiment and the measurement
basis before transferring evidence. A link identifies a publication to inspect.
Check the full record for admission reasons and `source_transfer_blocked`,
resolve any mapping warnings and count repeated accounts only once.

Look at each component's `name_basis` and `raw_identifier`. For a charged
SMILES without a source name, a registry name could imply an unsupported
counterion or a neutral metal. In that case the lookup keeps the raw ion
and flags `CHARGED_COMPONENT_REGISTRY_NAME_WITHHELD`. Verify the original
procedure before assigning a salt. The stored recipe remains unchanged.

The `reported_experiments.v2` result keeps individual observations. The
summary previews a subset and flags zero, trace and warning indices within
the returned records. Missing measurements are unknown. When truncated,
repeat with a larger `limit` (default 20, maximum 512). A partial result can
omit failures even if every displayed observation is positive. Catalog v3
uses the reaction index. Catalog v2 also requires the pinned `fragment_index`
and scans at most 512 product candidates. Relative stereo can leave coverage
incomplete. Treat unavailable, incomplete and empty searches as neutral for
route ranking. A different reaction reaching the same product can suggest a
separate proposal, which needs its own review.

When `route_catalog` is pinned, use an observation from the result to
inspect nearby steps in the same source.

```python
if view["records"]:
    context = w.run("get_routes", {
        "observation_id": view["records"][0]["observation_id"],
        "include_tree": True,
    })
    for route in w.store.read_artifact(context.artifact_ref)["result"]["records"]:
        print(route["observation_context"])
```

Check the full experiment and the examples immediately before and after it.
An inferred edge does not establish a continuous batch. A source route can
also stop before a procedure described on the next line of the patent.
When comparing drafts, keep the original leads alongside the final citations.
Record which exact reactions and which conditions each source establishes.

#### Keeping step evidence across drafts

Use `collect_route_evidence` before revising a portfolio and again after
edits. Supply one to five drafts ending at the same target. This call
works offline without an index. Add prior web claims under the appropriate
draft's `evidence` and link completed `lookup_reported_experiments` calls
from the same investigation through `lookup_refs`.

```python
reaction = "CCBr.O>>CCO"
lead = {
    "step": 1, "reaction_smiles": reaction,
    "url": "https://example.org/source", "locator": "Example 7",
}
first = w.run("collect_route_evidence", {
    "target_smiles": "CCO",
    "routes": [{"route_id": "initial", "reactions": [reaction], "evidence": [lead]}],
})
# The URL above is a placeholder for a draft lead.
updated = w.run("collect_route_evidence", {
    "target_smiles": "CCO", "previous_ref": first.artifact_ref,
    "routes": [
        {"route_id": "reordered", "reactions": ["O.CCBr>>OCC"]},
        {"route_id": "changed", "reactions": ["O.CCCl>>CCO"]},
    ],
})
saved = w.store.read_artifact(updated.artifact_ref)["result"]
for group in saved["groups"]:
    print(group["positions"], group["citation_indices"], group["adverse_indices"])
```

In this example only the bromide reaction inherits the lead. Matching
uses the directed reactant and product graphs, including multiplicity,
charge and stereochemistry. Different agent fields can share pointers.
Check conditions independently. Conflicting maps stay unresolved. Review
`unmatched` for newly misassigned citations and `detached_citation_indices`
for earlier steps that have left the portfolio. Saved indices are zero-based
and submitted step numbers start at one.

The default assessment is `lead`. For `support`, `adverse` or `uncertain`,
include `observed` and describe any `transfer` limits. Record the source
`origin` (`draft`, `web` or `review`) and `scope` (`exact`, `analogue` or
`unspecified`). The operation preserves the supplied claims without checking
the literature. `repeated_locators` identifies repeated URL and locator pairs
within a reaction. Give matching reports a shared `experiment_id` only after
comparing the original procedures and observations. Inspect `linked_reports`
and keep all publication links. A lookup can include blocked, zero or trace
observations even when a usable link is present. Coverage and citation counts
have no ranking effect.

When a review is specific to the construction, include the full
`product_bonds` from that step's construction check. Use the position's
`applicable_citation_indices` when reporting support. A different atom
origin can leave the materials unchanged while changing which bond forms.
The source remains in the reaction group and the incompatible step lists it
under `construction_mismatch_indices`.

#### Comparing draft constructions and checking their precedents

Before spending a source-search budget, save two to five independent proposals
for one target. Use forward reaction SMILES in preparation order, including
branches and an exact final product. No index is needed to compare drafts.

```python
target = "c1ccccc1-c1ccc(-c2ccncc2)cc1"
drafts = [
    {"route_id": "A", "reactions": ["Brc1ccccc1.OB(O)c1ccc(-c2ccncc2)cc1>>" + target]},
    {"route_id": "B", "reactions": ["Brc1ccncc1.OB(O)c1ccc(-c2ccccc2)cc1>>" + target]},
]
args = {"target_smiles": target, "routes": drafts}
event = w.run("compare_route_constructions", args)
comparison = w.store.read_artifact(event.artifact_ref)["result"]
print(comparison["groups"], comparison["pairs"])
for route in comparison["routes"]:
    for check in route["checks"]:
        if check["distinguishes_from"] or check["possible_difference_from"]:
            print(route["route_id"], check["step"], check["product_bonds"])
            for request in check["searches"]:
                # Optional, with the fragment index pinned in this workspace.
                leads = w.run_summary("search_fragment_precedents", request)
                print(leads["result_summary"])
```

In this example the two routes form different biaryl bonds. Check access to
the other, preformed biaryl fragment separately. For a route to an intermediate,
search its own step product. The search core can omit remote substituents.
Review the original reactants, competing sites, all bonds of an annulation,
stereo, procedure and outcome. Count repeated publications of an experiment
once. A missing match is neutral.

The comparison uses canonical isomeric target coordinates and retains ring
bonds and cuts with at least three heavy atoms on each side under the
strategic complexity policy. It aligns entire sets under target symmetry.
`same_construction` groups variants by the **observed set of joins**.
`nested_scope` can reflect an advanced starting material. Empty sets and
unresolved symmetry can leave the comparison `indeterminate`. A group count
alone is never a count of viable routes. All supplied routes remain available.

Check `comparison_complete_in_model`, `unresolved_steps`, the trace basis and
warnings. When either draft has unresolved steps, `relation` stays
`indeterminate`. Use `observed_relation` and `possible_distinguishing_steps`
as leads for inspection only. These partial comparisons cannot merge drafts
or promote them. Use plain isomeric SMILES. Extended stereo annotations are
rejected. Validated maps take precedence. For unmapped drafts the checker
tries removing up to two product bonds and seeks consensus over minimum-cut
embeddings of the remaining element and isotope skeleton in the inputs.
These are graph hypotheses. Bond order, charge and stereochemistry are outside
that skeleton model. Handoffs and the target still require exact isomeric
graphs. Single-product steps are required. The search is bounded at 64 product
bonds, 144 input atoms and 512 placements. Ambiguity, competing maps and
limits can prevent attribution. Confirm the interpretation independently.

After inspecting an experiment, add a review to the corresponding draft's
`evidence` list and call the comparison again. Copy `step`, `reaction_smiles`
and the complete `product_bonds` from the saved check. Supply `url`, `locator`,
`observed` and `assessment` (`support`, `adverse` or `uncertain`). Step numbers
start at one. Atom pairs index the returned canonical step product from zero.
An edited step, wrong site or partial claim appears under `unmatched_reviews`.
The checker verifies scope. The reviewer owns the scientific assessment.

`promoted_route_ids` highlights candidates with positive reviews of every
distinguishing check, a resolved comparison within the model and no adverse
or conflicting checked step. Supporting a shared step alone cannot promote a
route. This advisory list leaves route scores unchanged. No check establishes
experimental feasibility. Use the assessed comparison below for a bound
`comparison_ref` when publishing a route answer.

#### Comparing assessed routes

Use `compare_route_proposals` to see which proposed steps form the same bond in
the target, even when their intermediates differ. Each shared bond identifies
its steps. A mapped path follows validated atom correspondences. A local match
identifies steps where a unique bond environment bridges a gap in mapping.
With partial coverage the shared-bond count is a lower bound. With indeterminate
coverage the available evidence cannot establish how much the routes share.
Pass the saved `comparison_ref` to `route_answer` to bind it to the displayed
steps and starting materials. If a route starts later, trim its upstream steps
with `revise_route_branch`, then inspect the inputs and compare the revised route.

The saved `route_comparison.v3` separates operator examples, substrate evidence,
comparable yields, adverse observations, stereochemical gaps, hard conflicts
and search limits. Check `alternatives[].step_evidence.steps` in the artifact.
Use `inspect_route_step` for the reaction structures and closest examples.
Use preflight's `route_selection` for suggested inspections, a matching saved
comparison or arguments for a new comparison when the route scopes are unique.
The browser aligns the evidence with the displayed step numbers. Amber marks
shared target bonds and teal marks other traced bonds. Symmetry-ambiguous
positions are omitted from the drawing. No automatic route score is assigned.

In a step assessment, the selectivity check flags arylation of neutral
2-pyridone or 2-hydroxypyridine when the submitted tautomer leaves the other
N/O attachment unscreened. The check gives the alternate atom and leaves the
product ratio open. In a route answer, use the optional `analogue` field on a
step's source to keep the literature substrate, conditions and outcome together.
Include adverse results when a source reports sensitivity relevant to the step.

For a mapped aryl vinylstannane coupling followed by ketone formation, the step
card shows separate coupling and aqueous hydrolysis checks. The oxygen assignment
is a hypothesis. For ester-to-ketone substitutions proposed with an alkane donor,
the search checks the donor against the operator's mapped examples. When comparing
a published substrate series, include a handle needed later in the explicit
comparison core, at its position in the intermediate. Use enhanced-stereo AND
groups for a known racemic pair. The handoff preserves the pair through resolution
and reports the limits of single-configuration operator evidence.

2026-10-16: optional scoped scientific questions and saved step dossiers now reuse
the existing event store. They track evidence, contradictions and agent-assessed
resolutions without changing chemistry admission, retrieval or ranking. See
[core ownership and semantics](Scientific_Workspace_Core.md#scoped-questions-and-saved-step-dossiers-2026-10-16).
Restart the server and begin a new investigation after this evidence-handling
change; datasets do not need rebuilding. Historical artifacts remain readable.

```python
q = w.record_question(
    source_ref=assessment_ref,
    question="Does the precedent address the competing reactive site?",
    resolution_criterion="An inspected experiment addresses that site competition",
    next_check="Inspect the closest source procedure",
)
print(w.list_questions())  # Current revisions; follow next_offset when present.
q = w.update_question(
    q.artifact_ref, status="resolved",
    rationale="Explain how the inspected evidence answers the criterion and any contradictions.",
    resolution_refs=(source_passage_ref,),
)
dossier = w.step_dossier(assessment_ref, evidence_refs=(recipe_check_ref,))
print(w.call_summary(dossier))
print(w.inspect_artifact(dossier.artifact_ref, path=("assessments",)))
```

For a saved route assessment, pass its exact `step_id` to both record_question and
step_dossier. Single-step assessments and condition calls need no step_id.
Supported dossier sources are assess_route_step, assess_route_proposal,
revise_route_branch, assess_retro_validity, analyze_reaction, recommend_conditions,
assess_recipe and assess_proposed_recipe. A disconnection candidate first needs its
own assessment. `w.help` documents all four helpers. The persistent console accepts
their names as `action` with helper parameters in `arguments`.
Updates require the current question `revision_ref`; stale updates are rejected.
States are open, investigating, resolved and withdrawn. Evidence/contradictions
accumulate; each resolution supplies its own evidence. Resolutions remain unreviewed
agent judgments, not chemistry validation. They apply only to their original scope.
Use underlying calls and source passages as final-answer citations, never a question
or dossier. These helpers are optional and do not impose a task sequence.

2026-10-11 [completion fix](../new/workspace_completion_fix_20261011.md): prompt
startup now checks SQLite condition-index metadata. Incompatible optional condition
enrichment no longer aborts selected-step/source inspection. Each turn has a
finalization deadline. A timed-out attempt can display its own
saved draft only after baseline, answer-schema and evidence checks, explicitly
marked incomplete and unreviewed. Cancelled runs and invalid drafts are not published.
Restart the server and start a new investigation. The current condition index still
requires a versioned refresh/rebuild for recommendation use; source inspection does
not bypass stale-descriptor validation. Older "no rebuild" notes below describe their
individual earlier changes, not the October 11 motif-definition update.

The optional [RetroChimera supplier](../new/retrochimera_supplier.md) adds recorded
`predict_retrochimera` calls alongside `disconnect_target`. Configure an existing
isolated installation and checkpoint, pin it as `retrochimera_config`, and start a
new investigation. The persistent console reuses the model; predictions remain
unverified and model scores are not chemistry confidence. Existing defaults stay
unchanged.

2026-10-10: automatic precedent discovery now tries bounded queries retaining
one attached region at a time before combining all peripheral context. The
`precedent_discovery.v1@1.2` definition retains positional and stereo constraints;
sibling queries reuse only completely enumerated ancestor results. Earlier
partial searches remain partial and cannot authorize transfer. No index rebuild
is required; restart the server and start a new investigation for scientific calls.

Each chat records the prompt, scientific inputs and application context.
The agent checks shared bottlenecks, access to starting materials and
consequential gaps in precedent searches. A brief route preference saved in
`route_answer.summary` appears below the route diagram. Chemistry release
gates, admission and ranking weights are unchanged.

Saved `find_synthesis_precedents` hits now feed `investigate_fragment_precedent`
directly. Inspection binds the selected observation to its original recorded query;
partial discovery stays partial and cannot authorize transfer. Candidate precedent
inspections expose `assessment_proposal` for explicit reassessment or route revision.
Inspecting alone never clears an earlier assessment gap. `w.route_answer` reuses
already-recorded nonempty inspections for exact matching proposed steps, reducing
missing-attachment retries without inventing support or performing more searches.
Explicit recipe attribution and reported claims still require supplied support.
Restart the server and use a new investigation; no dataset rebuild is required.

The [October 9 workspace corrections](../new/agent_log_review_fixes_20261009.md)
preserve scaffold-query stereochemistry, recover exact-step assessment notices,
make route-leaf source searches optional, and retain explicitly selected operator
mappings during assessment. Exploration and ranking policies are unchanged.
Restart the server and begin a new investigation for new scientific calls.

Fragment investigations now support an agent-chosen search/inspect/revise loop in
one [persistent scientific console](../../chem_coworker/scientific_workspace/task_playbooks/retrosynthesis_fragments.md).
Run `python -u -m chem_coworker.scientific_workspace.console WORKSPACE` in a
persistent terminal and send one JSON request at a time. The first search loads
the index; later queries reuse it while searching the full eligible corpus.
Every request retains the existing chemistry validation and evidence recording.
Deadlines kill the worker and the next request restarts it. Send `{"action":"quit"}`
when finished. Ordinary workspace calls still work with one worker per search.
The agent selects fragments and revisions; automatic discovery remains optional.
The opt-in [live pilot](../../examples/ai_native/fragment_loop_pilot.py) exercises
this loop on target-only development cases; it is not a chemistry release gate.
Restart the application and start a new investigation after this code update.
No dataset rebuild is needed.

Route answers now show only route SVGs, reaction SMILES and precedent support.
Conditions are optional; the agent supplies reaction SMILES and saved support once.
`w.route_answer(...)` assembles molecule/source/step IDs, shared intermediates
and the existing `scientific_answer.v2` view. The browser generates SVGs and exposes
each step's reaction SMILES. Separate rationales, reconstructed literature drawings,
full procedures and five-area self-review are optional, not required formatting work.
Match details, search scope, step-assessment panels, repeated prose and source
footers are omitted from route answers. Saved admission failures and hard recipe
conflicts remain visible as concise notices; complete diagnostics remain in saved
evidence. Evidence validation is unchanged; missing support and shared route gaps
remain explicit. This supersedes older default-authoring advice below that requested
these optional details for every synthesis. Restart the server, refresh the browser
and start a new investigation after this update. No dataset rebuild is required.

```python
draft = w.route_answer({
    "target_smiles": target_smiles,
    "routes": [{"title": "Proposed route", "steps": [{
        "reaction_smiles": reactants + ">>" + product,
        "support": [{"ref": source_ref, "locator": "Example 1",
                     "note": "Analogue; exact-substrate transfer is unresolved."}],
        "limitations": ["Starting-material preparation remains unresolved."],
    }]}],
})
receipt = w.finalize_answer(draft_path, draft)
```

`source_ref` is a saved captured source/excerpt or completed scientific call.
Titles and URLs are loaded from the evidence store. A saved precedent inspection
in `support` is attached to the step automatically and still checked against its
exact structures and stereo at finalization. Source citations do not establish
semantic support or feasibility. Steps and conditions default to proposed; reported
labels require support. Omit unavailable conditions/support rather than inventing
them. Source yields stay in source evidence. `after_steps` optionally supplies
one-based earlier step positions within a route when intermediate producers are
ambiguous. See `w.help('route_answer')` for the versioned input schema. No scientific
calls, source drawings or review findings are generated by the authoring helper.

The [agent log review fixes](../new/agent_log_review_fixes_20261004.md) preserve
source mass/amount contradictions and expose missing product-element counts in
recipe assessments and answer preflight. Use `w.help('assess_proposed_recipe')`
or `w.help('prepare_literature_reaction')` for actual nested input schemas.
Restart the server and start a new investigation after this scientific change.

New investigations can use [prepared literature reactions and bounded console
inspection](../new/literature_preparation_and_console_efficiency.md). Use
`w.run_summary(...)`, `w.call_summary(saved_ref)` and `w.describe()` instead of
dumping full JSON. Fragment summaries include publication leads. Exact browser
text exports can be imported with `capture_source_file`; participant excerpts and
indexed source graphs can be composed with `prepare_literature_reaction` into an
immutable v2 drawing block. Acquisition, graph validity, formula conflicts and
material-form uncertainty remain separate. CLI `show` defaults to paged inspection;
use `--full` for complete export. Restart the server and start a new investigation.

Follow-up tools now include `search_captured_sources`, `inspect_route_inputs` and
`assess_proposed_recipe`. Select saved disconnection candidates using strategy ID
and actual precursor structures when a template realization ID is shared. Use
`w.help(...)`, `w.batch_summary(...)`, `w.attach_literature_reaction(...)`,
`w.attach_recipe_check(...)` and `w.answer_preflight(...)` to reduce discovery and
assembly retries. Captured scheme images can accompany prepared source graphs;
assignment and stage-specific process coverage remain explicitly unresolved.

The [retro validity tool](../new/retro_validity_tool.md) is available as
`assess_retro_validity` for a concrete proposal or saved disconnection realization.
It reports whole-reaction/local/analogue precedent grades, structural gates,
compatibility cautions and missing evidence; optional `forward_ref` joins a saved
bounded audit. Evidence ranks are ordinal, not success probabilities. Condition
and shared-core indexes are optional; ranking and route admission remain unchanged.
Restart the server and start a new investigation after this scientific code change.

Common two-step transformations can now be proposed with `disconnect_composite`,
using pinned `composite_library` and `composite_catalog` artifacts. Each logical
action retains two predicted reactions, target-site dependency evidence and a
physical cost of two. See [composite actions](../new/composite_retrosynthetic_actions.md)
for catalogue setup, Python/CLI usage and Workbench migration. Restart the server
and begin a new investigation after this scientific code change.

Linear routes in structured answers now use a shared [three-column SVG scheme](../new/linear_route_svg.md),
with optional conditions and no compound captions. Branched or ambiguous routes
retain dependency and individual-step views. The same renderer is available to
local Python scripts and through `python -m visualization.route_cli`. Restart the
workspace server to load the presentation update; saved evidence is unchanged.

Retrosynthesis answers lead with the route SVG. Each step shows its optional rationale,
attributed reagents and conditions, and the first two saved precedent reactions
with visible SVGs and publication links. Retrieval order is preserved; the browser
does not rerank chemistry or invent missing evidence. More precedents, additional
source experiments, cautions, assessment diagnostics, raw records, full written
answers and completed investigation logs are collapsed. Missing support and known
hard conflicts remain visible. Reported source yields stay with their source
experiments. Refresh the browser for this layout update; existing saved answers
are supported without rewriting artifacts or rebuilding indexes.

Structured answers support per-step `literature_reactions`. New drawings use the
prepared `literature_reaction.v2` contract described above; historical v1 remains
readable. The agent supplies source-specific reactant/product
structures, an exact source locator and a literal captured-text passage. The
browser automatically draws these alongside indexed precedents. Source-explicit
SMILES must occur in the captured text; structures interpreted from names or
descriptions are labelled **Literature reconstruction**, with visible material-form
and interpretation limitations. These drawings do not satisfy local precedent
inspection requirements or establish chemistry validity. Missing/invalid structures
remain explicit; proposed step structures are never substituted automatically.
Restart the server and start a new investigation to load this optional
answer-contract extension and its evidence validators. New formatted turns receive
the drawing instructions; existing answers retain empty
literature drawings unless their saved answer already includes them. No index
rebuild or historical evidence rewrite is needed.

The workspace is organized into `core/`, `adapters/`, `runtime/`, `agent_context/`,
`answers/` and `views/`; the public Python exports and root CLI remain the entry
points. See [package organization](Scientific_Workspace_Core.md#package-organization)
for ownership and internal import migration. `agent_context/` contains Python
prompt/context code, `task_playbooks/` contains optional task strategies, and
`agent_instructions/` contains shared agent rules. Restart the server and create a new
investigation after this source reorganization; saved evidence remains readable.
No chemistry definitions, domain schemas or dataset indexes need rebuilding.

The [core boundary](Scientific_Workspace_Core.md) separates execution and evidence
recording from task advice and presentation. New investigations use
`scientific_baseline.v2`; each browser turn saves independently identified
application resources and runtime settings. Scientific code/data changes still
require a new investigation. Task-guide or presentation-instruction edits can enter
the next recorded turn without invalidating science; older v1 baselines keep their
original strict verification. The existing answer schema and browser layout remain
unchanged in this core phase.

New route assessments use lossless compact artifact storage when large diagnostic
sections are present. `scientific_artifact_storage.v1` wraps the call/replay payload
and identifies linked sections by literal JSON paths. Operator template-ID lists,
reaction signatures and per-molecule audits of at least 2 KiB move to immutable
`scientific_evidence_section.v1` artifacts; repeated identical sections share one
file within the investigation. Small records remain plain JSON. Structures, gates,
warnings, uncertainty and selected precedent reactions remain in the main payload.

`store.read_artifact(ref)` reconstructs the exact original scientific result and
verifies both section hashes and the complete expanded-payload hash. Existing
inspection, route revision, answer validation and replay use this expanded view.
`store.read_artifact(ref, expanded=False)` returns the stored compact representation
while still validating its linked evidence. Existing plain artifacts are unchanged
and readable. Copy the investigation's complete `artifacts/` directory when archiving;
a compact root file alone does not contain all its evidence. Scientific citations
continue to reference the parent call, not internal storage sections.

The web artifact endpoint defaults to the stored representation; append
`?expanded=true` for the original full JSON. A marker's `artifact_ref` can be read
through the same conversation-scoped endpoint to inspect just that section (its
data is under `value`). API clients needing the previous expanded response shape
must request `expanded=true` for new compact records. Scientific result and dataset
schemas are unchanged. No dataset rebuild or historical-file migration is needed.
Restart the server and start a new investigation after the code change; existing
saved conversations remain viewable. Compaction reduces repeated storage and response
size; it does not skip scientific computation or integrity verification.

[Fragment precedent search](Fragment_Precedent_Search_Design.md) is available as
an optional workspace operation over a prepared local index. It finds product
cores, distinguishes supported construction from retention, and preserves
unresolved evidence. Independent chemistry review remains pending.

For a target-derived fragment query, supply `target_smiles` to
`search_fragment_precedents`. The canonical matcher checks aromaticity, bonds,
stereochemistry and the requested ring topology against that target before index
access. A mismatch is recorded as an error, never a zero-hit result. Successful
searches retain versioned `target_validation` evidence in the result and summary.
Omitting the target remains supported for standalone fragment searches; it provides
no validation of membership in a particular target. Existing index and query
identities are unchanged; no index rebuild is needed.

To ask whether a source made a specific product bond, keep the site and the
feature affecting it in one connected product-side SMILES query. Derive it from
the proposed step product by removing peripheral substituents while preserving
relative positions and relevant stereochemistry. To investigate a proposed
coupling on 5-bromo-2-chloropyridine, keep the chlorine and the pyridine
nitrogen positioned relative to the new biaryl bond. Omit the remote
sulfonamide so other aryl partners can match.

```python
search = w.run("search_fragment_precedents", {
    "target_smiles": "Clc1ccc(-c2ccc(S(=O)(=O)N3CCOCC3)cc2)cn1",
    "query": "Clc1ccc(-c2ccccc2)cn1",
    "required_formed_bond": [4, 5],
})
```

The optional pair names bonded atoms in the submitted query, numbered from zero.
Recalculate it for a revised query. The console also accepts the pair on
`search_prepared` for a SMILES query. A focus requires `target_smiles`.
`bond_focus` gives possible placements on the canonical target and counts among
classified observations before the return limit. Check search completeness.
Hits with `bond_evidence=formed` come first, followed by ambiguous and unresolved
leads. Known non-formations are counted and omitted. Use `focus_match_indices`
to inspect the corresponding entries in that hit's `matches`. Verify selectivity,
outcome and transfer against the source. This filter leaves feasibility scores
unchanged. A missing match gives no reason to lower a route's priority.

Open the source reaction and check which partner carried the bromide. The
opposite coupling polarity can form the same product bond. Check that the
competing group was present during the reaction. Where substitution matters,
specify the hydrogen count explicitly. For example, `[NH2]` requires two
hydrogens while `N` permits additional substituents.

Supporting reactions can now be inspected for each proposed route step with
`inspect_step_precedents`. For fragment discovery, the following separate workflow
retains query changes and investigates an actual returned source before a route
step has been selected:

```python
preview = w.run("propose_fragment_queries", {
    "target_smiles": target_smiles, "query": chosen_core,
})
variants = w.store.read_artifact(preview.artifact_ref)["result"]["variants"]
variant = variants[0]  # Inspect its reason/relaxations before selecting.
search = w.run("search_fragment_precedents", {
    "target_smiles": target_smiles,
    **{key: variant[key] for key in ("query", "query_format", "topology")},
    "query_variant_ref": preview.artifact_ref, "query_variant_id": variant["variant_id"],
    "limit": 10,
})
# Choose an observation_id from the saved search's returned hits.
inspection = w.run("investigate_fragment_precedent", {
    "source_ref": search.artifact_ref, "observation_id": selected_observation_id,
})
```

The preview supports peripheral context removal and explicit ring-boundary
relaxation. To investigate heteroatom analogues, pass `aromatic_atom_ids` selected
from its eligible `query_atoms` (input-query SMILES order). Neutral aromatic c/n
positions can become `[c,n]`; pyrrole `[nH]`, charged and isotopic positions cannot.
Custom SMARTS remains available. Query alternatives use
`fragment_query_alternatives.v1` and `fragment_broadening.v1@1.0`; no corpus rebuild
is required. Every alternative is checked against the target, and ambiguous or
truncated alignments remain explicit. These are declared edits, not a general
proof that an arbitrary SMARTS expression is broader than another.

The inspection uses `fragment_precedent_inspection.v1`: source records and scoped
procedures, product comparison, source compilation decisions and bounded transfer
arms. It reuses the strict `pass_only` compiler and source round-trip/signature
checks in memory. No production retro library is required or changed. Partial
searches remain inspectable but do not seed transfer. A compilation rejection
preserves the observed reaction for literature investigation. Inspect full saved
`source`, `comparison` and `transfer` paths for details. Source conditions/yields
are not target conditions/yields, and graph validation is not feasibility.

In the workbench, choose **Fragment-guided retro → Assisted fragment research**,
then **Preview query alternatives**, choose a variant and search. **Investigate
this precedent** operates on an individual result, independently of the optional
production-library comparison. Evidence filters and representative grouping apply
only to returned cards, not the entire index. Export research JSON to retain
query revisions, selected sources, outcomes and parent attempts; browser history
is not a pinned workspace investigation.

The research API adds `POST /api/v1/fragments/query-alternatives` and
`POST /api/v1/fragments/investigate`. The latter takes the search request plus
`observation_id`, re-reads the canonical index and rejects IDs missing from the
fresh returned sample. It never accepts client-authored source reactions. These
routes are unavailable in the focused condition-only deployment. Rebuild the
frontend and restart the server; start a fresh scientific workspace after code
changes. Existing saved investigations remain readable.

For route-step inspection, use
`inspect_step_precedents(source_ref=..., realization_id=...)` for a saved
`disconnect_target` result. Use `step_id` for `assess_route_proposal` or
`revise_route_branch`; use only `source_ref` for `assess_route_step`. The operation
uses the canonical template lookup or the assessment's saved matches. It returns
actual source reaction structures, product comparisons, template edit context,
scoped counts, and available publication, observation and procedure records.
Pages contain up to five records (`limit=3` by default); follow `page.next_offset`.
Disconnection lookup retains at most the canonical top 20 template records;
assessment lookup is limited to its saved matches. Neither is a corpus-wide search.

For development investigations with a local [scope review snapshot](../../scope_poc/REVIEW.md),
use `python -m scope_poc.review <index> saved <workspace> <source_ref>` to inspect
all realizations in a completed disconnection, including displaced alternatives.
This optional report separates exact observations, recipe-specific assay conflicts
and related substrates at a fixed reacting site. It leaves the saved ranking intact.
Use the recorded workspace inspections for published answer references.

Attach each inspection artifact to the corresponding answer step using
`precedent_refs: [event.artifact_ref]`. The service checks canonical reactant and
product identity, including specified stereo, before publication. The web UI draws
the same saved source records under **Precedent support**. The first two source
schemes, reported conditions/yield and proposal attribution are visible. Copyable
source SMILES, IDs, transfer cautions and detailed comparisons are under
**Match details & cautions**;
procedures and search scope have separate disclosures. Missing inspection,
no retrieved precedent, and unavailable evidence are separate display states.
The optional field extends `scientific_answer.v2`; new runtime schemas require an
explicit list, while older saved answers load with an empty list. Historical
answers and reviews are not rewritten. For old answers missing links, the display
recovers an exact-structure saved inspection or previews source reactions already
present in a saved assessment. The preview is labelled as not having a detailed
inspection attached; conditions absent from that assessment remain missing. This
read path does not run scientific tools or claim that the agent reviewed the matches.

Finalization and service publication reject omitted supporting-reaction inspections
when saved calls contain evidence for the final reactant/product pair (including
specified stereo). The error gives a matching inspection ref to attach or exact
`inspect_step_precedents` arguments. Inspecting an earlier alternative or calling
`inspect_route_step` does not satisfy this check. A matching empty inspection cannot
hide known nonempty support. Steps without available local support may still be
presented with their literature citations and limitations.

Add `reference_catalog` to the artifact configuration to resolve publication
metadata; the local example pins the existing compact reference catalog. Missing
catalogs remain explicit. Conditions/yields retain observation IDs and source
uncertainty. Template records have no unique observation ID, so associated
experiments are labelled as reaction-ID joins, never merged or transferred to the
proposed step. These are template precedents, not automatic evidence of feasibility;
the agent must inspect substrate, functional-group and stereo differences before
claiming transfer support. Route admission and condition ranking are unchanged.

Use the existing agent's Python and shell access to investigate chemistry through
the canonical packages. The workspace adds saved evidence and replay without an
internal LLM controller. No model API key or MCP server is required for these
operations. An optional conversation adapter now connects the same workspace to
the installed Codex runtime and a local browser interface.

## Ask a question in the browser

From the repository root, using the project's Python environment:

```powershell
python -m app.web_api --scientific-chat --port 8011
```

Open **http://127.0.0.1:8011/scientific**. No frontend build is needed for this
page. Pick **Model** and **Thinking level** in the top bar before sending a
message. The browser remembers explicit choices and checks them against the
available options on reload. Both controls lock while an investigation runs.
They apply to the next message and its correction attempt, if needed.

Changing the model or thinking level starts a fresh Codex thread in the same
chat. The new thread receives excerpts from up to three recent turns and
references to the saved questions and answers. It can inspect the original
evidence. Earlier answers, scientific inputs and workflow stay unchanged.

`GET /api/v1/scientific/config` returns `model_options`. The first entry has
an empty ID for the server default. Each entry gives the available
`reasoning_efforts` and the initial `default_reasoning_effort` for that model.
Send `question` to `POST /api/v1/scientific/turns` with optional
`conversation_id`, `model` and `reasoning_effort`. Omit `model` for the
server default. An unknown model or unsupported explicit effort returns HTTP
422 before a turn is created. Clients should omit the retired `mode` field.

A follow-up keeps its original scientific inputs if compatible. Start a new
investigation to pick up new dataset files or to continue a conversation
that has no scientific baseline.

The existing reaction workbench remains available at `/` when its frontend
has been built. This flag enables the research profile; the default focused
recommendation deployment does not expose the agent routes.

Try:

> Analyze CCBr.N>>CCN. What structural evidence supports the transformation,
> and what remains uncertain?

Then ask:

> Does that evidence prove experimental feasibility?

For conditions, use the **Explore conditions** example. For retrosynthesis,
use **Plan a synthesis** or supply a target SMILES with your constraints.
The agent chooses operations, examines results, and can run custom analysis
scripts. It can ask for missing structures rather than invent a reaction.

The page has a conversation sidebar and a compact message composer at the bottom.
The composer starts at one line and grows as you type a longer question.
The page opens in dark mode; use **Light mode / Dark mode** in the top-right corner
to switch. Your choice is saved in this browser. Scientific drawings retain a
light canvas so bonds and element colors stay readable in either theme.
Press **Enter** to send and **Shift+Enter** for a new line. While the agent works,
the conversation shows concise agent-written updates about the current check,
findings and next action, alongside its state and elapsed time. The prompt asks
for an opening update and further updates after meaningful findings or failures,
roughly once a minute during longer work when possible. These are public status
messages, not private reasoning or a validated final answer. Updates and recorded
actions appear together in chronological order within the conversation. Tool rows
show the command or script, search query, web-page target or scientific action;
expand a row inline for its command, inputs and recorded failure details. Each
action updates one row as it runs and finishes. The conversation has one main
scroll area, and scrolling back keeps your reading position. Older chats recover
details from saved runtime logs when available, without changing
their evidence. Restart the server and refresh the page after updating this code;
a browser refresh alone cannot update an already-running Python service.
The final answer appears when ready; the UI
does not stream intermediate drafts or estimate a completion percentage.
The completed timeline remains above the final answer after the turn ends.
If no new activity arrives for a minute, the page shows the time since the last
recorded action and reports that the runtime is still running. This status does
not invent an agent update or imply that a scientific check has succeeded.
Timestamped updates, tool lifecycle events, failure diagnostics,
answer-validation errors and turn exceptions remain available in the debug log.
New turns save this append-only log at `turns/<turn-id>/progress.jsonl`;
the full runtime event stream
and process output remain in `runtime.jsonl` and `runtime.stderr.txt` (and
`repair-1/` for a correction attempt). The debug log is an operational record,
separate from checksum-verified scientific evidence; its live download contains
only complete JSONL lines through the
`GET /api/v1/scientific/conversations/{id}/turns/{turn_id}/debug-log` endpoint.
The chat interface has no debug-log download button. Old chats can show recovered
updates from runtime logs but do not acquire a fabricated historical debug log.
Recorded scientific calls, source fetches/extraction, and custom-script outcomes
also enter activity and the debug log, including failures inside a command that
exits successfully. The server collects committed events during runtime polling
and when the turn ends, retaining their event sequence and original artifact
reference without duplicating them or changing scientific results.
Synthesis answers show the route first, one SVG per step, followed by a concise
explanation of the choice, strongest evidence and main uncertainty (normally one
short paragraph of two or three sentences). Detailed procedures and extended analysis are given when
requested, including in a follow-up; the full source evidence remains saved.
Linear synthesis routes use one three-column molecular SVG without compound
captions or numbers, followed by per-step conditions and evidence. The
agent supplies complete ordered `routes` and shared intermediate IDs. Source
reaction drawings are expandable; their reported observations, source identity,
and material cautions remain visible. Conditions already on the route arrows are
not repeated in the step body; their basis is visible and full attribution remains
in **Experimental details & sources**. Single-step schemes use compact
compound names, concise reagent/catalyst and solvent names above the arrow and a
percentage yield below when supplied. Amounts, temperatures, times and workup
instructions remain in the step details. Retrosynthesis plans
are shown in synthetic direction. Outside a continuous route, each step card presents its reaction SVG,
optional attributed rationale, and **Precedent support**. The first source
experiment is visible with its own scheme, recorded conditions/yield and publication
link; additional precedents are expandable. Source observations stay separate.
Material step cautions, route gaps and open questions remain visible. Open
**Experimental details & sources** for the full proposed recipe and attribution.

For condition recommendations, independent steps with identical explicit reaction
SMILES share one target scheme; the first recipe is visible and **Alternative
conditions** is collapsed. Different transformations and dependent route steps are
never combined. Alternative routes are separate sections, with the first initially
open. Ordering comes from the agent; rendering adds no ranking.

Both target and precedent schemes use the shared `web_consistent` drawing preset
and a 75% display scale. Wide schemes scroll horizontally instead of shrinking
chemical labels to fit. Record IDs, source SMILES, full procedures, comparison data
and search scope live in details. **Notes & sources** retains additional findings,
molecule qualifications and captured excerpts. The molecular structures and route
dependencies remain in the saved answer data.

See [Presentation layer](Scientific_Workspace_Presentation.md) for the ownership map,
answer fields and evidence path. Restart the server after rendering code changes to
clear cached saved-answer presentations.
Answers render Markdown tables,
headings, emphasis, lists, code, and links. Wide tables scroll horizontally.
Raw HTML and remote Markdown images are disabled. Artifact hashes in prose become
readable citations: known external sources link to the original paper/patent URL,
and local-only results link to saved evidence within the conversation. The Sources
panel also retains access to captured excerpts. Technical fenced code remains literal.
Older answers without structured steps are not reconstructed from prose.
After updating the server code, restart the server and refresh the browser. Saved
answers acquire the new presentation without rerunning the agent. For v2 baselines,
changed prompt resources enter the next turn as recorded application context and
start a new agent thread over saved history. Scientific changes and older v1
baselines still require a new investigation.
Install `requirements-web.txt` when setting up a new
environment (the renderer uses `markdown-it-py`). Select
a saved conversation to continue it, including after a normal server restart.
The square **Stop investigation** button replaces Send while work is active.
It cancels the runtime process tree and preserves partial evidence. Switching
chats or selecting **New chat** keeps the active investigation visible above the
composer, with **Open chat** and **Stop** controls. You can write a draft while
waiting. Reloading the page discovers the active investigation automatically.

Recognized, parseable molecular SMILES in questions also appear as SVG structure
cards under **View structure(s)**, with their original notation.
Answers use the explicit reaction schemes without a duplicate molecule gallery.
Inline code, `smiles` code blocks, and recognizable plain-text notation are
supported. The existing RDKit-based visualization package produces the drawings.
Invalid strings remain readable in the message but receive no drawing; molecule
names alone are not converted to guessed structures. Up to 12 distinct structures
are shown per message. This is a presentation of the supplied structures, not
validation of the proposed chemistry.

The presentation is generated from saved messages and cached across polling.
Reloading an existing conversation renders its tables and structures without
rerunning the agent or changing its answer/evidence artifacts.

### Structured scientific answers

New agent turns use `scientific_answer.v2`. Alongside the explanation, the page
shows reaction schemes, condition details, yields, and inspectable source records.
Molecule identities and route dependencies are retained in the saved data without
extra display panels. Each molecule, step,
condition, yield, and standalone claim carries one of these labels:

| Basis | Meaning |
| --- | --- |
| Input | Supplied by the user |
| Reported | The agent attributes the statement to the cited source; not independently verified |
| Computed | A recorded local computation supplies evidence; execution does not establish experimental success |
| Proposed | An agent hypothesis or suggested adaptation |
| Unknown | Information remains unresolved or missing |

Source records point to checksum-verified local artifacts and specific record,
field, or example locators. External references require an HTTP(S) URL and a
saved source-excerpt attachment; the source panel offers both the capture and
the original URL. The service verifies reference existence/type, but does not
automatically prove that the cited text substantiates each claim.

The `computed` label requires a completed recorded workspace call, replay, or
`run_python` execution. Attaching a custom script/output preserves derived analysis, but does not
by itself establish recorded execution for that label. Such analysis can be
discussed in prose with its attachment and provenance limitation.

The agent can use `w.finalize_answer(draft_path, draft)` to
validate and save the current attempt's
fixed `answer-draft.json`. It fills only authoring boilerplate: empty lists, null
yield/source URL, the current schema version, and `needs_user_input=False`.
Scientific basis, structures, source locators, conditions and findings are never
inferred. Reported/computed objects still require valid source references.
The saved contract remains the full `scientific_answer.v2`; manually authored
complete drafts remain accepted under the same validation rules. For example:

```python
# draft_path is the exact path supplied for this runtime attempt.
import json

receipt = w.finalize_answer(draft_path, {
    "answer_markdown": "Please provide the target SMILES so I can draw and assess the route.",
    "needs_user_input": True,
})
print(json.dumps(receipt))
```

Optional `findings=findings` records a self-review covering all five review areas.
A clarification such as the example has no invented review or chemistry. The helper
returns only this small acknowledgment for the agent's final message:

```json
{"schema_version":"scientific_answer_handoff.v1","answer_file":"answer-draft.json"}
```

The server reads the saved file and repeats the scientific answer schema,
evidence and baseline checks, including matching any recorded self-review to
the exact final draft. The handoff does not itself contain or approve scientific
claims. This avoids generating the full answer JSON again in the final message;
the public answer and saved scientific answer contract remain unchanged.
Each attempt has its own draft file; the correction attempt uses `repair-1/`.

A missing or malformed handoff/draft, or a schema/evidence failure, receives at
most one correction on the same agent thread. Rejected submissions and both
attempts remain saved. A second invalid submission fails visibly; runtime errors,
cancellation and baseline drift are not retried. Model and reasoning settings
are unchanged; this reduces duplicated output rather than promising a particular
response time.

Search advice remains optional: if a full-target query finds no construction
evidence, consider a deliberate query of the distinctive core with peripheral
substituents removed. Preserve topology, explain the relaxation and skip it when
it cannot change the plan. Similarly, stop repeated title/DOI or access searches
that produce no useful evidence; usually one alternative access path is enough
before switching sources or reporting a gap. Additional disconnections should
resolve a real planning question, rather than regenerate an already sourced step.

Route steps refer to explicit reactant/product molecule IDs and preceding step
IDs. Cycles, missing IDs, disconnected declared dependencies, and omitted route
dependencies are rejected. The page flags a route that has no declared terminal
product matching its target IDs. These are view-consistency checks, not chemical
identity matching, atom-balance validation, or an assessment of feasibility.
Malformed molecular notation stays inspectable with a drawing error; it is not
silently replaced by a guessed structure. Missing conditions and yields are
shown as missing rather than filled from model memory.

For example, ask: “Investigate a synthesis of `O=C(O)c1ccc2nc(-c3cc(Cl)cc(Cl)c3)oc2c1`.
Show the molecules, reaction steps, conditions and source evidence, and distinguish
reported facts from proposals.” A route ending at a methyl ester must disclose
that the free-acid target has not yet been reached.

Older saved answers remain readable with their existing Markdown/SMILES view;
the application does not reconstruct an attributed route from historical prose.
Restart the server and start a **new investigation** after this contract/code
update because existing fixed-baseline workspaces intentionally reject changed
code. Saved answers and original evidence remain readable. No historical manifest
is rewritten.

The shared contract is in
[`answer_contracts.py`](../../chem_coworker/scientific_workspace/answers/answer_contracts.py).
Its Pydantic schema validates the saved scientific answer. The runtime's strict
final-output schema is the small `scientific_answer_handoff.v1` acknowledgment;
it does not replace the answer schema or its validation. Conceptual answers use
empty object arrays. Unsupported steps may remain proposed or unknown, with
limitations; the schema never promotes an agent's structured answer into an
authoritative chemistry record.

Requirements and configuration:

- A current native Codex CLI supporting `exec --json`, `resume`, and
  `--output-schema`, authenticated through `codex login`. The adapter first
  checks PATH, then Windows IDE-bundled binaries when PATH is missing or obsolete.
  A legacy PATH installation does not silently substitute a reduced runtime.
- Use `--codex PATH_TO_EXECUTABLE` or `SCIENTIFIC_CODEX_PATH` for an explicit
  binary. Windows `.cmd`, `.bat`, and `.ps1` shims are not launched through a shell.
- The model defaults to local Codex configuration. Set a server default with
  `--agent-model MODEL_ID`. At startup the web app reads the local Codex model
  cache or falls back to the CLI's bundled catalog. It offers visible models
  and thinking levels understood by the workspace. A disabled control means
  no other choices are available. Restart the server to refresh the catalog.
  The provider checks account access when you submit a question.
  The desktop and a separately installed CLI can have different model support.
  If the provider rejects the inherited model, select a supported model in
  the top bar or restart with a current executable using `--codex`.
  Failed turns retain the provider's JSONL error in their public error message
  and `runtime-observations.json`; stderr is used when no JSONL reason exists.
  `runtime-request.json` records the selected executable and version. The
  adapter never retries a provider rejection with a different model.
- Without `--chat-artifacts`, scientific chat uses
  [artifacts.local.example.json](../../examples/ai_native/artifacts.local.example.json)
  plus compatible files installed in `datasets/route_indexes/`. With
  `--chat-artifacts FILE`, the file selects the configuration exactly. The
  selected processed release still supplies its catalogues. Include both route
  index paths in a custom configuration to keep the corresponding searches.
  CLI investigations and research scripts continue to use their explicit inputs.
- `--chat-root DIRECTORY` defaults to `results/ai_native/conversations`.
  `--agent-timeout SECONDS` overrides the chosen profile, excluding baseline preparation.
  This is a per-attempt wall-clock bound, not a token or spending cap. A turn with
  one answer-correction attempt can use up to twice this runtime allowance.

Each question is processed by the actual Codex harness, with Python/shell access
and its available tools; the application does not implement a fixed LLM action
loop. Follow-ups resume the exact stored thread ID, never the globally latest
Codex session. If the adapter's requested runtime settings change, the next turn
starts a fresh thread and reads the same saved investigation evidence. Inherited
Codex configuration is not resolved or fingerprinted, so changes outside this
adapter require a new conversation for a clean comparison.
Questions and tool context can reach the configured model provider;
the browser page is local, but model inference is not necessarily local.
The default model identifier is inherited, not resolved into a pinned model by
this adapter. Runtime version, requested configuration, thread ID, usage, prompts,
event logs, and answers are saved. [Official non-interactive runtime documentation](https://learn.chatgpt.com/docs/non-interactive-mode)
describes the execution and resume protocol.

### Inspect and test a conversation

Under `<chat-root>/<conversation-id>/`, the standard scientific manifest,
`events/`, and `artifacts/` coexist with `conversation.json` and `turns/<turn-id>/`.
Each turn saves its prompt, schema, runtime JSONL, stderr, `answer-draft.json`,
final handoff, progress, and terminal state. The runtime's final message is the
small acknowledgment; the actual answer is read from the saved draft.
Successful answers record hashes of their trace files and
links to checksum-verified evidence. Citation validation checks existence and
artifact type; it does **not** establish that the prose correctly interprets
the evidence. Independent scientific review remains necessary.

To run the real model-backed smoke test against a running server:

```powershell
python -m examples.ai_native.chat_smoke_test --url http://127.0.0.1:8011 --follow-up --output results/ai_native/chat_smoke_report.json
```

This explicitly uses the configured model service. It submits a reaction
question, checks evidence retrieval, and checks that a follow-up uses the same
runtime thread. It is not included in ordinary pytest and is not a chemistry
quality benchmark.

The browser API uses the same `ConversationService` that Python applications can
instantiate. Runtime substitution happens at the `AgentRuntime` protocol;
Codex is currently the only production-provider adapter implemented here.
No MCP dependency is introduced.

### Research profiles and capability checks

Scientific chat now defaults to `--agent-profile research`:

| Profile | Requested reasoning | Requested native web search | Per-attempt deadline |
| --- | --- | --- | --- |
| `research` | high | live | 1800 seconds |
| `quick` | medium | cached | 300 seconds |
| `inherit` | inherited | inherited | 900 seconds |

No profile changes your model. `--agent-model`, `--agent-reasoning-effort`,
`--agent-web-search` and `--agent-timeout` set individual server defaults.
If the selected model lacks the preferred thinking level, the dropdown shows
the model's suggested level or its first supported level. Browser choices leave
the server's web search and timeout settings in place. The server reports
provider rejections and never retries with a different model.

```powershell
python -m app.web_api --scientific-chat --agent-profile research --agent-timeout 1200 --port 8013
```

Open `http://127.0.0.1:8013/scientific` and start a **new chat**. Choose a free port
if another server is already running. Existing processes do not pick up this update.
`--agent-web-search disabled` disables that native tool only; it does not block
network use through Python or other tools.

Native browser/search access and command networking are separate. This adapter
keeps `workspace-write` and does not enable command network access. Where the
worker cannot download a URL directly, use an available native web reader and
save its actual returned passage with `capture_source`, retaining the failed
download artifact and its limitation. This does not turn an agent-supplied
passage into an independently fetched snapshot. See the runtime's
[network access configuration](https://learn.chatgpt.com/docs/agent-approvals-security).
Permission-denied fetches now carry `network_permission_denied` and explicit
browser-capture recovery guidance. Do not repeat the same blocked download;
retain its failed artifact and report a source-access gap if no reader can open it.

The runtime checks for a working `rg` on PATH or in installed runtime/editor
bundles and adds its directory only to the child process's PATH. It does not
install software or change the user's PATH. The detected path and version are
recorded in runtime metadata; if unavailable, use Python `pathlib`/`re` or
PowerShell `Get-ChildItem`/`Select-String`. Host discovery does not guarantee the
sandbox can execute the binary, so a denied invocation still requires a fallback.

Each attempt saves `runtime-request.json` and `runtime-observations.json`. The
former records requested settings and their origin; the latter counts observed
native search, command and MCP items, including completion/failure signals. An
observed search event does not by itself establish a useful search result. Effective
model/reasoning values remain unconfirmed when the runtime does not report them.
Each turn also saves `capabilities.json`: running interpreter, RDKit parsing probe,
optional PDF parser and configured file presence. File presence does not certify
index compatibility or corpus validation. Inspect the same local checks with:

```powershell
python -m chem_coworker.scientific_workspace capabilities results/ai_native/YOUR_INVESTIGATION
```

### Optional guides and lessons from previous runs

Two short main playbooks describe purpose/context, scientific questions, evidence
distinctions and stopping criteria:
[conditions](../../chem_coworker/scientific_workspace/task_playbooks/conditions.md) and
[retrosynthesis](../../chem_coworker/scientific_workspace/task_playbooks/retrosynthesis.md).
The agent chooses which advice to read and may reorder, repeat or replace suggestions.
Tool contracts own inputs and execution limits; domain validators and the saved-answer
contract own scientific and attribution checks; presentation owns answer formatting.

Specialized advice is available on demand:

| Guide name | Read when useful |
| --- | --- |
| [`conditions_screening`](../../chem_coworker/scientific_workspace/task_playbooks/conditions_screening.md) | Plan a diverse panel with explicitly weak-label evidence. |
| [`retrosynthesis_fragments`](../../chem_coworker/scientific_workspace/task_playbooks/retrosynthesis_fragments.md) | Find construction evidence for a chosen core. |
| [`retrosynthesis_revision`](../../chem_coworker/scientific_workspace/task_playbooks/retrosynthesis_revision.md) | Change a saved branch and compare complete reassessments. |
| [`retrosynthesis_forward`](../../chem_coworker/scientific_workspace/task_playbooks/retrosynthesis_forward.md) | Resolve a consequential product-competition question. |

The existing core discovers `task_playbooks/*.md` and advertises their names. It loads guide
text only on request or explicit inclusion; supporting advice adds no task router,
required sequence or new memory category. See [task ownership](Scientific_Workspace_Core.md#task-playbooks).

At investigation creation, the baseline freezes all discovered guides and up to three
applicable lessons per task (`general`, `conditions`, `retrosynthesis`). Selection
prefers exact-task advice, then general advice, and newer records within each
category. It verifies their recorded evidence and removes duplicate advice.
Procedural lessons stay pinned across follow-ups; newly published lessons affect
only new investigations. Browser turns explicitly snapshot current guides and
instruction resources in an immutable application-context event. Within a turn,
guide reads use that saved text. Headless workspaces retain the initial snapshot
until application context is explicitly recorded. Both snapshots carry checksums.

These are direct workspace methods, separate from chemistry operations:

| Method | Purpose |
| --- | --- |
| `w.task_guide("conditions")` | Read a main or supporting guide by its advertised name from the recorded context. |
| `w.recall_lessons("retrosynthesis", limit=3)` | Read up to three pinned lessons for the selected task. |
| `w.record_lesson(task, advice, applies_when, evidence_refs, scope="code")` | Save concrete procedural advice supported by actual artifact references from this investigation. |
| `w.retire_lesson(lesson_id, reason, evidence_refs)` | Retire recalled advice for future investigations when recorded evidence contradicts it. |
| `w.publish_lessons()` | Publish pending records after a Python/CLI investigation; repeated publication does not duplicate them. |

An agent may record **zero to three lessons per turn**. Useful lessons concern
tool usage, recovery and investigation practices; a successful answer alone is
not supporting evidence. Records retain applicability, source investigation,
supporting artifacts and version scope. The default `code` scope requires the
same scientific code manifest and recorded environment versions. Use
`environment` only for practices independent of code changes; it still requires
matching recorded OS/Python/dependency versions. It does not freeze tool availability;
check current runtime diagnostics before applying advice about an unavailable tool.

The project store is `results/ai_native/lessons.jsonl`. The conversation server
publishes already-recorded lessons and retirements after the turn, including a
failed turn with useful evidence. It does not manufacture lessons from logs.
Python/CLI users call `w.publish_lessons()` explicitly when finished. Keep the
source investigation and artifacts available: unverifiable records are skipped.

Lessons are **agent-authored, unreviewed advice**, not scientific evidence or
automatic chemistry learning. They cannot change graph rules, scoring, admission,
recipes or evidentiary standards; those changes still require the normal code
and chemistry validation process. The feature is development-only. Do not feed
untouched evaluation cases into this learning path; lesson retrieval and changes
are disabled for baselines outside the declared development partition.

### Literature and final evidence review

The [chemistry investigation guide](Chemistry_Investigation_Guide.md) maps the owned
instructions for exact target identity, primary-source experiments, local graph and
condition checks, and an explicit challenge of the weakest claim. The agent chooses
its own tool order. Full-text access remains dependent on the source; no subscription
service, OCR engine or automatic molecular-image extraction is bundled.

The Python workspace provides recorded source tools:

```python
source = w.fetch_source("https://patents.google.com/patent/EP0076530A2/en",
                        title="EP0076530A2")
passage = w.inspect_source(source.artifact_ref, query="LXVIII", limit=4000)
print(passage)  # inspect context and continue reading when needed
if passage["query_found"] and passage["text"].strip():
    excerpt = w.record_source_excerpt(
        source.artifact_ref, start=passage["location"]["start"],
        end=passage["location"]["end"], locator="Captured passage around LXVIII",
    )
```

`fetch_source` preserves original bytes, URL/redirects, retrieval date, extracted
text, checksum, extraction status and explicit failures. Public HTTP(S) downloads
are bounded to 8 MiB; passages are bounded to 16,000 characters. HTML/text and
text-based PDFs are supported (`pypdf` in `requirements-web.txt`). PDF page ranges
are retained; scanned pages, inaccessible documents and missing parsers stay explicit.
Figures and formula drawings require original-source inspection. An exact excerpt
check proves membership in the captured text, not correctness of a chemistry claim.

`w.capture_source(text, url=..., title=..., locator=...)` records text obtained
through another tool as `agent_supplied_excerpt`; it does not claim the workspace
fetched or authenticated that URL. New external answer sources must match their
captured original/final URL and contain actual text. Failed fetch artifacts can
support an access limitation but cannot masquerade as a read source passage.
Legacy source attachments remain supported with their original limitations.

Route assessments accept recorded literature sources and exact excerpts through
`evidence_refs`, retaining them as `literature_provenance` with acquisition and
extraction limitations. Failed downloads and empty source text cannot serve as
route literature provenance. Captured text is not proof of a chemical claim:
source attribution does not override structural, topology or condition gates.

Optional `w.record_evidence_review(draft, findings)` records an explicit review
covering source identity, structure/stereochemistry, conditions/yields, route
completeness and counterevidence. Each finding has `area`, `claim`, `assessment`,
`evidence_refs`, and `reason`; use `not_checked`/`not_applicable` explicitly when
needed. `supported`, `partial` and `conflicting` require evidence references.
The record is bound to the exact draft and current turn. Answers record whether
that self-review exists; absence is not disguised as success. It remains an
**agent self-review**, not an independent chemist assessment or semantic verifier.

`w.call_summary(event)` now prints a brief decision view: execution status,
key warnings, candidate or step status, and non-passing gates. It gives an
artifact pointer for inspecting omitted evidence.
The `scientific_call_brief.v2` view reads the saved result directly: counts refer
to the full saved collections, and non-passing gates are selected before any
preview limit. Large route previews prioritize non-actionable or warned steps.
Repeated empty cautions and field catalogues are omitted. Structure strings and
evidence IDs remain usable; exceptionally long strings carry a truncation flag.
Condition summaries include ingredient names, reported operating fields and
source IDs. Procedure summaries show which observations have text, with its
length and saved record index; they do not print entire procedures. Unresolved
recipe identities stay visible even when a component preview is limited.
Omitted quantities/operating fields mean they are not displayed, not zero or
experimentally unnecessary. Inspect the saved recipe/procedure before using it.
`w.call_summary(event, detailed=True)` retains the larger projected summary with truncation and
collection counts when needed; neither view replaces the immutable full result.
Start with the brief view after a recorded call. When a decision needs
more detail, inspect the relevant artifact fields or collection slice instead
of printing the entire result again. For an existing condition-recommendation
call:

```python
print(w.call_summary(event))
print(w.inspect_artifact(
    event.artifact_ref, path=("result", "recommendations"), offset=0, limit=3,
))
# Inspect a selected recommendation only when its full recipe is needed.
print(w.inspect_artifact(
    event.artifact_ref, path=("result", "recommendations", 0, "resolved_recipe"),
))
```

Paths use literal dictionary keys and list indices. Inspection returns a bounded
preview with pagination, explicit truncation and relevant surrounding statuses,
errors and warnings; `limit` is 1–20. Follow the returned path and page information
when details are missing. Ancestor context uses short cautions and explicit pointers
for nested details, with its own budget, so a scalar lookup does not print enclosing
result trees or lose the selected value to surrounding warnings.
The full checksum-verified artifact remains available
through `w.store.read_artifact(ref)`. The prompt supplies task guidance, an operation
overview and targeted signature lookup, so reading the whole README or source files is useful
only when a specific question requires it. Smaller observations do not justify
skipping evidence checks or hiding uncertainty.

Reuse saved audits for unchanged structures. Put executable analysis in
`if __name__ == "__main__":` blocks so importing helper definitions does not rerun
earlier calls, and prefer saved scripts to deeply nested shell quoting. For an
unfamiliar operation, inspect only its catalog entry. `w.store.note` accepts
`hypothesis`, `decision`, `question`, `limitation`, and `review`; use `decision` for
branch selection. After a recorded environment-wide network denial, use available
browser research and capture the inspected passages instead of repeating direct
downloads against different URLs.

Calls record baseline/evidence checking, operation and serialization timings plus
serialized result bytes, so later performance changes can target measured costs.
Failed phases are not reported as successfully timed; artifact persistence is
outside these timings.

Run the separate bounded real-agent research integration check explicitly:

```powershell
python -m examples.ai_native.research_smoke --run-live
```

It uses an isolated conversation and a 300-second outer budget, requests one native
search, source capture/excerpt, recorded target analysis and final self-review.
A failed direct download can be followed by one native source open and honest
capture of returned text; it never replaces missing source text with memory.
Reports under `results/ai_native/research_smoke/reports/` preserve missing or failed
capabilities. This uses your configured model account. It does not measure whether
Codex outperforms ChatGPT. [Development cases](../../examples/ai_native/research_development_cases.json)
provide review criteria for stereo ambiguity, proposed conditions, unsupported
chemistry, literature access and conflicting sources. These are known development
cases, not the untouched chemistry evaluation.

### Local execution limits

This is one trusted user's development environment, with one active turn per
service instance. The launcher accepts only loopback hosts; browser mutations
require the page's session token and pass same-origin checks. Runtime settings
and data paths are configured on the server, not supplied by browser requests.
The runtime explicitly uses `workspace-write`, with no sandbox-bypass flags.
This is not a multiuser isolation boundary or a production hosting setup.

Scientific code/definition changes invalidate an investigation's baseline. Start a
**new investigation** after scientific implementation changes; do not rewrite a saved manifest to
make an old conversation pass validation. The agent is instructed to keep new
analysis files inside its investigation, and source/data baseline checks run
before and after a successful turn. These checks detect drift; they do not
restore files or independently enforce immutability of every local resource.

Graceful shutdown requests cancellation. After an abrupt process crash, the UI
marks an unowned in-progress turn as interrupted and preserves its lock. Inspect
the worker PID in `turn.json` and `.conversation.lock` before removing a stale
lock; do not remove it while the worker is alive. Starting a new investigation
is always preferable when ownership is uncertain. There is no durable queue,
automatic crash adoption, remote storage, or cross-machine Codex thread migration.

API additions, enabled only with the scientific service in the research profile:

| Method | Path | Purpose |
| --- | --- | --- |
| GET | `/api/v1/scientific/config` | Runtime/data availability and page session token |
| GET | `/api/v1/scientific/conversations` | Saved conversations |
| GET | `/api/v1/scientific/activity` | Worker-owned active turn and recent tool events, across chats |
| POST | `/api/v1/scientific/turns` | Submit question, optional conversation ID; returns 202 |
| GET | `/api/v1/scientific/conversations/{id}` | History and current progress |
| POST | `/api/v1/scientific/conversations/{id}/cancel` | Request cancellation |
| GET | `/api/v1/scientific/conversations/{id}/artifacts/{ref}` | Read verified artifact JSON |
| GET | `/api/v1/scientific/conversations/{id}/turns/{turn_id}/debug-log` | Download a snapshot of the turn's timestamped JSONL progress/error log |

## Start an investigation

Run from the repository root in the project's Python environment. Python 3.10+
and RDKit are required. The example uses the processed dataset manifest, weak
labels and three local stock indexes. The generated data files are local to
each installation.

Copy and adjust [the artifact configuration](../../examples/ai_native/artifacts.local.example.json)
when using other data. Paths in that file are relative to `--repository` unless
absolute. The selected release determines the matching condition, shared-core,
fragment, observation and route artifacts.

```powershell
python -m chem_coworker.scientific_workspace init results/ai_native/my_investigation --objective "Investigate condition transfer" --artifacts examples/ai_native/artifacts.local.example.json
python -m chem_coworker.scientific_workspace catalog results/ai_native/my_investigation
```

Initialization hashes selected data files, code, and definitions, records versions
and a registry audit, and refuses to overwrite an existing investigation. Large
data files take time to hash. Missing configured inputs are recorded explicitly;
operations requiring them produce recorded errors. Successful initialization
does not establish that all tools or chemistry are validated.

For a structure-only investigation, omit `--artifacts`. Analysis and registry
operations remain usable. Code/definition edits require a new investigation;
continuing against changed inputs must not silently reuse the old baseline.

## Invoke an operation

Save an input file such as `results/ai_native/reaction_request.json`:

```json
{"reaction_smiles": "CCBr.N>>CCN"}
```

```powershell
python -m chem_coworker.scientific_workspace run results/ai_native/my_investigation analyze_reaction --input results/ai_native/reaction_request.json
```

The response includes a `sha256:...` artifact reference. Retrieve the full result
or resume the investigation from another session:

```powershell
python -m chem_coworker.scientific_workspace show results/ai_native/my_investigation sha256:REPLACE_WITH_RETURNED_HASH
python -m chem_coworker.scientific_workspace summary results/ai_native/my_investigation
python -m chem_coworker.scientific_workspace replay results/ai_native/my_investigation sha256:REPLACE_WITH_RETURNED_HASH
```

Replay rehashes selected data and compares the complete scientific result. It
does not replay a model's private reasoning. A changed result is reported as a
mismatch; the earlier evidence is retained. Ordinary calls check code hashes,
runtime versions, and data size/modification identity; full data hashing occurs
at initialization and replay. This is a local reproducibility check, not a
tamper-proof or multi-user security boundary.

## Prepare and search fragment precedents

An optional first step, `suggest_search_fragments`, needs only a target structure,
with no index or retrosynthesis call. It proposes up to five overlapping search
regions (complete ring systems, contextual variants, scaffolds and functional
regions). The agent chooses whether any is useful; it can also supply its own core.

```python
event = w.run("suggest_search_fragments", {
    "target_smiles": "CC(=O)c1ccc2c(c1)COc1ccccc1-2", "limit": 5,
})
print(w.call_summary(event))
# Inspect the selected candidate before making a separate precedent-search call.
print(w.inspect_artifact(event.artifact_ref, ("result", "candidates", 0)))
```

Each candidate includes its query, target atom IDs, omitted atoms, boundary bonds,
structural descriptors and cautions. IDs use the returned canonical target;
`target_atoms[].input_atom_index` links to the original parsed input. To extract
an agent-chosen region, repeat the call with `selected_atom_ids=[...]`. Selections
must be connected and preserve full ring systems and required valence/stereo
context; invalid selections are rejected rather than silently expanded.

Ordering is a transparent structural heuristic, not rarity or synthetic difficulty.
Boundary bonds describe query extraction, not recommended disconnections. Simple
cores carry a broad-query caution; only a subsequent search establishes breadth
in the indexed corpus. Suggestions do not automatically search any candidate.

The processed dataset builder publishes the fragment index alongside canonical
observations and the evidence catalog. Default workspaces resolve `fragment_index`
from `datasets/processed_datasets/manifest.json`; no separate local build is needed.
See the [processed dataset migration](../new/processed_dataset_migration_plan.md)
for the build workflow. Explicit custom artifact configurations override defaults.
Restart the scientific chat server and begin a new investigation after updating
code or replacing an index; existing investigations keep their original baseline.
An absent index produces an explicit capability error and is never built by an
agent call. `--max-records N` is available for development pilots; results expose
their restricted `prefix_pilot` coverage.

With an open workspace `w`:

```python
event = w.run("search_fragment_precedents", {
    "query": "c1ccc2c(c1)COc1ccccc1-2", "limit": 5,
})
print(w.call_summary(event))
print(w.inspect_artifact(event.artifact_ref, ("result", "hits", 0, "matches")))
```

SMILES queries allow peripheral substitution and preserve the represented ring
systems. For deliberate flexibility, supply `query_format="smarts"` and explicit
constraints; partial ring queries require `topology="subgraph"`. Query a complete
distinctive core rather than an unrestricted common fragment such as biphenyl.

Inspect `search_status`, `source_scope`, count precision, and the returned hit's
literal `inspect_paths`. `complete` covers the indexed scope; `too_broad` requests
refinement; `partial` records a budget limit. Neither missing data nor a timeout
establishes that a core cannot be synthesized. Construction evidence currently
uses validated supplied maps; other correspondence remains unresolved. Conditions
remain reported observations, not recommendations for a new target.

Procedures join by exact observation ID or explicitly unassigned reaction scope.
Long text is a pageable list of chunks (300 characters each), with hashes and
offsets; per-procedure truncation at 60,000 characters is explicit. Saved worker
diagnostics include stage timings, errors, and stderr. The default workspace
deadline is 10 seconds, with a maximum of 30 seconds including worker startup.

## Evaluate agent use of fragment tools

The main retrosynthesis playbook identifies decision-changing gaps; optional
[fragment advice](../../chem_coworker/scientific_workspace/task_playbooks/retrosynthesis_fragments.md)
helps select a core, inspect construction evidence and explain transfer. The agent
can skip this advice or choose its own core; suggested initial searches remain flexible.

For an explicitly live development comparison, use a fresh output directory:

```powershell
python -m examples.ai_native.fragment_agent_comparison --run-live --output results/ai_native/fragment_agent_comparison_new --timeout 240
```

This uses the configured agent model with its existing sandbox, two structure-only
development cases, and the existing artifact configuration in
`examples/ai_native/artifacts.local.example.json`. It selects `fragment_index`,
`retro_library`, `condition_index` and `procedure_catalog` when configured so both
arms can inspect ordinary precedent records and procedures. Supply `--artifacts PATH` to use your own
mapping, or `--case cyclic_ether` for one pair. Model calls can incur usage.

Each case gets fresh agent-only and fragment-assisted threads with the same
scientific baseline and budgets, alternating arm order across cases. The former
is instructed to avoid both fragment tools and their underlying APIs; this is a
prompt-based ablation, not an access-control boundary. Both arms may use other
available research tools. Shared lesson recall/publication is disabled, and agents
are instructed not to inspect other runs or evaluation answers. One runtime
attempt per arm uses the production investigator prompt and answer validators;
the chat service's repair loop is not included.

`comparison.md` and `comparison.json` retain every outcome, latency, recorded calls,
returned construction observations and detected arm violations. Individual runs
keep `answer.md`, `trial_report.json`, workspace evidence and runtime logs.
Construction hits are not counted as useful inspected precedents automatically.
Review the cited source, transfer argument and unsupported steps before filling
the pending manual-review fields. Timeouts are not zero-quality chemistry scores.
These cases are neither independently reviewed nor guaranteed absent from model
training; this comparison does not satisfy untouched-evaluation release gates.

The [initial live validation](../../results/ai_native/fragment_agent_comparison/validation.md)
exercised core selection, broad-query refinement and source/transfer interpretation,
but all four 240-second attempts timed out before final submission. A separate
saved-evidence follow-up completed successfully. Use an explicit larger budget
(for example `--timeout 600`) for a follow-up comparison; faster or better completed
answers have not yet been established.

## Deterministic fragment-guided retrosynthesis POC

The [deterministic development POC](Deterministic_Fragment_Retrosynthesis_POC.md)
connects target-derived fragment queries and observed construction witnesses to
the canonical single-step retrosynthesis engine. It records source-operator
compilation, rejection evidence, witness-directed searches and repeat checks,
without an LLM. Its default example is `Fc(cn1)cc2c1c(c3ccccc3OC)n[nH]2`.

```powershell
python -m examples.ai_native.fragment_guided_retrosynthesis_poc --output results/ai_native/my_fragment_retro_poc
```

This produces local JSON evidence and an HTML molecular review report. It is a
bounded single-step investigation, not a complete route or independent evaluation.

The regular research workbench also exposes **Fragment-guided retro**. Start with
`python -m app.web_api --workbench --build --port 8000`, select the mode and use
the default **Assisted fragment research** workflow: keep a full target, choose
or edit a separate fragment query, search, revise deliberately, inspect procedures,
select source observations and assess transfer. Query revisions, notes, results
and errors remain in bounded browser history and can be exported. The baseline
is optional. Discovery requires the prepared fragment index; transfer also needs
the selected compact/full operator library. **Automatic POC comparison** retains
the earlier automatic selection and baseline experiment. Both workflows share
the domain implementation and chemistry gates. See the
[POC documentation](Deterministic_Fragment_Retrosynthesis_POC.md) for limits and
HTTP contracts. Interactive calls run once; use the CLI for pinned, recorded
investigations and repeated-run checks.

## Focused molecular inspection

Two optional, local RDKit tools help answer structural questions without loading
an index or running forward prediction:

- `compare_molecules`: compare a target and a precedent, returning a strict common
  core, unmatched atoms, attachment boundaries, coverage and possible alignments.
  Supply `core_smiles` to inspect your chosen core without an MCS search. Otherwise
  MCS defaults to a two-second search timeout (maximum five); identical constitution
  skips the search. Timeout results remain partial, and symmetric alignments are
  explicitly ambiguous. Automatic search returns one core, not all equivalent cores.
- `inspect_reactive_sites`: inspect selected atoms and their neighborhood using the
  existing motifs and steric/electronic descriptors. Other detected sites stay
  visible, without claiming experimental competition or selectivity. Omit the
  selection to inspect all sites. Potential unassigned atom and double-bond stereo
  are included alongside specified stereo.

```python
comparison = w.run("compare_molecules", {
    "left_smiles": "Cc1ccccc1", "right_smiles": "Clc1ccccc1",
    "core_smiles": "c1ccccc1",
})
print(w.call_summary(comparison))
# Complete atom pairs and attachment differences remain in the saved result.
print(w.inspect_artifact(comparison.artifact_ref,
                         path=("result", "alignments"), limit=1))

site = w.run("inspect_reactive_sites", {
    "smiles": "CCBr", "selected_atom_ids": [2], "radius": 1,
})
print(w.call_summary(site))
```

Atom IDs are zero-based positions in each **returned canonical SMILES**, consistent
with `suggest_search_fragments`; `input_atom_index` links to the parsed original
SMILES. Inspect `result.molecule.atoms` (or `result.left.atoms` / `result.right.atoms`)
before selecting unfamiliar structures. Salt mixtures, radicals and wildcards are
rejected explicitly; nothing is silently stripped, neutralized or tautomerized.
Charge, isotopes, aromaticity and ring topology remain constrained. Original SMILES
and warnings are saved, including ignored atom-map labels.

These comparisons are structural evidence, not reaction atom mapping or proof that
conditions transfer. `core_smarts` is a search pattern; strict checks apply to the
returned atom pairs. Stereo equivalence is assessed only for otherwise identical
graphs; differing graphs retain separate stereo inventories and an explicit
unassessed comparison. A changed CIP label is not interpreted as mechanistic
inversion. Full descriptors, evidence and version metadata remain in call artifacts;
the agent sees concise summaries first. These tools do not satisfy chemistry-review
or untouched-evaluation release gates.

## Assess starting materials

Start with `m = w.materials()` for evidence without a planning decision.
Use `m.check_many(smiles, kind="smiles")` for a collection of structures,
`m.check_recipe(obs)` for the ingredients in a saved precedent and
`m.check_route(route_ref)` for a route with its planning decisions.
The [material guide](materials.md) explains identity conflicts, supplier
dates, source coverage and exploratory structure searches.

`assess_starting_material` checks the same three stock sources as the Workbench.
Exact local and approved common commercial matches permit a stop. Set
`allow_common_commercial=False` to require local evidence with purchasing disabled. Enable
`allow_supplier_purchase` for routes that can use dated in-stock supplier
matches as conditional endpoints. Literature records provide citations for
follow-up. Explicitly unavailable structures override stopping decisions.

```python
event = w.run("assess_starting_material", {
    "smiles": "CCO",
    "allow_supplier_purchase": False,
    "unavailable_starting_materials": [],
})
print(w.call_summary(event))
```

Results use `starting_material_assessment.v2` and retain the complete stock
check, descriptor provenance, `stop_expansion` and `stop_reason`. Missing or
failed indexes are reported separately from a completed no-match lookup.
The historical `allow_registry_stop` and `allow_literature_stop` arguments can
request supplemental registry or exact product evidence. Molecular weight is
reported as a descriptor.

To pin the stock files to an investigation baseline, specify
`local_stock_index`, `stock_portfolio` and `literature_molecule_index` when
creating it. Otherwise the workspace uses the configured local paths.

## Available operations and ownership

`catalog` prints exact callable signatures. No arbitrary import or code execution
is accepted through the operation dispatcher.

| Operation | Owner and input | Evidence / limitation |
| --- | --- | --- |
| `analyze_reaction` | `reactive_taxonomy`; `reaction_smiles` | Complete analysis, versions, edits, interpretations, ambiguity, warnings. |
| `analyze_bond_fate` | `reactive_taxonomy`. Supply `reaction_smiles`, `side`, `component_index` and `atom_indices`. | Before and after evidence for one bond. Leaving-group loss may be scoped to the main product. |
| `find_molecule_occurrences` | `condition_recommender`. Supply `smiles` and optionally `side`, `offset`, `limit`. | Exact component lookup on either side using `fragment_index`. Follow `next_offset` for repeated occurrences. |
| `read_precedent_observations` | `condition_recommender`. Supply 1–100 `observation_ids`. | Catalog-bound reports with original measurements, procedures, resolved recipes and missing or blocked evidence. |
| `resolve_material` | `cas_tools`. Supply `query` and optional `kind`. | Offline exact identity, competing claims and warnings. |
| `check_materials` | `cas_tools`. Supply 1–500 `queries` and optional `kind`. | Ordered exact checks across the local list, approved registry, suppliers and literature. |
| `check_recipe_materials` | `condition_recommender` and `cas_tools`. Supply a saved observation `source_ref` and `observation_id`. | Repeated source occurrences, stage assignments, identity conflicts and exact evidence. |
| `search_materials` | `cas_tools`. Supply `query` and `mode` of `forms`, `analogues` or `substructure`. | Bounded local and registry candidates. No claim of interchangeability or supply. |
| `find_related_experiments` | `condition_recommender`. Supply `observation_id` and optionally `limit`. | Other observations sharing the catalog reference. May include rejected records. |
| `prepare_precedent_search` | Persistent fragment worker. Optional `timeout_seconds` of 1–120. | Load the fragment library once within `ScientificWorkspace.session`. Check the recorded execution for library reuse. |
| `analyze_molecule` | `reactive_taxonomy`; `smiles` | Graph-derived target audit; reactive sites are hypotheses. |
| `compare_molecules` | `reactive_taxonomy`; `left_smiles`, `right_smiles`, optional `core_smiles`, `timeout_seconds` | Strict structural cores, differences, coverage, ambiguous alignments and stereo scope. No dataset dependency or reaction-map claim. |
| `inspect_reactive_sites` | `reactive_taxonomy`; `smiles`, optional canonical `selected_atom_ids`, `radius` (0–3) | Focused motifs and existing descriptors, other sites and assigned/unassigned stereo. No experimental selectivity prediction. |
| `assess_starting_material` | `cas_tools` stock check and `condition_recommender` assessment; `smiles`, optional `allow_common_commercial`, `allow_supplier_purchase` and `unavailable_starting_materials` | Exact local, approved commercial, supplier and literature evidence with source status and explicit terminal decision. |
| `recommend_conditions` | `condition_recommender`; `reaction_smiles`, optional `top_k`, `search_scope` | Canonical shared-core results with compatibility, ranking, and provenance unchanged. Requires `condition_index` and `shared_core_index`. |
| `compare_condition_context` | `reactive_taxonomy` via `condition_recommender`. Supply `reaction_smiles` and `source_smiles`. | Align the reacting partners of two submitted structures. Return reusable query requirements and covered, missing and unresolved features. Works without a dataset. |
| `find_condition_precedents` | `condition_recommender`. Supply `reaction_smiles` and optionally `required_features` and `candidate_limit`. | Search a bounded pool of structural leads using `condition_index` and `shared_core_index`. Preserve observation IDs, outcomes and remaining gaps. See the [Python example](#search-by-a-missing-partner-feature). |
| `review_condition_leads` | `condition_recommender`. Supply a saved condition search `source_ref` and optional zero-based `positions`. | Check observation identity and each intact recipe against the saved target in selection order. Requires the matching evidence catalog. See [reviewing conditions](condition_reviews.md). |
| `generate_weak_label_screening_array` | `condition_recommender`; `reaction_smiles`, optional `array_size` (default 24, currently 1–250), `source_reaction_type_hint` | Diverse intact recipes from separate weak-label observations after graph-query and compatibility checks. Requires `weak_label_records`; its sibling recipe catalog is automatically baseline-pinned as `weak_label_recipe_catalog`. No structural condition index required. Preserves unverified-source warnings, recipe IDs and source row numbers; may return fewer recipes. |
| `search_fragment_precedents` | `reactive_taxonomy` and `condition_recommender`. Supply `query`, optionally `query_format`, `topology`, `limit`, `timeout_seconds`, `search_side` and one bond focus. | Bounded discovery with per-embedding evidence. With `target_smiles`, select `required_formed_bond` on a product, `required_broken_bond` on a reactant, or `required_preserved_bond` on one specific side. Requires the prebuilt `fragment_index`. |
| `suggest_search_fragments` | `reactive_taxonomy.search_fragments`; `target_smiles`, optional `limit` (1–5), `selected_atom_ids` | Optional, overlapping, target-derived queries with atom provenance and boundaries. No index, corpus call, retro, mapping, forward check or mandatory workflow. |
| `get_precedents` | Canonical index; `reaction_ids`, optional `offset`, `limit` | All indexed fields, distinct observation IDs, admission/condition status, missing IDs, pagination. Indexed records are reduced representations of source data. |
| `get_procedures` | Configured `procedure_catalog`; `reaction_ids` | All matching procedure observations, including missing fields. No invented procedure text. |
| `get_routes` | Pinned route catalog, either `route_ids` or one `observation_id`, optional `include_tree`, `include_source`, `offset` and `limit` | From a search hit, retrieve its route memberships, source topology and exact-observation procedure when the pinned evidence catalog supplies it. |
| `inspect_condition_precedents` | Canonical condition index, optional procedure catalog; `reaction_smiles`, `reaction_ids`, optional `offset`, `limit` | Selected-observation structural differences, full recipes, compatibility, publication counts, missing fields and exact procedure links. No new ranking or transfer claim. |
| `propose_condition_adaptation` | Registry and canonical recipe assessment; `source_ref`, `observation_id`, `components`, `operating_conditions`, `change_reasons`, `evidence_refs`, `assumptions`, `risks` | Preserve the inspected recipe and an explicitly proposed replacement, attributed changes and compatibility. See the example below. |
| `resolve_recipe` | `condition_registry`; typed `components` and optional operating values | Canonical identities, contextual roles, raw identifiers, uncertainty, provenance. |
| `assess_recipe` | `condition_recommender`; `reaction_smiles`, resolved `recipe` | Existing compatibility result; no yield or experimental-success prediction. |
| `disconnect_target` | Existing single-step coworker and `core_retrosynthesis`; `target_smiles`, optional search limits and `include_conditions` | One target only: validated strategies, concrete precursor realizations, precedent IDs and warnings. Requires `retro_library`; conditions default off and require condition artifacts when enabled. No stock index, recursive expansion or internal LLM review. |
| `find_similar_routes` | One connected `target_smiles` and optional `limit` from 1 to 5 | Multistep analogue routes with source IDs, dependencies, reported conditions and caveats. Requires a [prepared route index](route_pilot.md), `route_catalog` and `evidence_catalog`. |
| `assess_route_step` | `proposal`, optional `include_conditions` and `evidence_refs` | Requires `retro_library`. The step review records structural and compatibility checks, including screening coverage and supplied-recipe conflicts. Pinning both corpus indexes adds the closest graph-qualified precedent, partner differences, source outcome and search limits. |
| `assess_step_plausibility` | [Standalone precedent assessment](../new/standalone_step_plausibility.md) using the pinned condition and shared-core indexes | Pass `reaction_smiles` directly or a saved assessment's `source_ref` and, for a route, its `step_id`. The top level retains the v2.2 baseline. Inspect `assessment.enhanced` for stereo relevance, measured outcomes, transferability, search limits and advisory promotion. A saved step can cite the check through `evidence_refs`. |
| `assess_route_proposal` | Same assessor plus route topology, optional `unavailable_starting_materials` and assessment options | Records the steps that form bonds retained in the final target, required starting fragments, per-step evidence, the weakest-step basis and any gaps. Retains invalid proposals and checks declared material constraints against the route leaves. |
| `inspect_route_step` | Saved proposal `source_ref`, `step_id` | Retrieves the saved step review, its gates, upstream and downstream steps, molecular audits and the supplied-recipe assessment. |
| `inspect_step_precedents` | Saved `source_ref`, optional `realization_id` or `step_id`, `offset`, `limit` | Actual supporting reactions for a disconnection realization or assessed step. Use `realization_id` for disconnections, `step_id` for route assessments/revisions, and neither for a single-step assessment. Follow `page.next_offset`; the shared answer contract validates inspection links for final step structures. |
| `assess_route_step_forward` | Saved route `source_ref`, eligible `step_id`, decision-changing `question`, optional `timeout_seconds` (1–30; default 30) | Optional single-step product-competition challenge using a prebuilt, baseline-pinned `forward_library`. A killable worker records stages and timeout/error; no route-wide prediction or library rebuilding. Does not upgrade the saved route's admission. |
| `revise_route_branch` | Core explicit route edit plus complete reassessment; `source_ref`, `remove_step_ids`, `replacement_steps`, `reason`, `risks`, optional `assumptions`, `evidence_refs` | Preserves the source, inherits material constraints and condition settings, reassesses all steps and topology. Optional forward challenges are separate and not inherited. Empty removals can extend a leaf branch. No automatic improvement or admission claim. |
| `compare_route_proposals` | Recorded results for 2–5 `source_refs`, optional `input_refs` from their exact input reviews | Compares alternatives for the same target under the same settings. Shows shared exact reactions, traced target bonds, coverage, step evidence and unresolved assignments. Input reviews distinguish local list matches from other starting-material decisions. |

For a mapped cyclic ketoxime ring expansion, `migration_geometry` checks the
ring carbon that moves to nitrogen and reports the lactam that the other
migration would give when it has distinct connectivity. An unspecified C=N
geometry leaves the migration unresolved. For an explicitly drawn oxime, the
review compares the migrating bond with the oxime O across C=N. Anti alignment
is consistent with the conventional migration. Substrate preparation,
isomerization and the observed product distribution need separate evidence.

For an absolute R/S assignment, inspect the submitted precursor and product
with `inspect_reactive_sites`. The mapped reaction signature in release
`05fd3b97e436c3ba79147e26` can record a different CIP descriptor. For example,
the stored ethyl lactate proposal reports S→S at its mapped center. Molecular
inspection gives R for both the submitted lactic acid and ester. Both represent
retention in the proposed structures. Experimental stereochemical purity needs
its own evidence.

Recipe input example:

```json
{
  "components": [
    {"raw_identifier": "ethanol", "identifier_type": "name", "source_field": "user"}
  ]
}
```

Do not fill unreported operating values with defaults. `source_field` preserves
provenance; the registry decides identity and roles. Proposed recipes remain
hypotheses even after normalization or compatibility assessment.

`assess_recipe` distinguishes `conflict`, `unknown` and `invalid_input`. Inspect
`status`, `hard_conflicts`, `warnings` and `unresolved_requirements`;
`compatible=False` alone does not establish chemical incompatibility. Precedent
inspection counts describe the selected indexed scope, not independent publications.
Procedure links distinguish exact observation IDs from unassigned reaction-level records.

New compatibility results include `coverage` (`compatibility_coverage.v1`), with
executed conflict/penalty rule IDs, applicable regime requirements, reaction
capability status, unresolved condition components, and the score's meaning.
`checked_requirements` lists structural capability requirements, not all executed
rules. `not_covered` means no applicable capability requirement was checked;
`supported` means only the named requirements were satisfied. Neither establishes
conversion, selectivity or yield. Existing admission decisions and ranking scores
are unchanged, and chemistry definitions and indexes need no rebuild.

The scientific chat now shows **Assessment evidence** beside each reaction step.
It resolves cited saved structural assessments and recipe checks by exact complete
reactant/product identity, including stereo and chemical form. Structural gates
and condition coverage remain separate. Multiple matching assessments remain
visible; missing, unavailable and historical unreported coverage are distinguished.
A same-reaction recipe check applies only to its saved recipe, not automatically
to the answer's prose conditions. The read path runs no scientific tools and does
not rewrite saved answers. Conversation responses add `step_assessment_evidence`
and structured step views add `assessment_evidence`; endpoint paths are unchanged.
Restart the server and begin a new investigation for new scientific calls after
this code change. Historical conversations remain readable without invented coverage.

Retrosynthesis in the scientific workspace uses **single-step calls only**. The
agent owns multi-step planning: it selects a concrete realization, chooses the next
intermediate, records alternatives and branch links, avoids cycles, and decides
when to stop or broaden the investigation. It must not invoke the built-in multistep
planner through custom scripts. The standalone planner remains available outside
this workspace; `plan_routes`, `revise_routes`, and `prepare_route_proposal` are no
longer workspace operations. Historical artifacts remain readable, but retired
planner calls cannot be replayed through the current operation catalog.

```python
first = w.run("disconnect_target", {
    "target_smiles": "CC(=O)Nc1ccc(-c2ccccc2)cc1",
    "top_k": 3, "max_templates_to_apply": 40, "max_candidates_to_validate": 10,
})
print(w.call_summary(first))
strategies = w.store.read_artifact(first.artifact_ref)["result"]["strategies"]
# Inspect representatives and alternate_realizations, then explicitly choose an
# intermediate for another disconnect_target call. No branch is expanded for you.
```

Record selected strategy/realization IDs, evidence and stopping reasons in notes.
Assemble chosen steps into `assess_route_proposal`, citing the single-step call
artifacts in `evidence_refs`. Use `revise_route_branch` for explicit branch edits
and `compare_route_proposals` for alternatives. Terminal-material availability
requires separate evidence; no candidates means only that this bounded local
search found no supported disconnection. It does not prove synthetic impossibility.

### Focus a single-step search on one bond

`disconnect_target` contract v2 adds an optional required disconnection bond.
It uses the existing operator library and chemistry validation. First inspect
the target using `inspect_reactive_sites` or `compare_molecules`; use the returned
canonical SMILES and its zero-based atom IDs. Atom-map labels and input SMILES
positions are not these IDs. `focus_target_smiles` binds the selection to the
inspected target and is required when supplying a bond. A stale target, invalid
atom IDs, or a nonexistent bond produces an explicit invalid request result.

```python
# For canonical CCNC, IDs 2 and 3 are the N-methyl bond.
event = w.run("disconnect_target", {
    "target_smiles": "CCNC",
    "required_disconnection_bond": [2, 3],
    "focus_target_smiles": "CCNC",
    "top_k": 3,
    "max_templates_to_apply": 40,
    "max_candidates_to_validate": 10,
})
print(w.call_summary(event))
```

The selected bond must be absent in precursors and present as a validated formed
bond in the forward reaction. Both selected atoms must have precursor contributors.
Ring closure can qualify without splitting the molecule; bond-order changes alone
do not qualify. The policy is `disconnection_bond_focus.v1@1.0`, with target and
check contracts `disconnection_bond_focus.v1` / `disconnection_bond_check.v1`.
Final ambiguous/conflicting mapping evidence cannot satisfy the constraint.

Focused generation preserves RDChiral mapped outcomes until the constraint has
been checked, including symmetric outcomes that otherwise share precursor SMILES.
The check runs before the validation-budget cutoff and is confirmed against the
final reaction observation after existing forward/signature checks. Every returned
focused candidate carries `bond_focus_check.status="verified"` and a typed formed
edit witness. No family name is required. This is structural evidence, not proof
of experimental feasibility. Existing selectivity and compatibility cautions remain.

`bond_focus` echoes the target and selected bond. `search_diagnostics` records
per-level template/validation counts, focus rejections, unresolved checks, budget
exclusions and bounded rejection examples. A zero-result search retains its focus
and diagnostics; it is not silently relaxed. Template retrieval is unchanged, so
the desired operator can still fall outside the template budget. Limits remain
per specificity level; focused calls can try more levels than unrestricted calls.
Ordinary calls retain their generation and ranking behavior. No preserved-core
constraints, automatic precursor expansion or automatic focus selection are added.

For a recorded development comparison against an existing library:

```powershell
python -m examples.ai_native.focused_retrosynthesis_pilot --output results/ai_native/focused_retro_dev --library results/operator_retrosynthesis_poc/full_scale_v3/compact/operator_library_v3.json.gz
```

The ten authored probes compare a fixed single template pool under identical total
template and validation limits, independently check selected-bond compliance, and
report target-specific recovery, candidate counts and observational timings.
The runner uses recorded workspace Python execution; reports and corpus-derived
structures stay under `results/ai_native/`. It does not measure autonomous-agent
route quality or satisfy independent chemistry-review / untouched-evaluation gates.
Restart the server and start a new investigation; existing libraries need no rebuild.

The authored targets and single-step `arguments` are in
[development_cases.json](../../examples/ai_native/development_cases.json).
`start_pilots.py` records the first disconnection; subsequent planning is left to
the agent. These development examples do not satisfy independent review gates.

## Investigate an agent-proposed route

Start a **new chat** after upgrading this scientific code. Existing answers and
artifacts remain readable, but their fixed scientific baseline cannot be resumed
against changed code. Example question:

> My target is `O=C(NCC)c1ccccc1`. My initial sketch uses benzoic acid and
> ethylamine for the final amide step, but ethylamine cannot be purchased.
> Investigate making that intermediate, assess the revised route, and compare it
> with the original. Use local evidence and keep selectivity and condition gaps explicit.
> Start with the default structural checks; leave condition retrieval and forward
> checking for a follow-up and report those checks as not run.

The agent now has the proposal, inspection, branch revision and comparison operations
above. Route drawings and the before/after explanation use the existing structured
answer format. A gate may be `unresolved`, `not_run`, or `out_of_scope`; these do not
mean either experimental success or impossibility. The tool's completed execution
does not convert a proposed step into a reported experiment.

For direct Python access in an initialized workspace:

```python
original = workspace.run("assess_route_proposal", {
    "proposal": {"target_smiles": "O=C(NCC)c1ccccc1", "steps": [{
        "external_step_id": "amide", "target_smiles": "O=C(NCC)c1ccccc1",
        "precursor_smiles": "O=C(O)c1ccccc1.NCC",
    }]},
    "unavailable_starting_materials": ["NCC"],
})
revised = workspace.run("revise_route_branch", {
    "source_ref": original.artifact_ref,
    "remove_step_ids": [],
    "replacement_steps": [{
        "external_step_id": "amine", "target_smiles": "NCC",
        "precursor_smiles": "CC=O.N",
    }],
    "reason": "Investigate making the unavailable intermediate",
    "risks": ["Hypothesis: selectivity, actual stock and operating conditions remain unverified"],
})
routes = [original.artifact_ref, revised.artifact_ref]
inputs = [workspace.run("inspect_route_inputs", {"source_ref": ref}) for ref in routes]
comparison = workspace.run("compare_route_proposals", {
    "source_refs": routes, "input_refs": [check.artifact_ref for check in inputs],
})
print(workspace.call_summary(comparison))
```

Here the two routes share the amide step. To examine how well documented the
added amine preparation is, check that step against the workspace's pinned indexes.

```python
check = workspace.run("assess_step_plausibility", {"source_ref": revised.artifact_ref, "step_id": "amine"})
print(workspace.call_summary(check)["result_summary"])
```

For a pivotal step inspect `enhanced.positive_match` and `enhanced.adverse_match`
together. A neutral recommendation leaves the route's priority unchanged.
The scorer does not establish selectivity, assess the proposed recipe or rank
entire routes. Use `include_enhanced=False` for the frozen v2.2 baseline.
The standalone check can retry a capped search from 128 to 512 candidates.
An explicit `candidate_limit` fixes the budget unless you also set a larger
`expansion_limit`. Embedded route reviews use a fixed cap of 128 per step.

Each proposed step requires `external_step_id`, `target_smiles` and dot-separated
`precursor_smiles`. Optional supplied mapping is independently validated. Optional
`proposed_conditions` is a resolved recipe from `resolve_recipe`; assessment of that
recipe remains separate from analogue-condition retrieval (`include_conditions`).
Condition retrieval defaults to false and is inherited during revision. To replace an existing step ID, explicitly
include it in `remove_step_ids`. Disconnected remnants are reported as invalid;
they are never silently deleted. Unchanged downstream steps are reassessed as well.

Start with the standard structural assessment, then investigate the gap most likely
to change the answer. In particular, missing halogen or oxygen contributors require
source inspection and accurate reactant structures, not broad forward prediction.
Never invent a donor or mapping merely to pass a gate.

Forward prediction is optional and applies to one eligible step of a saved route
assessment/revision. Use it when competing products could change a route decision:

```python
challenge = workspace.run("assess_route_step_forward", {
    "source_ref": original.artifact_ref,
    "step_id": "amide",
    "question": "Could a competing product make this step unsuitable for the proposed route?",
    "timeout_seconds": 30,
})
print(workspace.call_summary(challenge))
```

The optional `forward_library` artifact is configured in the same artifact JSON as
`retro_library` and pinned at investigation creation. The example configuration
selects `results/operator_retrosynthesis_poc/full_scale_v3/compact/forward_operator_library_v1.json.gz`.
Build the library separately before starting an investigation; scientific chats do
not build libraries or run forward prediction across the entire route. Missing
forward data does not prevent standard route assessment or single-step retrosynthesis.
The worker's 30-second maximum covers loading and prediction, records stage timings,
and stops unfinished work automatically. Manual process polling is unnecessary.
Inspect a timeout or error as an unresolved check; do not report it as passed.
The challenge is separate evidence and does not rewrite the original route assessment.
Structural validation inside `disconnect_target` and the normal route assessor is
unchanged. Historical route-wide forward calls remain readable, but the workspace
no longer permits enabling that expensive path through `include_forward=True`.

The declared material constraint checks route leaves only. Making an intermediate
can remove the need to purchase it, but does not prove that its new precursors are
available. Actual stock lookup and experimental validation remain separate.

Reproducible authored development example, including fresh-session replay:

```powershell
python -m examples.ai_native.route_revision_pilot --output results/ai_native/route_revision_01 --library results/operator_retrosynthesis_poc/full_scale_v3/compact/operator_library_v3.json.gz
```

This script supplies a predefined hypothesis; it is a contract demonstration, not
an agent-quality comparison or untouched chemistry evaluation.

## Search by a missing partner feature

Use the [investigation initialized above](#start-an-investigation) with both
indexes available for the search. This C–N example compares 2-aminopyridine
with aniline. The aryl partners are the same. The question is whether any
indexed observation also has a ring nitrogen two bonds from the reacting
nitrogen on the amine partner.

```python
from chem_coworker.scientific_workspace import ScientificWorkspace

rxn = "N#Cc1cc(Cl)ccc1Br.Nc1ccccn1>>N#Cc1cc(Cl)ccc1Nc1ccccn1"
analogue = "N#Cc1cc(Cl)ccc1Br.Nc1ccccc1>>N#Cc1cc(Cl)ccc1Nc1ccccc1"

with ScientificWorkspace.session("results/ai_native/my_investigation") as w:
    print(w.help("conditions"))
    q = w.conditions(rxn)
    pair = q.compare(analogue)
    print(pair.status, pair.unresolved, pair.warnings)
    gap, = (
        f for f in pair.missing
        if f.kind == "heteroaryl_nitrogen" and f.distance_to_edit == 2
    )
    print(gap.partner, gap.precursor_smiles)

    pool = q.search(candidate_limit=128)
    focused = pool.where(gap)
    print(pool.candidate_count, pool.candidate_truncated, len(pool), len(focused))
    for hit in focused.hits[:3]:
        print(hit.observation_id, hit.outcome, hit.missing, hit.source_only)

    # Alternatively, record the filter itself as part of a replayable search.
    saved = q.search(required_features=[gap], candidate_limit=128)
    assert saved.hits == focused.hits
    print(w.call_summary(saved.artifact_ref))
    if saved:
        lead = saved.hits[0]
        print(w.run_summary("inspect_condition_precedents", {
            "reaction_smiles": rxn, "reaction_ids": [lead.reaction_id],
        }, evidence_refs=(saved.artifact_ref,)))
```

- **Use the returned feature directly.** Its identity includes the query graphs,
  partner, occurrence and definition version. Distances count heavy-atom bonds.
  Presence and position are separate requirements. Keep uncertain alignment in
  `unresolved`. A submitted analogue alone establishes no literature claim.
- **Read the search bounds.** The limit of 1–512 applies before feature selection.
  Both paths require all selected features in the same observation. They check
  the entire qualified pool, including rows omitted from the preview. Neither
  expands retrieval. An empty result with `candidate_truncated=True` leaves
  candidates unexamined. Increase the bound if useful.
- **Keep the evidence traceable.** A local `where(*features)` reuses the parent
  artifact without an index call. A new `search` records a separate artifact.
  For JSON calls, pass complete objects from `result.requirements`. The comparison
  summary gives `missing_requirement_indices` for inspection.
- **Check transfer separately.** Search status describes the query context.
  Inspect each lead's remaining differences, observation ID, measurement basis
  and source procedure. Zero and unknown yields remain visible. Use
  `recommend_conditions` or `assess_recipe` for compatibility and recipe decisions.
  A matching feature alone cannot establish experimental feasibility.

For custom local features, [review conditions at a specific site](condition_reviews.md).
Select the reacting partner from `pool.query_graph.partners`, then use
`pool.at_site(partner, smarts, atom=0)` to distinguish matches, absences and
unresolved correspondences. `review = q.review(pool)` checks the sources and
individual recipes in one recorded call. Apply `review.for_leads(split.matched)`
to explore the matching reports. Inspect `review.ingredients()` for literal terms
and `review.groups(key)` for reversible, caller-defined groups. Use
`review.summary()` for counts and `row.brief()` for the source, outcome,
ingredients and target rule coverage. Use `row.brief(detailed=True)` for the
full context, warning codes and stages. Export exact selected observations
with `q.evidence(review.artifact_ref, row_ids)`.
To continue in another script, use `q.resume(search_ref)` or
`q.resume_review(review_ref)` in the same investigation.

## Investigate and propose condition changes

```python
inspection = workspace.run("inspect_condition_precedents", {
    "reaction_smiles": reaction_smiles,
    "reaction_ids": selected_precedent_ids, "offset": 0, "limit": 10,
})
inspection_ref = inspection.artifact_ref
result = workspace.store.read_artifact(inspection_ref)["result"]
print(result["distinct_reference_count"], result["page"]["next_offset"])
```

Follow `next_offset` when needed. Distinct-reference counts describe the selected
page, not whole-corpus support or independently replicated experiments. Full
indexed recipes and raw procedure records retain their provenance. Procedures
without an observation ID remain reaction-level evidence; do not transfer their
conditions to every observation. Missing data remains missing.

Only after inspecting actual supporting evidence, prepare the complete replacement
component list and operating values. In the following example, the proposal and
rationale variables must come from that investigation; no default temperature,
quantity, time or yield is supplied:

```python
proposal = workspace.run("propose_condition_adaptation", {
    "source_ref": inspection_ref, "observation_id": selected_observation_id,
    "components": proposed_components,  # ConditionComponentInput dictionaries
    "operating_conditions": proposed_operating_conditions,
    "change_reasons": reasons_by_changed_field,
    "evidence_refs": supporting_artifact_refs,
    "assumptions": explicit_assumptions, "risks": unresolved_risks,
})
```

This operation preserves the original recipe, normalizes the replacement through
the registry, records before/after values for every changed bucket or operating
field, and assesses compatibility. Reasons must cover exactly those changed
fields. The proposal is always agent-authored and unreviewed; reference checks do
not establish that an adaptation is justified. Staged-protocol/declared-absence
editing is not supported yet. Abstain when evidence cannot support a change.

## Custom analysis and persistent notes

For **recorded execution**, save a Python script inside the investigation. It
receives input/output JSON paths in `sys.argv[1:3]`. For example, `count.py`:

```python
import json
from pathlib import Path
import sys

request = json.loads(Path(sys.argv[1]).read_text("utf-8"))
inspection = request["evidence"][request["parameters"]["inspection_ref"]]["result"]
count = sum(not row["missing_operating_fields"] for row in inspection["precedents"])
Path(sys.argv[2]).write_text(json.dumps({"observations_with_all_four_operating_fields": count}), "utf-8")
```

Run it through the workspace:

```python
event = workspace.run_python(
    "count.py", {"inspection_ref": inspection_ref},
    evidence_refs=(inspection_ref,), timeout_seconds=60,
)
print(workspace.call_summary(event))
```

The CLI equivalent is `run-python WORKSPACE count.py --input parameters.json
--evidence sha256:REFERENCE --timeout 60`. Parameters are a JSON object. The
runner snapshots inputs and script text, records output/log hashes, rejects
nonzero exits and invalid output, and limits execution to 1–120 seconds. Custom
scripts are trusted local code with your OS permissions, not a security sandbox.
Keep external dependencies in the baseline and do not mutate source/data.
Custom execution is not automatically replayed or chemically validated.

Use Python directly when a question requires a new comparison. Call the same
domain packages and save the script, inputs, outputs, and assumptions. The
workspace does not run attached scripts automatically.

```python
from chem_coworker.scientific_workspace import ScientificWorkspace

workspace = ScientificWorkspace("results/ai_native/my_investigation")
event = workspace.run("analyze_molecule", {"smiles": "CCO"})
workspace.store.note(
    "hypothesis", "The proposed transfer needs additional evidence.",
    evidence_refs=(event.artifact_ref,),
)
workspace.store.attach_file(
    "results/ai_native/my_analysis.py",
    description="Exploratory comparison; assumptions documented in the script",
    evidence_refs=(event.artifact_ref,),
)
workspace.store.set_status("insufficient_evidence", "Need an independent procedure")
```

The CLI also provides `note`, `attach`, and `status`. Notes are explicitly
agent-authored and unreviewed. An agent-written `review` note is not independent
chemist sign-off. Lifecycle states include `active`, `completed`,
`insufficient_evidence`, `failed`, `cancelled`, and `budget_exhausted`. Resume a
stopped investigation with an explicit `active` transition and reason.

`execution_status=completed` means an operation returned normally. Inspect the
domain's `valid`, `status`, warnings, and limitations separately. A normal return
with insufficient scientific evidence is not an execution failure or chemical
success. Exceptions are saved as errors. Ctrl+C saves a cancelled call when
handled by the running process; a forcibly killed process cannot guarantee that.

Storage is a local single-writer directory with atomic JSON writes and immutable
content-addressed artifacts. Concurrent writers fail explicitly. After a crash,
inspect a leftover `.writer.lock` before manually removing it. No durable
background-job queue or remote multi-user execution service is implemented yet.

## Development pilots

```powershell
python -m examples.ai_native.start_pilots --output results/ai_native/new_pilot
python -m examples.ai_native.inspect_condition_transfer results/ai_native/new_pilot sha256:REPLACE_WITH_RECOMMENDATION_HASH
```

The starter records initial calculations. The external agent inspects the
evidence and decides subsequent calls; the script is not a replacement agent
runtime. These are authored development tasks, not untouched evaluation cases.
No new held-out partition or independent review is claimed.

Current baseline limitations include the two ambiguous BINAP identifiers in the
registry audit and shared-core results awaiting independent review. The direct
recipe assessor now reports unresolved signatures as `unknown` and invalid
input separately; `compatible=False` alone does not mean a chemical conflict.
The workspace preserves these contracts and records the limitations. It does
not treat incomplete validator coverage as proof that a proposed reaction is
impossible. Scientific fixes must be separately versioned and reviewed.

See [implementation status](Scientific_Workspace_Implementation_Status.md) for
the pilot findings, validation, and remaining release gates.
