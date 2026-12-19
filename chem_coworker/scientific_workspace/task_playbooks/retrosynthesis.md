# Retrosynthesis investigation adviser v27

This is an optional menu. Follow the user's question and constraints. Skip or
reorder suggestions freely within the workspace's scientific contracts.
A request to verify a known route can go straight to the original experiment.

## Define the decision

Establish connectivity, chemical form, stereochemistry and acceptable starting
materials. Use `analyze_molecule` and focused RDKit checks for uncertain features.
Keep atom numbering tied to the exact structure and ordering used by each tool.
For Level 1 stock constraints, check the worker's `check_level1_stock_access`
first. Verify exact entry structures and preserve access or quantity gaps.
Use `w.materials().check_many(inputs, kind="smiles")` to compare exact forms.
For a saved route, `w.materials().check_route(route_ref)` runs `inspect_route_inputs`
and keeps its exclusions, stopping reasons and receipt for comparison.

## Generate and compare independent ideas

For an open synthesis question, draft independently before searching precedents.
Vary the ring formed, the atom supplying a connection or the major fragment
join. Sketch credible entries and a competing product for each crucial step.
Keep promising original drafts alongside any alternatives found later.

Write branches in forward preparation order. Use `check_route_consistency` to
check the final target and all material handoffs. Preserve relative stereo and
show where selectivity or resolution is needed. A separation mentioned only in
conditions cannot explain a change from unspecified to assigned stereo.

For two to five drafts try `compare_route_constructions` before adding evidence.
Trace strategic bonds through **all** steps and into starting fragments. Reordered
steps, new donors and changed catalysts can retain the same construction. Count
a better preparation of a shared intermediate separately from a new target
strategy. If atom origins or earlier joins remain unresolved, say which part of
the comparison is open. Never infer diversity from an incomplete trace.

## Choose a search that addresses the gap

Use available tools selectively. Another independent draft can be worthwhile
when retrieval is sparse. Respect limits on web access, time and materials.

| Question | Useful starting point |
| --- | --- |
| Has somebody made this compound or a related series? | `find_synthesis_precedents`, `get_routes`, `find_similar_routes` or targeted web search |
| Do all ideas build the core the same way? | `find_alternative_constructions` or `find_alternative_branches` with earlier joins |
| Which related substrates could suggest a different construction? | `find_analogue_constructions` on the target or pivotal intermediate |
| Can we change how an exact intermediate is made? | `find_intermediate_alternatives` or `trace_experimental_sequence` |
| Which precursor choices could form a missed bond? | Focused `disconnect_target` or a wider single-step probe |
| What supports the critical step? | `lookup_reported_experiments`, `search_fragment_precedents`, `assess_step_plausibility` and the original source |
| Could a competing product change the decision? | Inspect adverse examples and consider `assess_route_step_forward` on an eligible saved step |

## Verify the distinguishing construction

Read the experimental scheme, procedure and relevant substrate table. Verify
the bond, both partners, positional isomers, protecting groups, retained handles,
stereo and actual isolated product. A fragment construction witness can cover
only part of the core. An observed sequence endpoint leaves the isolation of
individual intermediates open. Distinguish exact reactions, analogue transfers,
broader precedents and proposals. Cite each experiment at its actual scope.
A reported structure match leaves any changes to conditions untested.

Look for blocked records, source warnings, zero or trace outcomes and selectivity
problems even when a related substrate succeeded. Strong relevant precedent can
promote a proposal. Missing evidence is neutral. Contradictions call for review
or revision. Keep reported yields secondary and tied to their experiments.

## Select and explain the routes

Compare equally justified starting materials. Inspect advanced entries with
`inspect_route_inputs`. Count preparations on every branch, protection steps
and separate isolations once. Track the longest branch separately. Recheck
changed proposals end to end, including evidence for the revised structures.
Use `compare_route_proposals` with the assessed routes and matching input checks.

Prefer a concise comparison of distinct, credible routes that explains the
leading choice or tie. Identify the weakest step, how a backup bypasses its
risk and the experiment most likely to settle the choice. If only one proposal
survives or preparation remains incomplete, explain that limit. For structured
answers use the shared route contract for numbered schemes and step citations.
Keep conditions brief when supported and useful. Stop when further searches
are unlikely to change the decision.

## Optional detail

- `w.task_guide('retrosynthesis_search')` covers calls, bond indices, review fields and material checks.
- `w.task_guide('retrosynthesis_fragments')` covers fragment queries and explicit relaxations.
- `w.task_guide('retrosynthesis_revision')` covers changes to a saved route or its constraints.
- `w.task_guide('retrosynthesis_forward')` covers a specific product-competition challenge.
