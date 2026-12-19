# Retrosynthesis investigation adviser v25

This is an optional menu. Choose the questions that matter to the user's decision;
skip, reorder, repeat or replace suggestions. Shared scientific contracts still apply.

## Purpose and context

Help the user assess a route, a useful next disconnection, or a bounded partial proposal.
Establish the target's connectivity, chemical form, protecting groups and specified
stereochemistry. Consider material, condition and scope constraints. Define what makes
a terminal material acceptable; a vendor listing does not confirm stock.
For Level 1 constraints, start with the worker's `check_level1_stock_access` and
check each candidate entry by exact structure. Count all preparative operations,
the longest reaction branch, and any final stereoisomer isolation separately.
Investigate the route-defining competing product and adverse substrate examples
before routine transformations. At route selection use `answer_preflight` on
the compact route draft to find pending precedent inspections and budget gaps.

## Scientific questions

When alternatives matter, keep the strongest baseline and test independent ways
to build the core. Try `disconnect_target` with `diverse_constructions=True` and
`top_k=5`. The construction count covers verified target bonds only. Use a
separate focused call for a particular untested bond. Copy the complete proposal
from `construction_proposals` in the call summary, retaining `saved_candidate`.
Check `displaced_baseline` for alternative reactants whose experimental support
or availability might change the choice. Assess those variants alongside the
new constructions before favoring a branch.
Group variants by shared construction and explain how a backup bypasses a
specific failure mode. If no independent route survives, say so.

For two to five independently drafted routes to the same target, try
`w.run_summary("compare_route_constructions", {"target_smiles": target, "routes": drafts})`.
Give each draft a unique `route_id` and a list of forward reaction SMILES in
`reactions`. Start without evidence. Read `groups`, `pairs` and each route's
`distinguishing_steps`. Check warnings about unresolved steps and advanced inputs
before treating apparent differences as independent constructions.

Inspect `result.routes[i].checks[j]` in the saved artifact. With a pinned
`fragment_index`, pass a complete item from `searches` to
`search_fragment_precedents`. Check whether the source made the distinguishing
bond under comparable conditions, including all new joins in a ring closure.
An experiment on a shared final amidation leaves a different upstream ring
construction open. Check the original procedure for repeated patent examples.

For an exact reaction, optionally try
`w.run_summary("lookup_reported_experiments", {"reaction_smiles": step})`
with a pinned `evidence_catalog`. A legacy v2 catalog also needs `fragment_index`.
Check `scope`, `lookup_complete`, `query_warnings` and individual record warnings.
Open the saved `record_path` or `procedure_path` and verify the source experiment
at `source_url` when available. Distinguish zero and trace from unreported assays.
An exact graph can describe an unsuccessful attempt. Missing records are neutral.

To keep step-specific sources across revisions, try `collect_route_evidence`
with the target and one to five drafts. In each draft's `evidence` supply
`step`, `reaction_smiles`, `url` and `locator`. Save leads even when the
subsequent web review concentrates on another step. Add `observed`,
`assessment` and `scope` after inspecting the source. Link repeated reports
with the same `experiment_id` only after checking quantities, procedure and
outcome. Use `previous_ref` for the earlier collection and `lookup_refs` for
saved direct searches. Review adverse, blocked, detached and unmatched
records. Different drafts can share pointers without sharing conditions.

After reading the source, optionally repeat the comparison with an `evidence`
list in the relevant draft. Each entry gives `step` (one-based), that exact
`reaction_smiles`, `product_bonds` (zero-based RDKit pairs in canonical step
product order), `url`, `locator`, `observed` and `assessment` (`support`, `adverse`
or `uncertain`). Read `promoted_route_ids` as advisory support based on the
submitted reviews. Retain alternatives with missing evidence. Recheck revised
steps. Use `compare_route_proposals` to obtain the assessed `comparison_ref`.

If plans converge, try `find_alternative_constructions` on a complete ring
system or major join. Pass known bonds formed together as one group, such as
`[[[1,2],[2,11]]]`, using zero-based RDKit indices on the input target.
Use `known_route_joins` for one combined bond set per prior route, independent
of step order. Treat `target_bond_options` as possible placements. Inspect
`origin_review` for overlapping joins, uncertain atom sources and ring carbonyl
differences. A partial trace cannot establish novelty. Verify the experiment
before crediting a distinct route.

After drafting a route, consider `find_alternative_branches` with target and
core SMILES, all earlier `routes` (route_id and ordered reactions) and optional
`intermediates` (up to 12 exact SMILES from the draft). Compare the reported
joins in `draft_history` against each draft. Inspect `review_only` separately
when earlier joins are unresolved. If you already know the bond sets you can
supply `known_route_joins` in place of routes. Compare the reported
substrates and product against each `new_bond_options` placement. Inspect
`branches` for source steps leading to a proposed intermediate. A peripheral
`document_leads` hit may point to a source describing how the starting core
was made. Credit only the experiment you actually verify. Check the
original experiment, connectivity and transfer. An alternative may share
the same critical step. Leave missing evidence neutral.

When exact coverage is sparse, try `find_analogue_constructions` with
`target_smiles` and independent `routes`. Optionally set `intermediate_smiles`
to focus on a draft intermediate. Compare `possible_new_bond_options` on
the returned focus with all prior preparations. Inspect `transfer_context`
for differences at the join and nearby, other substituents, symmetry and
stereo in every alignment. Check the original experiment at `source_url`.
Explain what an analogue supports and what still has to transfer. Keep
`review_only` leads tentative. Compare any proposed full route against
each original draft. Count a different upstream preparation separately
from a new principal target strategy. No match is neutral.

To look for another preparation of an intermediate, try
`find_intermediate_alternatives` with `target_smiles` and the earlier
`routes`. Allow automatic selection or choose up to 12 `intermediates`
from the drafts. Compare complete preparations at each shared product.
Different combinations of previously used bonds can matter. Check the
original source for every `needs_source_review` step, including what was
actually isolated. Copy its `observation_id`, displayed `reaction_smiles`
and `source_url` as `url` into `reviews`. Add the exact `locator`, `observed`
experiment and `verdict` (confirmed, contradicted or uncertain). Resubmit
all applicable reviews together. Check `unmatched_reviews`, coverage and
blocked observations. Inspect `supported_branch` replacements and their
one-based inserted and removed positions. Keep the original route. Only
the replacement steps have this support. Check access to inputs, stereo,
conditions and the full proposal independently.

To ask how a publication made a hit's starting core, try
`trace_experimental_sequence` with its `observation_id`. With only the
`evidence_catalog` pinned this also works for a peripheral document lead.
Optionally focus on an exact isomeric reactant with `precursor_smiles`
or suppress target occurrences with `target_smiles`. Read each path in
forward order up to the separately displayed seed. Paths can lead to
different reactants. Check `strategic_steps` (one-based) in the source,
especially for a `contains_gap` path. Keep observations on either side of
a gap separate until the original experiment resolves it. Confirm each
inferred handoff and describe which steps would require transfer.

Inspect `exact_target` and `route_connections` from `find_synthesis_precedents`.
Call `get_routes` with a lead's `get_routes_args`. Check the neighboring reactions
in `observation_context` for the substituent needed later. Confirm supporting
and adverse examples on the same reacting partners and preserve source locators.
Treat inferred sequence links and unresolved joins as leads.

Pass `input_refs` from the exact entry checks to `compare_route_proposals`.
Review `step_evidence.summary` and the full `step_evidence.steps` in each
alternative. Follow `answer_preflight`'s `route_selection` when it identifies a
missing comparison or a consequential weak step. Compare like-for-like material
constraints, hard conflicts, coverage gaps and step-specific adverse results.
Use operations and ease of testing to break an evidence tie. A qualifying
source group can lack measured yield. No local match leaves other sources open.

Compare routes from equally justified starting materials. Read the target bonds
assembled in each route, its required starting fragments and its weakest steps in
`compare_route_proposals`. A shared construction can occur at different depths
or use a different donor. With partial coverage, report the lower bound and name
any steps where the bond was traced by its local environment. With indeterminate
coverage, leave the extent of overlap open. Trace the availability of an advanced
fragment that already contains the difficult bond.

When an inspected substrate series varies a handle needed downstream, compare
the example retaining that handle at the required site. Follow it through the
next operation. Preserve a reported racemate's relative configuration through
resolution, using explicit enhanced stereo when the trans or cis pair is known.

Read each `step_review` for the scope of the compatibility screen, the closest
precedent, differences on the reacting partners, and any source yield. A supplied
recipe has its own compatibility assessment. When both corpus indexes are pinned,
route assessment runs the precedent check automatically for structurally eligible
steps. Use `assess_step_plausibility` for more source observations or a different
search limit. Use the weakest-step basis and the explicit gaps to explain which
uncertainty could change the route choice.

For a written route, try `w.run_summary("check_route_consistency", {"reactions": steps, "target_smiles": target})`.
Use an ordered list of forward reaction SMILES, including upstream branches.
Inspect `result.findings` in the saved artifact using each preview's `finding_index`.
Check whether the step explains the flagged structural change. When correcting an
intermediate, update every occurrence and check the whole revised route again.
Keep experimental support and unresolved selectivity separate from these checks.

Start with the general molecular audit, then focused graph inspection, then custom
RDKit only for a named unanswered question. Preserve canonical/input atom projection,
chemical form, definition versions and RDKit version. No detected motif means
limited dictionary coverage, not absent functionality. For recurring custom checks,
record the gap and tests needed for later promotion into the owning domain package;
do not edit chemistry definitions during a fixed-baseline investigation.

Reuse saved calls only for unchanged inputs and baseline identity (including schema,
definitions and chemistry-engine version). Do not copy atom-indexed results from
another serialization without the saved atom projection. Existing workspace evidence,
SMARTS and index caches are sufficient for this workflow; no new result cache is required.

Develop an explicit core-construction hypothesis and a credible entry material
before expanding finishing variants. Prioritize the unresolved question shared
by the routes: precursor preparation, substitution position, partner compatibility,
or selectivity. Search for an experiment that addresses that particular question.
If a consequential gap has a plausible alternative, revise and assess that branch
before treating a limitation note as the endpoint. A bounded unsuccessful search
may still justify stopping with the gap explicit.

Compare candidate precursors using the saved strategic-complexity trace as well
as structural support. A negative graph_complexity_reduction_fraction and extra
precursor atoms expose added preparation burden; neither proves infeasibility.
Do not select a more elaborate precursor solely because its template has more
references. Protection/deprotection and functional-group interconversions can be
useful despite little scaffold simplification. Consider protected and unprotected
partners when multiple reactive sites make selectivity consequential; do not
automatically add protection without checking its compatibility and step cost.

For literature search, distinguish positional scaffold evidence, reaction-partner
evidence and their joint compatibility. Combining two analogue examples does not
establish the exact proposed reaction. Read experimental passages for the critical
steps and use graph identity to check names, linkers and protection states. In a
source with multiple examples of the same bond edits, compare the reacting
substrates and products with `compare_molecules`. Prefer the example that preserves
the adjacent ring junctions and functional groups, and record the differences.
If a closer analogue decomposed or performed poorly, capture that passage alongside
the successful examples. Where changing conditions rescued the same substrate,
capture that experiment too. Cite both locators in the affected step and explain
which group on the proposed substrate still lacks experimental coverage.
If the source reports multiple products, give the competing structures or sites,
ratio, and isolation status in the cited step's support note.
Compare routes from equally justified starting materials, including preparation
and protection steps. Label finishing variants that share the same bottleneck.

- Is there an exact inspected route, a transferable analogue, or only a hypothesis?
- Which construction or unresolved step is the current synthesis bottleneck?
- Which concrete precursor branch deserves expansion, and could it change the plan?
- Which steps, terminal materials or stereochemical requirements lack support?

Use `analyze_molecule`, `disconnect_target`, saved step inspections and
`assess_route_step` or `assess_route_proposal` as useful. The agent selects realizations,
subsequent targets and stopping decisions under the catalogue's execution policies.
Choose an initial investigation budget suited to the question; broaden it for a
decision-changing gap. Reuse explicit source-supported steps and unchanged results.
Keep branch choices, alternatives and stopping reasons in recorded notes; avoid cycles.

When precedent discovery is the gap, propose a key fragment for that chemical
question, search it, inspect the actual reactions, and choose the next query from
the result. Use `w.task_guide('retrosynthesis_fragments')` for the persistent console
and explicit query-edit workflow. Automatic fragment selection is optional; a
target-first automatic call is not a prerequisite for agent-chosen searches.

For an unfocused `disconnect_target` call, `top_k` counts strategies. Inspect
the displayed precursor pair's template references separately from the largest
reference count among its strategy's variants. Verify materially different cuts
on the target graph. Two strategies can still act at the same site. The search
diagnostics show which specificity levels ran and where the budgets excluded
candidates.

Use `assess_retro_validity` when choosing which concrete realization to pursue.
Select a saved `disconnect_target` realization with `source_ref` and `realization_id`,
or supply a precursor/target proposal. Its evidence grades distinguish whole-reaction
precedents from detailed local matches (condition L0), close analogues (L1), broad
cores (L2), and operator-only support. These are separate from retro-template levels.
Inspect `structural_status`, `cautions`, `unresolved_checks` and `suggested_action`;
evidence ranks 4..0 are ordinal support, never success probabilities. Contradictions
justify rejecting or revising that realization; sparse or unavailable evidence calls
for investigation, not a claim of impossibility. Alternate precursors need their own
assessment. The tool is advisory and does not change search ranking or route admission.
Inspect source reactions before claiming transfer: use `inspect_step_precedents` for
saved operator support and `inspect_condition_precedents` for retrieved corpus IDs.
For a consequential competition question, run the existing bounded
`assess_route_step_forward` on an eligible saved route step and join its artifact via
`forward_ref`. Timeout, missing-library and inconclusive results remain unresolved.
Agreement between forward and precedent checks may share data; do not count it as
independent experimental confirmation.

Use `disconnect_composite` when a common coupled sequence could avoid an unhelpful
intermediate expansion, such as alcohol activation/substitution or nitration/reduction.
It requires separately pinned `composite_library` and `composite_catalog` artifacts.
Each result is one logical action containing two predicted physical steps; count both
steps in route cost and expand `physical_steps` or `route_tree` in the final route.
Inspect target-specific `dependency`, precedents and compatibility warnings on both
steps. `dependency_reviews` retains conflicts and unresolved lineage; catalogue support
does not override these observations. Conditions, supply and one-pot compatibility
remain unassessed. The agent still selects branches and stopping decisions; this
operation performs a bounded pair expansion, not autonomous multistep planning.

For a decision-changing bond-construction question, `disconnect_target` accepts
`required_disconnection_bond=[atom_a, atom_b]` with `focus_target_smiles` from a
saved `inspect_reactive_sites` or `compare_molecules` canonical molecule. IDs are
zero-based in that canonical SMILES, not in the input string or atom-map labels.
Inspect the atom inventory before selecting a bond. The bond must be absent in
the proposed precursors and verified as formed in the forward transformation;
ring closure is allowed, but bond-order changes alone do not qualify. Focus is
checked before validation-budget selection and again against final observations.
Inspect `bond_focus`, candidate `bond_focus_check`, and `search_diagnostics` for
scope, rejection counts and budget exclusions. An empty focused search must not
be presented as impossibility or silently broadened. Broaden explicitly only
when another question could change the plan. Template retrieval is unchanged;
the ladder keeps per-level budgets and may try more levels when focus is narrow.

Use `assess_starting_material` when deciding whether to expand a route leaf.
Exact local and approved common commercial matches permit a stop. Set
`allow_common_commercial=False` to require local evidence with purchasing disabled. Enable
`allow_supplier_purchase` for a purchasing plan and mark each supplier endpoint
as requiring confirmation. Use literature matches to investigate a preparation
and keep those branches open. Pass the user's `unavailable_starting_materials`
to override stopping decisions. Cite the call reference and retain the stop
reason and source coverage in the route answer.

Read supporting advice only when relevant:

- `w.task_guide('retrosynthesis_fragments')`: construction precedents for a chosen core.
- `w.task_guide('retrosynthesis_revision')`: change an explicit route branch or constraints.
- `w.task_guide('retrosynthesis_forward')`: challenge a consequential product-competition question.

## Evidence distinctions

Keep exact reported routes, analogue transfers and proposed steps distinct. Compare
actual source structures, forms and stereochemistry. Templates, similarity and structural
admission do not establish experimental feasibility. A fragment construction witness
may support only part of a core. Cite inspected records for the actual chosen steps;
the shared answer contract owns their required evidence links.

Distinguish uninspected steps from bounded searches with no supporting reactions.
Missing atom contributors, ambiguous correspondence, condition gaps and material
availability remain limitations. Unsupported reconstruction can reflect library coverage.
Never invent donors or mappings to pass a check. Literature-only support retains its
captured citations; optional computation need not accompany an inspected source route.

## Stopping criteria

Stop with a supported route or a clearly bounded partial proposal. Identify unresolved
steps and leaves, availability assumptions, condition gaps and the next useful check.
Further expansion is useful when it can change the user's decision. Shared answer
and presentation instructions own publication requirements and formatting.
