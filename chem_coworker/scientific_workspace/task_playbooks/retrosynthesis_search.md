# Retrosynthesis search and evidence reference v1

Read only the section relevant to the current decision. Check operation
readiness and the recorded catalogue before choosing calls. A missing index,
a timeout and a complete search with no hits have different meanings.

## Structure and draft inputs

Use the molecular audit, focused graph inspection and custom RDKit checks
where useful. A motif can be missing from the dictionary. Preserve input and
canonical atom projections, chemical form, definition versions and RDKit version.
Record recurring gaps without changing definitions during a fixed investigation.

Reuse saved calls only for unchanged inputs and baseline identity (including schema,
definitions and chemistry-engine version). Do not copy atom-indexed results from
another serialization without the saved atom projection.

For a written route, try `w.run_summary("check_route_consistency", {"reactions": steps, "target_smiles": target})`.
Use an ordered list of forward reaction SMILES, including upstream branches.
Inspect `result.findings` in the saved artifact using each preview's `finding_index`.
Check whether the step explains the flagged structural change. When correcting an
intermediate, update every occurrence and check the whole revised route again.
Keep experimental support and unresolved selectivity separate from these checks.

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

For a focused mapped search, specify the step product as `target_smiles` and
`required_formed_bond=[i,j]` in zero-based product query atom order. Keep the
site and critical attached group in one SMILES query. Check `bond_evidence`
for `formed` and inspect the source for selectivity. For partial discovery or
`incomplete_search`, try an explicit `search_fragment_precedents` call with
the hit's `discovery.query`, `query_format`, `topology` and target. Narrow by
preserving the required substituent and position. Review the new hit without
altering the earlier partial status.

## Find a different construction or preparation

With a pinned fragment index and matching route-step index, route catalog and
evidence catalog, choose a construction search. The exact intermediate search
needs only those last three resources. Whole-route similarity instead needs
`route_similarity_index` and the two catalogs. Select the call that addresses
the current question.

```python
w.run_summary("find_similar_routes", {"target_smiles": target})
w.run_summary("find_alternative_constructions", {"target_smiles": target, "core_smiles": core, "known_constructions": groups})
w.run_summary("find_alternative_branches", {"target_smiles": target, "core_smiles": core, "routes": drafts})
w.run_summary("find_analogue_constructions", {"target_smiles": target, "routes": drafts})
w.run_summary("find_intermediate_alternatives", {"target_smiles": target, "routes": drafts})
```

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

## Follow an experimental sequence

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

## Review exact experiments and analogues

For an exact reaction, optionally try
`w.run_summary("lookup_reported_experiments", {"reaction_smiles": step})`
with a pinned `evidence_catalog`. A legacy v2 catalog also needs `fragment_index`.
Check `scope`, `lookup_complete`, `query_warnings` and individual record warnings.
Open the saved `record_path` or `procedure_path` and verify the source experiment
at `source_url` when available. Distinguish zero and trace from unreported assays.
An exact graph can describe an unsuccessful attempt. Missing records are neutral.

Inspect `source_transfer_blocked`, target outcomes, assay bases and missing
fields in the saved records, even with strong analogue support. A warning or
blocked source merits inspection before relying on it. If assay or stereo
transfer is unresolved, report that gap explicitly.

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

When an inspected substrate series varies a handle needed downstream, include
the handle at its required site and the complete attached ring in `core_smiles`
for the relevant intermediate. Follow it through the next operation. Preserve a
reported racemate's relative configuration through resolution. Use explicit
enhanced stereo for a known trans or cis pair in tools supporting it. Preserve
that information separately when a tool accepts plain reaction SMILES only.

Read `transfer_review` before borrowing conditions. Check the actual donor
and reaction center even with a matching product. A change from boron to tin,
for instance, needs its own assessment. For a proposed recipe check
`compatibility.coverage` and missing operating fields. `no_known_conflict`
only covers evaluated rules. Reconcile chemical form, formula and source
quantities before adapting a protocol.

To keep step-specific sources across revisions, try `collect_route_evidence`
with the target and one to five drafts. In each draft's `evidence` supply
`step`, `reaction_smiles`, `url` and `locator`. Save leads even when the
subsequent web review concentrates on another step. Add `observed`,
`assessment` and `scope` after inspecting the source. Link repeated reports
with the same `experiment_id` only after checking quantities, procedure and
outcome. Use `previous_ref` for the earlier collection and `lookup_refs` for
saved direct searches. Review adverse, blocked, detached and unmatched
records. Different drafts can share pointers without sharing conditions.

After reading the source, optionally repeat `compare_route_constructions` with
an `evidence` list in the relevant draft. Each entry gives `step` (one-based), that exact
`reaction_smiles`, `product_bonds` (zero-based RDKit pairs in canonical step
product order), `url`, `locator`, `observed` and `assessment` (`support`, `adverse`
or `uncertain`). Read `promoted_route_ids` as advisory support based on the
submitted reviews. Retain alternatives with missing evidence. Recheck revised
steps. Use `compare_route_proposals` to obtain the assessed `comparison_ref`.

## Investigate a disconnection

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

For an unfocused `disconnect_target` call, `top_k` counts strategies. Inspect
the displayed precursor pair's template references separately from the largest
reference count among its strategy's variants. Verify materially different cuts
on the target graph. Two strategies can still act at the same site. The search
diagnostics show which specificity levels ran and where the budgets excluded
candidates.

If `retrochimera_config` is pinned, `predict_retrochimera` can offer additional
single-step ideas. Check the selected reaction with `assess_retro_validity`.
Keep model probabilities separate from template scores. Agreement between
predictors supplies no independent experimental evidence.

For a decision-changing bond-construction question, `disconnect_target` accepts
`required_disconnection_bond=[atom_a, atom_b]` with `focus_target_smiles` from a
saved `inspect_reactive_sites` or `compare_molecules` canonical molecule. IDs are
zero-based in that canonical SMILES. Avoid input-string or atom-map indices.
Inspect the atom inventory before selecting a bond. The bond must be absent in
the proposed precursors and verified as formed in the forward transformation.
Ring closure is allowed, but bond-order changes alone do not qualify. Focus is
checked before validation-budget selection and again against final observations.
Inspect `bond_focus`, candidate `bond_focus_check`, and `search_diagnostics` for
scope, rejection counts and budget exclusions. A focused miss leaves the
chemistry open. Broaden explicitly only when another question could change
the plan. Each retrieval level has a budget and a narrow focus can lead to
searches across more levels.

Use `disconnect_composite` when a common coupled sequence could avoid an unhelpful
intermediate expansion, such as alcohol activation/substitution or nitration/reduction.
It requires separately pinned `composite_library` and `composite_catalog` artifacts.
Each result is one logical action containing two predicted physical steps. Count both
steps in route cost and expand `physical_steps` or `route_tree` in the final route.
Inspect target-specific `dependency`, precedents and compatibility warnings on both
steps. Preserve conflicts and unresolved lineage from `dependency_reviews` even
when the catalog shows support. Conditions, supply and one-pot compatibility
remain unassessed. The agent chooses each branch and decides when to stop.

## Assess the actual precursor choice

Use `assess_retro_validity` when choosing which concrete realization to pursue.
Select a saved `disconnect_target` realization with `source_ref` and `realization_id`,
including `strategy_id` and `precursor_smiles` for repeated IDs, or supply a
precursor/target proposal. Its evidence grades distinguish whole-reaction
precedents from detailed local matches (condition L0), close analogues (L1), broad
cores (L2), and operator-only support. These are separate from retro-template levels.
Inspect `structural_status`, `cautions`, `unresolved_checks` and `suggested_action`.
Evidence ranks 4..0 show ordinal support only. Contradictions may justify
rejecting or revising that realization. Sparse or unavailable evidence leaves
feasibility open. Alternate precursors need their own
assessment. The tool is advisory and does not change search ranking or route admission.
Before claiming transfer, use `inspect_step_precedents` for
saved operator support and `inspect_condition_precedents` for retrieved corpus IDs.
For a consequential competition question, consider the bounded
`assess_route_step_forward` on an eligible saved route step and join its artifact via
`forward_ref`. Timeout, missing-library and inconclusive results remain unresolved.
Forward and precedent checks can share data. Avoid counting agreement as
independent experimental confirmation.

Compare candidate precursors using the saved strategic-complexity trace as well
as structural support. A negative graph_complexity_reduction_fraction and extra
precursor atoms flag possible preparation burden. Neither proves infeasibility.
Do not select a more elaborate precursor solely because its template has more
references. Protection/deprotection and functional-group interconversions can be
useful despite little scaffold simplification. Consider protected and unprotected
partners when multiple reactive sites make selectivity consequential. Check
compatibility and extra operations before adding protection.

## Compare starting materials and assessed alternatives

Use `assess_starting_material` when deciding whether to expand a route leaf.
Exact local and approved common commercial matches permit a stop. Set
`allow_common_commercial=False` to require local evidence with purchasing disabled. Enable
`allow_supplier_purchase` for a purchasing plan and mark each supplier endpoint
as requiring confirmation. Use literature matches to investigate a preparation
and keep those branches open. Pass the user's `unavailable_starting_materials`
to override stopping decisions. Cite the call reference and retain the stop
reason and source coverage in the route answer.

Use `inspect_route_inputs` with the saved route assessment or revision and
`leaf_queries=[{'smiles': leaf, 'terms': [source_name]}]` for explicit searches
in captured sources. Inspect the passages supporting a name or label. Confirm
structure, form and stereochemistry. A supplier listing leaves supply unverified.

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

Read each `step_review` for the scope of the compatibility screen, the closest
precedent, differences on the reacting partners, and any source yield. A supplied
recipe has its own compatibility assessment. When both corpus indexes are pinned,
route assessment runs the precedent check automatically for structurally eligible
steps. Use `assess_step_plausibility` for more source observations or a different
search limit. Use the weakest-step basis and the explicit gaps to explain which
uncertainty could change the route choice.
