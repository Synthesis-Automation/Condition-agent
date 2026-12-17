# Experiment B · Search for multistep routes to analogues

A chemist planning a synthesis may know several ways to form a bond. An
example sequence can help decide when to make the heterocycle, which
intermediate to carry through a coupling and where two branches can meet.
This development tool retrieves such sequences from local source records.
The agent still chooses the disconnections and evaluates the transfer.

## Try it locally

Run from the repository root with RDKit and the active processed release.
Choose a fresh output directory under `results/ai_native`. The build reads
the route catalog once for hashing and again for indexing. It saves a
separate SQLite index and leaves the release unchanged.

```powershell
python -m examples.ai_native.prepare_route_search results/ai_native/route_search --workers 4
```

With a compatible existing index, use this command instead.

```powershell
python -m examples.ai_native.prepare_route_search results/ai_native/route_search --index results/ai_native/route_b_index_20261217/routes.sqlite
```

Both commands create a scientific workspace with just the route index,
route catalog and evidence catalog pinned. Both catalog digests must match
the active release. The generated `artifacts.json` selects the full processed
release plus the new index for optional use with `--chat-artifacts`. If you
already use a custom configuration, add only the `route_similarity_index`
entry and start a fresh workspace. Keep your other artifact selections.

```python
from chem_coworker.scientific_workspace import ScientificWorkspace

w = ScientificWorkspace("results/ai_native/route_search/workspace")
event = w.run("find_similar_routes", {"target_smiles": "COc1ccc2[nH]cc(CCN)c2c1"})
call = w.store.read_artifact(event.artifact_ref)
if "error" in call:
    raise RuntimeError(call["error"])
for route in call["result"]["routes"]:
    print(route["citation"], route["similarity"], route["weak_similarity"])
    for step in route["steps"]:
        print(step["step"], step["depends_on"], step["reaction_smiles"],
              step["conditions"], step["yield_pct"], step["observation_id"])
```

The workspace accepts an optional `limit` of 1–5, default 3. The pilot exposes
only `find_similar_routes(target_smiles)` through a read-only stdio MCP server.
A focused intermediate can be a better query if whole-target hits match
only a common side chain. Compare the actual substrates and order of events,
check the reference and report any differences in substitution, stereochemistry,
competing sites and starting-material access.

## What qualifies

- Build from observed trees with at least two reactions. The builder checks
  typed tree topology and rechecks historical source records under the
  current route curation policy. It records counts and exclusions.
- Search all indexed product fingerprints by Tanimoto similarity using
  chirality-aware binary Morgan fingerprints with radius 2 and 2048 bits.
  Ties favor a matching nonempty Murcko scaffold, then route ID.
  The index must match the pinned route catalog, RDKit version and policy.
- Inspect at most 30 candidates. Exclude the query connectivity anywhere
  in each returned tree, ignoring stereochemistry for this exclusion.
  This applies to the actual query. Searching an intermediate does not
  automatically hide the original target. Exact hits may also occur online.
- Recheck each reaction's membership, observation ID, graph and source
  disposition. Exclude the full sequence if a required join is ambiguous
  or contradictory. Source conditions and yields can be missing. Admission
  cautions remain visible. A verified graph alone cannot establish that the
  procedure works on a new substrate.
- Return complete source trees within the per-route size budget of 12,000 bytes.
  Collapse repeated step sets. Prefer different citations and products within
  each similarity tier. Scores below 0.40 carry a weak-match warning. This
  cutoff is a display and ordering heuristic, with no calibrated probability.
  A short or empty list only describes the bounded search.

Step numbers follow dependency order. A catalog can infer connections
between observations. Branches may be independent, and closely related
patents may repeat one experiment. Verify the document before claiming a
continuous reported synthesis or assigning yield to a proposed transfer.

## Repeat the comparison

This costs 30 live agent turns for ten targets and requires a configured
Codex CLI with web search and the Python MCP SDK. Use a fresh run name.
The first command freezes the authored panel, prompt, source rules, runtime
settings and pair order before any turn. The second uses that design.
Rerunning an assigned phase is refused. No successful outcome replaces a
timeout. The example uses the index path from the build command above.

```powershell
python -m examples.ai_native.route_agent_comparison repeat route_test --timeout 300 --workers 4 --model gpt-6.3-astra
python -m examples.ai_native.route_agent_comparison paired route_test --timeout 300 --workers 4 --model gpt-6.3-astra --index results/ai_native/route_search/routes.sqlite
$run = "results/ai_native/route_test"
python -m examples.ai_native.route_diagnostics $run
python -m examples.ai_native.route_review issue $run
python -m examples.ai_native.route_review package $run
python -m examples.ai_native.route_review score $run
```

The baseline and repeat use the agent, Python/RDKit and live web. Each
assisted turn also has optional route search. Threads and working directories
are fresh. Shell access outside the directory is partly restricted by
instruction. Model and reasoning settings are requests to the runtime.
The separate repeat measures ordinary run-to-run variation and can be
affected by different machine load or search conditions.

Each target gets a preferred route and up to two alternatives per submission.
Aim for 4–8 physical steps across all branches, accepting shorter plans.
External reactants are limited to 12 heavy atoms and one RDKit ring each.
Actual stock and missing atom sources still need review. The diagnostics
check the written graphs, endpoints, order, connectivity and size limits.
They also record source returns and patent identifier overlap. None of these
measurements proves feasibility, a new strategy or causal influence.

## Independent review

Share only `review_packet.zip` with a reviewer. Keep `review_key.json`,
diagnostics and trial logs private. Open `review.html` offline to compare
X, Y and Z. Sides are randomized for each target. Compare the route tabs,
original explanations and referenced examples. Export the assessment CSV
before closing the page. A copy of `form.csv` also works. Resolve all
unknowns through adjudication before interpreting a score.

```powershell
python -m examples.ai_native.route_review score $run --form "$run/adjudicated.csv"
```

The primary outcome is whether a chemist would try the preferred complete
route with verified pivotal evidence and no critical misattribution.
The paired gain counts assisted-only successes minus baseline-only successes
per 100 assigned targets, including missed deadlines. The second endpoint
counts credible strategies unique to each submission relative to the other
two. Within a target, use the same letter for the same key disconnections
and construction order. Changing a catalyst, leaving group or protecting
group alone earns no new letter. Compare assisted exclusives with both
control exclusives. A single baseline can understate variation.

This authored panel is for development. It cannot establish generalization
to unseen patents, laboratory success or readiness for release.

## Initial development run on 17 December 2026

The [local report](../../results/ai_native/route_b_live_20261217/REPORT.md)
records the live trial with release `05fd3b97e436c3ba79147e26`.
The [offline review](../../results/ai_native/route_b_live_20261217/review/review.html)
contains 30 submissions and 61 plans. The
[prepared workspace](../../results/ai_native/route_b_search_20261217/workspace/)
and [local configuration](../../results/ai_native/route_b_search_20261217/artifacts.json)
use the [317,159-route index](../../results/ai_native/route_b_index_20261217/build.json).
These generated files stay local.

All 30 submissions arrived on time. Every plan passed the written graph
checks. The two controls chose the same preferred strategy on nine targets.
The assisted plan and the primary control agreed on five. These are exploratory
AI groupings of masked answers. The number of strategies unique to the assisted
arm fell from eight to five when two borderline cases were grouped more broadly.
The repeat control fell from six to five. Independent quality review is pending.

The agent used search on nine targets. All 17 calls returned examples, and
eight answers cited a retrieved patent. An audit of 122 distinct source
observations found no recorded yields or experimental procedures. Other
local observations with identical reactant and product graphs had yields
for two steps, both without a matching patent ID. No yields were transferred.
The most useful next comparison is adding a verified patent example for a
pivotal step and measuring whether it changes the chemist's first choice.
