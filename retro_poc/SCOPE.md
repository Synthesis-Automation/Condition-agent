# Compact retrosynthesis templates and scope of supporting evidence

[Study plan](SCOPE_PLAN.md) · [Results](SCOPE_RESULTS.md) · [Offline viewer](../results/ai_native/retro_scope_20261228/index.html)

This development experiment reuses the v3 compiler, search, validation and
ranking. Production search, release artifacts and condition recommendation
remain unchanged. The mapped observations and review files stay in the local
scientific workspace. NetworkX 3.5 was used for graph isomorphism.

## Inspect one product

From the repository root in the project Python environment, use the original
training fold with the new evidence groups.

```powershell
$old = "results/ai_native/retro_poc_single_20261228/main"
$run = "results/ai_native/retro_scope_20261228"
python -m retro_poc.scope_review $old $run 'OCc1cccc(OCCCBr)c1'
python -m retro_poc.scope_review $old $run 'OCc1cccc(OCCCBr)c1' --restored
```

Add `--compact` to search the eight-example version or `--restored` to
search the compact queries with the original example collection.
Use `--depth local` to
require a matched neighborhood for the review queue. Other depths are
`topology`, `center` (default) and `positions`. The output preserves rank one,
shows matching cards among ranks two to five, then lists every deferred
candidate. Warnings and unresolved observations need human review.
The separate `experimental_local_top_five` field uses local reordering,
and `experimental_local_rank` identifies that position on every proposal.
`source_only` and `query_only` compare the full site descriptions for each
illustrative source. A source at a broader level may have a consequential
mismatch in one or more atoms. Inspect the compatibility and selectivity
warnings separately.

## What was merged

A query graph has an atom for each query atom on each side, labeled bonds,
and an extra node for each map tying its occurrences together. Labels include
the side and RDKit query predicates. Use exact labeled isomorphism after
bucketing. Preserve the operator, compiler, specificity, transformation
annotation, handle signature and stereo policy. Duplicate mapping on one
side, recursive SMARTS or explicit stereo keep queries separate. This
conservative comparison can miss differently written equivalent predicates.

Prefer the most observed member, breaking ties by template ID. Check every
proposed replacement against every displaced source product. The RDChiral
outcome sets must agree after canonicalization and include the exact recorded
contributors. Reject the entire replacement on the first discrepancy.
Retain all historical links under aliases and deduplicate reaction IDs and
support keys. Keep up to eight representative examples for the search
engine. The search uses the representative query's IDs. This can change
template scheduling, the retained examples, completion priors and scores.
The changes in retrieval and ranking are part of the compact arm.

The release inventory counts query equivalences only. Never substitute that
count for the replay-checked library size. Never publish this experimental
library as a production build.

## How to read the profile

Every source is linked to one verified precursor set and product. Rebuild
missing mappings using the existing correspondence code and check both
sides against the original evidence. Positional features and lost handles
are bound to mapped atoms. A proposed reaction must find a single source
with the same combined features at the requested level.

| Level | Additional requirements |
|---|---|
| Contributor count | Same number of molecules contributing product atoms. This alone does not determine ring topology. |
| Reacting atom states | Same multiset of edit types and endpoint changes in element, formal charge, hybridization, aromaticity and attached H count |
| Local environment | Neighbor elements, bond orders, lost atoms, aromatic neighbors, adjacent multiple bonds including carbonyls, ring membership and alkyl substitution, benzylic character and beta hydrogen presence where applicable |
| Ring positions | Recognized substituent types and positions on a shared six-membered arene, from the existing taxonomy rules |

These levels describe empirical variation for a particular transformation.
A broader match is still useful for finding candidates. An unseen combination
remains extrapolation. Empty positional descriptors can match. The multiset
cannot distinguish every multi-edit arrangement. The context check does not
learn a causal requirement or estimate regioisomer ratios. Charge, tautomer
representation and explicit mapping details can affect matching. The profile
does not model conditions, concentrations or stereoselectivity. Candidate
validation and stereo-sensitive precursor recovery remain separate checks.

Records with an unreported yield can establish a structural observation.
Nonpositive or conflicting measurements cannot supply positive support to
the ordering rule. Blocked rows are excluded. The viewer shows one
representative, preferring records with a positive yield, then reaction ID.
The CLI lists up to three. Its `local_partners` block reports the number of
local examples containing each exact partner and all inputs together.
Frequencies are observations, with distinct source
references and input sets tracked separately. Repeated series can bias them.

## Reproduce the study

Use the original output from [the first pilot](README.md) with its source
shards, assays, predictions and search summary. Use a fresh output directory.
Commands below run sequentially. Searches can resume from complete per-target
predictions when settings match.

```powershell
$old = "results/ai_native/retro_poc_single_20261228/main"
$run = "results/ai_native/my_scope_study"
python -m chem_coworker.scientific_workspace init $run --objective 'Check structural transfer' --artifacts examples/ai_native/artifacts.local.example.json
python -m retro_poc.scope_search $old $run baseline --workers 4
python -m retro_poc.scope_merge $old $run
python -m retro_poc.scope_sources $old $run
python -m retro_poc.scope_rank $old $run build
python -m retro_poc.scope_rank $old $run baseline
python -m retro_poc.scope_search $old $run compact --workers 4
python -m retro_poc.scope_rank $old $run compact
python -m retro_poc.scope_gate $old $run --workers 4
python -m retro_poc.scope_benchmark $old $run
python -m retro_poc.scope_inventory $run
python -m retro_poc.scope_losses $old $run
python -m retro_poc.scope_union $old $run replication --workers 4
python -m retro_poc.scope_union $old $run development --workers 4
python -m retro_poc.scope_followup $old $run
python -m retro_poc.scope_dashboard $old $run
```

The optional `scope_gate` experiment runs in dedicated child processes.
It intercepts graph outcomes only during the experiment. No verification
rule is weakened. It withholds outcomes if the entire matching group is
profiled and there is no corresponding atom-state example. Ambiguous
groups and unknown mappings pass through. The ungated arm is stored
separately. The inventory, loss diagnostic and union commands are also
optional. The diagnostic uses the reported answer to locate the original
template after grading. The union experiment repeats a panel after restoring
the embedded examples of the displaced templates, keeping the compact
representatives and the search limits unchanged. Its command accepts
`development` or `replication`. The follow-up command adds the third library
to the viewer and requires both union runs.

The offline viewer requires `index.html` and its sibling `structures/` folder.
`merge.json`, `aliases.json`, `profiles.json`, `summary.json`, `evaluation.json`
and `gate/results.json` contain the numerical results and lineage. The
subfolders `baseline/` and `compact/` contain the ranked candidates,
mapped queries and cited observations.
