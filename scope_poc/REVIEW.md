# Reviewing the scope of a proposed reaction

30 December 2026 · [Open the offline review](../results/ai_native/scope_review_20261230/index.html) · [Evaluation](REVIEW_RESULTS.md) · [Benchmark plan](REVIEW_PLAN.md) · [Earlier scope study](RESULTS.md)

**Use the evidence to inspect candidates. Keep the current search order.** The offline viewer preserves the original strategies, their alternate precursor sets and the strategies displaced during construction diversity selection. Filter to direct records to find supported alternatives that would otherwise be easy to overlook.

## Try it locally

Run from the repository root in the project Python environment. The snapshot, source observations and generated HTML remain local.

```powershell
$run = 'results/ai_native/scope_review_20261230'
$idx = "$run/scope_review.sqlite"
$db = 'datasets/processed_datasets/releases/05fd3b97e436c3ba79147e26/indexes/catalogs.sqlite'
Start-Process "$run/index.html"
```

For a single step, give the reaction in the forward direction. Use `--catalog` to resolve source recipe names and citations from the same release. The report works without it, keeping IDs. Use `--json` to print the full result.

```powershell
$rxn = 'CCBr.O=c1ccc2ccc(O)cc2o1>>CCOc1ccc2ccc(=O)oc2c1'
python -m scope_poc.review $idx --catalog $db --html "$run/step.html" --output "$run/step.json" step $rxn
```

To restrict all evidence to a listed recipe, copy the exact source recipe ID. A recipe ID represents what the source recorded. Experimental details can be missing.

```powershell
$recipe = (Get-Content "$run/step.json" -Raw | ConvertFrom-Json).scope.exact.observations[0].recipe
python -m scope_poc.review $idx --recipe $recipe step $rxn
```

Review a completed `disconnect_target` call by its artifact reference. The following example opens the saved amide search. Look for **Displaced 4.1** to see the directly tested acid and amine.

```powershell
$ref = (Get-Content "$run/refs.json" -Raw | ConvertFrom-Json)[2]
python -m scope_poc.review $idx --catalog $db --html "$run/amide.html" saved $run $ref
```

For a new target, use an active scientific workspace with the retro library configured. This records the usual bounded search in that workspace and then reads the result. It does not publish an answer. Reports are saved only to the paths supplied.

```powershell
$work = 'results/ai_native/my_scope_search'
python -m chem_coworker.scientific_workspace init $work --objective 'Compare substrate scope' --artifacts examples/ai_native/artifacts.local.example.json
python -m scope_poc.review $idx --catalog $db --output "$work/review.json" --html "$work/review.html" suggest $work 'Cc1ccc(Nc2cccnc2)cc1' --top-k 5
```

For agent-led review, retain the source reference and the exact `proposal` on each candidate. The existing proposal assessor revalidates the saved mapping and chemistry before use. A scope report is a development aid. It does not replace the required scientific inspections.

```python
from pathlib import Path
from chem_coworker.scientific_workspace import ScientificWorkspace
from scope_poc.review import ScopeReview, review_saved

w = ScientificWorkspace("results/ai_native/my_scope_search")
search = w.run("disconnect_target", {
    "target_smiles": "Cc1ccc(Nc2cccnc2)cc1", "top_k": 5, "diverse_constructions": True,
})
with ScopeReview(Path("results/ai_native/scope_review_20261230/scope_review.sqlite")) as db:
    report = review_saved(db, w, search.artifact_ref)
print(report["direct_evidence"])
for candidate in report["candidates"]:
    evidence = candidate["scope"]
    print(candidate["proposal"], evidence["tier"], evidence["cautions"])
```

## Four evidence layers

1. **Reaction core.** Validate supplied maps against the proposed molecular graphs, including stereo, charge, material form, duplicates and atom origins. Use the existing taxonomy and the pilot's independent bond-edit replay. Require one verified join of two inputs for analogue transfer. When a proposal covers other chemistry, a separate exact observation may still be retrieved. Reject mapping conflicts as support. A proposed map remains a hypothesis.
2. **Local environment.** Require the same edit tokens and one whole molecule anchored at the same atom. Compare the other atom's element, charge, H count, hybridization, ring and neighbours, with alkyl activation and aromatic positions where available. Different sites, activation, stereo-only and isotope-only changes cannot count as new comparable structures. Fingerprint similarity picks examples to display after compatibility checks. Site markers in drawings are local labels. The stored aryl bromide association applies only to the matching C–N context and never changes rank.
3. **Partner and recipe.** Report both substitution directions, paired higher and lower examples at fixed partner and listed protocol, and comparisons to exact controls. Repeated support requires at least two distinct variable structures. A shared protocol includes source, reference, series, recorded recipe and measurement type. Even if both sides have support in that protocol, the proposed combination may be untested. Other reacting sites on identical inputs are reported separately when the recorded edit tokens match. These can indicate a selectivity question or a record ambiguity. They do not establish co-products or ratios.
4. **Measurements.** Each exact group retains the values, source IDs, protocol, provenance and quality. Positive yields below 20% stay visible as low. Zero and missing remain distinct. A zero/nonzero disagreement, yield readings on opposite sides of the cutoff, or a yield spread of at least 20 points flags conflicting repeats. UV area is displayed separately and cannot alone promote an option. A zero is specific to the source measurement. The sources cannot reliably distinguish assay failure, no conversion and competing transformation.

The JSON includes an experimental position within each search pool. It is separate from strategy rank. The renderer and console retain the original order. Unresolved slots, compatibility cautions and competing-site warnings are protected. Selectivity warnings and mappings are available in live records. The older frozen panel does not contain every live warning. A missing scope match is unknown in this snapshot. Earlier template references, the full release catalog and the web can contain further evidence.

## Rebuild and reproduce

Use the [previous scope run](README.md) with its local receipt. The builder checks source and artifact hashes before opening a new destination. Original catalog join rows and screened targets are indexed separately. The v2 reader also checks HiTEA structure fields and records exclusions. The local receipt in this run lists input and output identities.

```powershell
$prior = 'results/ai_native/scope_study_20261229'
$base = 'results/ai_native/retro_poc_single_20261228/main'
$previous = 'results/ai_native/retro_scope_20261228'
$out = 'results/ai_native/scope_check_' + (Get-Date -Format 'yyyyMMdd_HHmmss')
python -m chem_coworker.scientific_workspace init $out --objective 'Repeat scope review' --artifacts examples/ai_native/artifacts.local.example.json
python -m scope_poc.index $prior "$out/scope_review.sqlite"
python -m scope_poc.prepare_review "$previous/baseline/ranking.json" $out
python -m scope_poc.review_benchmark $base $previous $out
python -m scope_poc.alternative_test "$prior/cells.json" $out
pytest -q tests/scope_poc
```

Use `python -m scope_poc.review_page <destination.html> <review1.json> <review2.json>` to combine reports. The original workspace also contains the local scripts for the three saved calls, UV audit, demonstrations and browser checks. All analyses are development checks. Production ranking, template generation, condition resolution and published answers are unchanged.
