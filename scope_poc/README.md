# Reaction scope pilot

For the follow-up on new targets and saved retrosynthesis proposals, see
[Review precursor evidence](REVIEW.md) and the [interactive examples](../results/ai_native/scope_review_20261230/index.html).

[Results](RESULTS.md) · [Initial plan](PLAN.md) · [Local interactive viewer](../results/ai_native/scope_study_20261229/index.html)

This is a standalone development experiment. It reads the existing reaction core and condition series, then adds a layer of matched experimental evidence. It does not modify catalog data, generate a production library, or change the search order. All generated observations and reports stay in a local scientific workspace.

## Inspect a swap

Run these commands from the repository root in PowerShell.

```powershell
$run = 'results/ai_native/scope_study_20261229'
Start-Process "$run/index.html"
python -m scope_poc.query $run CCBr BrCc1ccccc1 --partner 'O=c1ccc2ccc(O)cc2o1'
python -m scope_poc.query $run 'CSc1ccc(Br)cn1' 'CSc1ncc(Br)cn1'
python -m scope_poc.query $run Clc1cccnc1 Brc1cccnc1
```

The Python equivalent returns one row per supported comparison.

```python
from pathlib import Path
from scope_poc.query import assess, lookup

root = Path("results/ai_native/scope_study_20261229")
rows = lookup(root, "CCBr", "BrCc1ccccc1")
result = assess(rows)
for row in rows:
    print(row["fixed"], row["before"]["y"], row["after"]["y"], row["evidence"])
```

The atom marked with map number 1 is the reacting site in each separate drawing. It is an index marker, not a supplied atom correspondence. A query canonicalizes the input and searches both the replayed series and the curated screen for co-tested structures. Check the returned sites, recipe and reference before using the comparison. A reversal requires opposite differences of at least 20 percentage points at fixed recipe or fixed partner, with the same two marked substrates. Indices in the reversal lists are zero-based. Other joint changes stay separate. An empty lookup means unknown in this subset. Neither a positive yield nor a small difference guarantees a useful reaction.

## Reproduce the study

Tested with Python 3.12.7, RDKit 2026.03.4, NumPy 1.26.4, scikit-learn 1.7.2, orjson 3.11.3 and zstandard 0.25.0. Use the existing repository environment and local data. The reader targets the compressed v2 catalog layout in the pinned release. Use a fresh workspace for each census. It creates a new SQLite table and intentionally fails if the destination already contains that table.

```powershell
$db = 'datasets/processed_datasets/releases/05fd3b97e436c3ba79147e26/indexes/catalogs.sqlite'
$run = 'results/ai_native/scope_' + (Get-Date -Format 'yyyyMMdd_HHmmss')
python -m chem_coworker.scientific_workspace init $run --objective 'Check reaction scope and outcome transfer' --artifacts examples/ai_native/artifacts.local.example.json
python -m scope_poc.census $db $run
python -m scope_poc.series $db $run
python -m scope_poc.replay $run
python -m scope_poc.screens $run
python -m scope_poc.edits $run
python -m scope_poc.publications $run
python -m scope_poc.benchmark $run
python -m scope_poc.transfer $run
python -m scope_poc.combinations $run
python -m scope_poc.features $run
python -m scope_poc.viewer $db $run
pytest -q tests/scope_poc
```

The three catalog projection parts are consumed together. Once `exact.json` and `cells.json` exist, the remaining analyses can be repeated independently, except that `publications` needs `pairs.json` from `edits` and the viewer needs the completed summaries. The viewer contains four curated comparisons and is specific to these data. RDKit can issue kekulization warnings when checking hypothetical one-atom changes. Candidates failing sanitization are discarded. No generated candidate is counted without finding its other endpoint in the measured or reported series.

## Evidence contracts

* **Catalog** — `census.json` counts successive filters by source. The series ID incorporates reference, recipe core, chemistry, stage and step classes, temperature and time when recorded. Group again by full resolved recipe. Validate component and atom positions, require one join between different precursors and match both retained atoms to the recorded product bond. `inventory.json` is the preliminary result. `replay.json` and `exact.json` use the stronger independent check. Remove one listed leaving bond or H per site and join the retained fragments. Require one exact canonical isomeric product. Ambiguous reconstructions, chiral reacting centers and unsupported edit types do not qualify. Upstream quality flags remain in the output.
* **Series** — Within each group, hold one whole molecule and its anchored atom fixed. Group by edit tokens and the ordered atom states on each side before and after the edit. Treat the other substrate as variable. Exclude ambiguous sites on the same variable structure. A series is directional. One molecule pair can participate in both directions. Each reference ID represents a source record, without independent bibliographic deduplication.
* **Screens** — `knowledge_base/BH_HTE_Curated_Dataset_v20260219_cleaned.csv` is a separate local source. `screens.json` records its hash, admission counts, crossed designs and extreme examples. `cells.json` contains all accepted readings and CSV row numbers. Enumerate possible aryl halide and N–H sites and require unique reconstruction of the stated target, even on a zero row. The listed catalyst, base and solvent names and structures must match within source. These are source-local identities. Amounts, exposure, full protocols, analytical method and side products are not inferred. Median repeated readings are retained along with the originals. A spread ≥20 points is a conflict. Do not count squares as independent observations.
* **Narrow comparisons** — `pairs.json` records direct one-atom changes, including aromatic CH to N, terminal group addition to an H position and halogen exchange. Graph distance is measured from the marked site to the modified atom or the attachment point for terminal additions. `edits.json` aggregates within source, side, edit tokens and change. `effects.json` indexes the same pair list. Each reference gets one median vote when estimating the effect in another paper. The unchanged partner must have the same element, hydrogen count, charge, aromaticity and hybridization at the center, but be a different molecule.
* **Prediction** — The two Merck panels keep fixed partners with at least 100 analogues. They overlap at the intersection and must not be added as independent samples. Five grouped folds hold out the variable molecule or its Murcko scaffold throughout one panel. All acyclic molecules share a group. Neighbours use radius-2, 2,048-bit Morgan Tanimoto similarity with ties. Forests have 100 trees and minimum leaf size four. Partner means come solely from training. Shared effects omit partner identity after centering. Conditional and fingerprint models include it. `benchmark.json` reports absolute error, errors ≥20 points, pair ranking with half-credit for ties and 1,000 paired resamples of held-out groups. Intervals describe these predictions conditional on the fitted folds. Predictions and CSV row numbers are in the four panel files.
* **Transfer** — `transfer.json` uses a separate shared model of per-substrate mean deviations on Merck, excluding both precursor molecules from the external evaluation if either was present in Merck. Compare two substrates only at fixed partner and listed recipe within source. Average first within a structural swap and then across swaps. The immediate support check requires five training sites with matching H count, aromaticity and neighbouring element counts on each variable substrate. It does not require the other partner to be in domain.
* **Exploratory analyses** — `features.json` retains per-partner numerators and denominators across a two-way scaffold split. `external.json` checks the adjacent-carbon feature on bromides. `masked.json` and `combinations.json` test interpolation among previously observed partners. Hiding a combination removes all its readings at the listed recipe. The local matching variant compares the other molecule's immediate environment on each axis. These analyses and the cross-source and publication tests were follow-ups. No release gate or untouched test was consumed.

The original workspace includes `receipt.json`, data hashes, source files, test logs and a browser smoke test. Keep generated data local. The scientific question still requires independent chemistry review.
