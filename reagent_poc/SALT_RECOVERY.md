# Recovering salt evidence from original patent records

The patent-route adapter emits separate components for the dot-separated
structures in a reaction's agent field. Their order does not identify a salt.
The [workbench](http://127.0.0.1:8017/#coverage) can now show a candidate
for that field without assigning a whole reagent to an isolated fragment.

Open **Coverage → Inferred salt candidates**. Choose **Mixed ion fields**
for more than two ion species or **Binary salt candidates** for one
cation species and one anion species. Expand
**Structure and evidence** under a name. **Compare pair** displays the two
original sets of fields together, including neutral agents and repeated
ions. **Patent route** shows just that example. The local server checks the
library snapshot on each read. **Observation IDs** preserves the full
references for use in Python.

Open **Structures held for review** for the three drawings with a known
identity problem. Each includes the chemistry rationale, references and
original examples. A matching whole field supports the grouping of the
ions but cannot fix a contradictory structure.

## Local results on 26 December 2026

Two extractions from the same snapshots produced identical demand and
ion evidence. The [previous baseline](FREQUENT_IDENTITIES.md) had 1,330,327
charged fragment uses. Of these, 2,666 came from other datasets and remain
outside the patent-route analysis.

| Patent-route result | Initial recovery | After reviewing ten graphs | After mixed-ion review |
|---|---:|---:|---:|
| Retained charged fragment uses | 1,327,661 | 1,327,661 | 1,327,661 |
| Uses with a candidate | 829,436 (62.47%) | 837,923 (63.11%) | 862,613 (64.97%) |
| Uses held for review | 498,225 | 489,738 | 465,048 |
| Distinct binary salt candidates | 242 | 250 | 250 |
| Observations with a candidate | 414,752 | 418,997 | 427,027 |
| Of those, observations with matching whole fields | 28,989 | 29,295 | 30,668 |

| Candidate | Observations | With a matching whole slot |
|---|---:|---:|
| Potassium carbonate | 67,595 | 6,470 |
| Sodium hydroxide | 63,038 | 5,722 |
| Sodium hydride | 41,559 | 5,055 |
| Sodium hydrogen carbonate | 31,260 | 1,598 |

### Curation of the 394 previously unregistered whole-slot matches

The same ten structures occur in more patent records than the two sources
share. The second column counts only records with an intact matching field.
The third includes all eligible patent observations with that graph.

| Structure | Whole-slot matches | Patent observations | Decision |
|---|---:|---:|---|
| Pyridinium chlorochromate (PCC) | 138 | 1,101 | Restore the [complete ionic graph](https://www.ebi.ac.uk/chebi/CHEBI%3A176795). |
| Diisobutylaluminium hydride (DIBAL-H) | 92 | 1,922 | Retain the bonded form and the [exact separated hydride encoding](https://pubchem.ncbi.nlm.nih.gov/compound/21225700). |
| O-linked HATU | 54 | 10,386 | Hold for isomer review. |
| Pyridinium dichromate (PDC) | 33 | 274 | Accept the [ionic structure](https://www.fishersci.com/shop/products/pyridinium-dichromate-98-acros-organics-250g-plastic-bottle/AC200882500) and the existing neutral encoding. |
| O-linked HBTU | 30 | 2,497 | Hold for isomer review. |
| 2-Chloro-1-methylpyridinium iodide (CMPI) | 18 | 218 | Restore the [iodide counterion](https://www.sigmaaldrich.com/US/en/product/aldrich/198005). |
| Calcium chloride | 12 | 328 | Require [two chlorides](https://www.sigmaaldrich.com/US/en/product/sial/902179). Dryness is unknown. |
| Ytterbium(III) triflate | 8 | 349 | Require [three triflates](https://assets.thermofisher.com/chem-specs-pdf/retrievePdf?countryCode=cn&erp_type=CN_E1_LCD&rootSku=43405&sku=434050050#page=1). Hydration is unknown. |
| Piperidinium acetate | 5 | 50 | Add the [complete acetate salt](https://pubchem.ncbi.nlm.nih.gov/compound/3014295). |
| Saturated chlorodimethylimidazolidinium chloride | 4 | 124 | Hold for a bond-order discrepancy. |

The [crystal structures](https://doi.org/10.1007/BF00126274) of HATU and
HBTU support N-linked N-oxides. The [O-linked isomers](https://onlinelibrary.wiley.com/doi/10.1002/1521-3773%2820020201%2941%3A3%3C441%3A%3AAID-ANIE441%3E3.0.CO%3B2-N)
have different connectivity. A name or molecular formula cannot resolve
that conflict. The registry accepts an additional N-linked HATU resonance
drawing and restores the complete N-linked HBTU salt.

The [saturated drawing](https://pubchem.ncbi.nlm.nih.gov/compound/154013821)
has two more hydrogens than the [imidazolinium reagent](https://pubchem.ncbi.nlm.nih.gov/compound/10176306)
named in [the patent](https://patents.google.com/patent/US7122543B2/en).
Registering the latter separately added an eighth candidate in three
other patent observations. The four contradictory examples remain held.

Of the 29,730 linked binary pairs, 29,295 have a corroborated candidate, 347 have
conflicting partitions and 88 have a reviewed structure discrepancy.
The three disputed graphs account for 26,013 held ion uses across all
patent observations. Before the mixed-ion review, another 392,236 held
uses involved more than two ion species.
Source overlap does not measure the accuracy of the remaining hypotheses.

Across all 6,443,954 retained uses, initial corrections raised single-identity
coverage from 4,857,031 to 4,862,909. This review resolved another 2,766
uses of intact identifiers, bringing the total to 4,865,675. Inferred salts
contribute zero to that increase. The same 300-material panel has 25 exact
product links and the catalog still has 401 pending proposals. No stock
check was made.

## Mixed ion fields

The 392,236 mixed ion uses come from 104,747 patent observations.
The audit compared all 1,390 matching pairs against their original fields.
Each observation enters exactly one row.

| Evidence | Observations | Retained ion uses | Outcome |
|---|---:|---:|---|
| One intact field in the matching reaction | 854 | 2,562 | One candidate |
| Two intact fields in the matching reaction | 519 | 2,157 | Two candidates, each linked to its own graph |
| Incomplete fields in the matching reaction | 17 | 59 | Hold all ions |
| Complete graph observed intact elsewhere | 6,657 | 19,971 | One candidate without a matching reaction |
| No supported grouping | 96,700 | 367,487 | Hold all ions |

Splitting a field requires the same patent, reactants, products and complete
agent multiset. All matching records must agree on the grouping. Each
charged field must resolve in full, including every repeated ion. A neutral
fragment in a charged field, an isolated ion, an ambiguous identity or a
conflict blocks the entire assignment. The source fields may refer to
different steps or workup. They establish neither addition order nor
compatibility. Never carry a split over to a different reaction.

Without a matching reaction, the entire charged inventory can qualify as
one candidate only when it matches a unique registry graph also observed
as an intact, resolved USPTO-Condition identifier. Any contradictory
linked grouping for that inventory blocks this inference. Only lithium
aluminum hydride qualified here. Its six ions include four hydrides and
account for three distinct reported identifiers per observation.

The coverage API keeps the binary list in `candidates`. The
`mixed_ions.groups` list contains 30 groupings with inspectable evidence,
including held cases. Uses without a supported grouping appear in
`mixed_ions.held_uses`. The 15 distinct materials in the groupings can
also appear in the binary list. Review the counts separately.

Open **Frequent ungrouped ion lists** to inspect the 20 most common
unmatched lists out of 7,052, ranked by retained fragment uses. These
20 account for 101,819 uses across 25,834 observations. The API exposes
them in `mixed_ions.unmatched_preview`. Each example links only to an
unmatched patent record, even when the same ions appear with known
groupings elsewhere. The preview is part of the 367,487 held uses.

## Reproduce the analysis

```powershell
python -m reagent_poc.demand
python -m reagent_poc.enrich build
python -m reagent_poc.enrich coverage
```

The extraction adds `ion_contexts` to the local JSON artifact. It reads
originals from the existing read-only pilot snapshots. Keep the aggregate
evidence and source IDs local. When only registry identities change, rerun
the build. When a source or the grouping logic changes, rerun extraction
first. Restart the web process after changing definitions. Mixed fields
require fresh extraction for `source_ion_contexts.v2` and a rebuild for
`salt_recovery.v2` and `salt_context.v2`. The catalog fingerprint includes
`source_partitions.v1`. The original reported demand hash is unchanged.

```python
from reagent_poc.enrich import CatalogStore

board = CatalogStore().current()
report = board.coverage()["salt_recovery"]
for salt in report["candidates"][:5]:
    print(salt["name"], salt["observations"], salt["witness_examples"])
```

Pass a full original observation to `board.salt_context(row.raw)` or to
`reagents.salt_context(row.raw)` in Precedent Lab chat. A held result explains
why the assignment was withheld. An absent result means the observation
does not provide this source's separated ions. Direct
`reagent_poc.salts.assess_observation(row.raw)` without the published index
checks that record alone and cannot check for a conflicting parallel source.

For `status == "partitioned"`, inspect each member of `slots` and the
linked `witness_id`. The combined field has no substance ID.
For `reason == "intact_graph_only"`, the candidate has no matching
reaction and no witness ID.

For a complete source graph, `board.library.lookup(smiles=smiles).source_review`
returns any specific review rationale and references. The same evidence
appears on the salt context and under `salt_recovery.source_reviews`.
The latter counts are a breakdown of held uses. The exact structures and
reasons live in [graph checks](graph_checks.v1.json). Source references
for registry changes live in [identity evidence](identity_evidence.v1.jsonl).

## Evidence rules

1. Require both copies of the original reaction, the transformation, the
   complete ordered list of typed agent claims and a single consistent
   stage. Keep the source positions and every repeated ion. Never borrow
   an ion from a reactant, product, another well, another stage or another
   role field. The multi-slot Roche, HiTEA, CbyD and USPTO-Condition
   records do not opt into this patent-specific inference.
2. Parse every agent before truncating demand groups. Use every fragment
   with nonzero formal charge. For binary salts require one cation species, one anion
   species and an exactly balanced minimal ratio. For example, carbonate
   requires two potassium ions. Do not divide repeated formula units,
   fill in missing ions or search subsets of mixed populations. Neutral
   compounds remain separate. For more than two ion species, apply
   the [mixed field rules](#mixed-ion-fields). Neutral compounds cannot establish a hydrate,
   solvate, coordination complex or separate addition.
3. Match the complete ionic graph through `condition_registry`. Only a
   unique exact graph or a registered alternate encoding can qualify.
   Preserve isotopes, stereochemistry, graph holds and identity conflicts.
   A candidate does not establish a product, role, formulation, stock or
   dosing amount.
4. Look for an intact slot in USPTO-Condition with the same patent,
   reactant and product graphs, and complete agent multiset, including
   neutral agents. Ignore atom-map numbering for this comparison. Use the
   original canonical reaction and slots. A different partition in an
   otherwise matching record blocks the candidate. A matching whole slot
   corroborates a possible grouping for that patent. It counts as an
   overlapping source, never as an independent experiment.

## Counting

The original demand, source-role breakdown, product queue and frozen
panel continue to use individual reported identifiers. The full demand
hash includes the additional source evidence. `reported_sha256` hashes
the original demand fields alone for comparison with the frozen benchmark.

- **Fragment uses** count the retained charged groups once per observation
  and distinct original identifier. Two potassium ions and one carbonate
  count as two uses if both groups are retained.
- **Candidate observations** count that example once. Formula checking
  uses all three ions even when the review cutoff retains only one group.
- **Corroborated observations** are a subset with an exact parallel-source
  match. `witness_examples` pairs original IDs for inspection. The optional
  `intact_uses` count measures whole graph occurrences in other sources
  regardless of reaction and is never proof of a particular pairing.
- **Held uses** plus candidate uses equal the retained fragment denominator.
  Neither category increases the single-identity coverage of a split
  patent field. A registry correction may separately resolve an intact
  component in another observation.
