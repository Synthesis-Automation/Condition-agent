# Resolving reagent names and abbreviations

First work item in the [commercial catalog plan](PLAN.md). The [working library](README.md) implements exact lookup, reviewed source mappings, product checks and a Roche audit. This document distinguishes the replay results from the original planning baseline.

## Development replay

The registry now contains 27,452 substances. The [identity evidence](identity_evidence.v1.jsonl) documents 18 additions and 19 updates. The audit replayed 838 field/label pairs, including the 241 high-frequency pairs. The counts below exclude blank entries and explicit `no ligand` controls as in the planning baseline. They count direct chemical identities separately from parsed lists.

| Field | Earlier single-identity matches | Current single-identity matches | Occurrences | Complete component lists |
|---|---:|---:|---:|---:|
| Catalyst | 27,554 | 41,431 | 56,600 | 702 |
| Ligand | 46,789 | 48,301 | 55,120 | 119 |
| Base | 59,828 | 59,932 | 61,978 | 1,924 |
| Primary solvent | 70,069 | 70,069 | 71,533 | 0 |
| Coupling reagent | 6,956 | 6,956 | 7,164 | 0 |
| Additive | 14,914 | 15,344 | 18,088 | 1,290 |
| **Total** | **226,110** | **242,033** | **270,483** | **4,035** |

- No previously unique match switched IDs. The 24 occurrences of `4,4-Dimethyl-2,2-bipyridine` lost a match because the registry spelling has prime marks. Verify the source before promoting an alias.
- Of the 69 original gaps, 17 now map to one substance, eight to complete component lists and one to a missing value. Five are partial lists, one is ambiguous, one has a product conflict and 36 remain unresolved.
- Across the full 241-pair priority set, 46 still require attention, including three direct identity matches with disputed supplier evidence. A chemical ID does not settle a product dispute.
- These are development results. No blind precision or generalization estimate is available. The [audit command](README.md#refresh-products-and-audit-names) reproduces the current counts. The local comparison packet is in `results/ai_native/reagent_basic_release/`.

**Keep one identity registry.** Save a reviewed mapping once at the narrowest scope where it is reliable. A chemist can search broadly while an imported recipe requires a defensible assignment.

## Baseline issues before implementation

The [registry](../condition_registry/definitions/substances.v2.jsonl) already contains 554 abbreviation entries. Its [name lookup](../condition_registry/resolver.py) checks canonical names and typed aliases, including abbreviations, together. In the six Roche fields, 226,110 of 270,483 retained occurrences resolve by name. Of these successes, 166,179 (73.5%) have a normalized source spelling different from the selected canonical name. These counts measure lookup behavior before independent validation.

| Input and observed evidence | Proposed handling |
|---|---|
| `PhMe` occurs 9,772 times as primary solvent. | Reuse the existing toluene alias and preserve the original spelling. |
| `P(tBu)3` resolves. `P(t-Bu)3` fails. | Suggest the known abbreviation as a spelling variant. Validate the identity once before accepting a new global alias. |
| `Co` and `CO` currently both resolve as carbon monoxide. | Protect case in short formulas. Reject the unsupported match for `Co`. Require typed input or corroboration if a string can also denote a structure. |
| `BINAP` has two name candidates. All 1,289 wells also report either `rac-BINAP Pd G3` (756) or `(R)-BINAP Pd(allyl)Cl` (533). | Keep bare BINAP ambiguous. Use a verified exact complex to describe its bound ligand in that well only. The deposited 2D structures can lose axial stereochemistry. Never infer a separate free dose from this pairing. |
| `tBuBrettPhos Pd(allyl)OTf` and `XantPhos Pd(allyl)Cl` account for 4,755 entries. | Investigate new complex identities using [JM Pd-175](https://matthey.com/products-and-markets/pgms-and-circularity/pgm-chemicals-and-catalysts/catalysts/pd-175) and [JM Pd-177](https://matthey.com/products-and-markets/pgms-and-circularity/pgm-chemicals-and-catalysts/catalysts/pd-177). The listed CAS numbers 1798782-15-6 and 879689-28-8 are absent from this registry snapshot. |
| `BippyPhos Pd(allyl)OTf` resolves to CAS 1798782-33-8. [JM Pd-180](https://matthey.com/products-and-markets/pgms-and-circularity/pgm-chemicals-and-catalysts/catalysts/pd-180) lists 1846558-62-0. | Keep both claims and hold the product link for review. A successful name lookup can hide a conflict. |
| `Octanoic acid, TMEDA` and `N,N-Dimethylglycine hydrochloride` both contain commas. | Match the full name first. Where the source supports lists, test components while protecting locants and parentheses. The first example provides two component leads with unknown ratio. The second is one name. |
| `Missing`, explicit `no ligand` and blank cells | Keep missingness, controls and absent information as source observations. Exclude them from alias suggestions. |

### Product leads for seven of the ten largest unresolved catalyst labels

The two products above, [Pd-172](https://matthey.com/products-and-markets/pgms-and-circularity/pgm-chemicals-and-catalysts/catalysts/pd-172), [Pd-174](https://matthey.com/products-and-markets/pgms-and-circularity/pgm-chemicals-and-catalysts/catalysts/pd-174), [Pd-161](https://matthey.com/products-and-markets/pgms-and-circularity/pgm-chemicals-and-catalysts/catalysts/pd-161), [Sigma-Aldrich 762822](https://www.sigmaaldrich.com/US/en/product/aldrich/762822) and [Pd-171](https://matthey.com/products-and-markets/pgms-and-circularity/pgm-chemicals-and-catalysts/catalysts/pd-171) give leads for **11,198 of the 14,150 occurrences** in this batch. None of their listed CAS numbers occurs in the current registry CAS field. Search by verified structure and composition before creating new identities. Check the [kit discrepancy for Pd-161](https://matthey.com/products-and-markets/pgms-and-circularity/pgm-chemicals-and-catalysts/catalysts/phosphine-pi-allyl-catalyst-kit) first. Leave the other three labels open for source review.

## Where a reviewed decision belongs

| Scope | Key and result |
|---|---|
| Global chemical alias | A verified common name, abbreviation or systematic name maps to a registry substance. Keep genuinely shared aliases ambiguous. |
| Source shorthand | Source, dictionary or dataset version, language and literal label map to one or more candidate IDs or a component list. A validated source legend can define a code such as `L1`. Reusing that code in another study conveys no identity. |
| Vendor listing | Supplier, product code and formulation revision map to a material. A bare code such as `Pd-170` needs its supplier scope. A commercial name with several grades may resolve only to a substance or product series. |
| Single observation | Keep evidence from the exact row, well or scheme local to that observation. Use it to distinguish bound, added and unknown components. |

Each decision should carry the raw literal, source locator, relevant content hash, proposed target type and IDs, supporting and conflicting evidence, reviewer, status, date and definition version. Record rejected pairs so the agent avoids repeating the same suggestions. Recheck a decision when the source definition, target identity or evidence changes.

## Resolution workflow

1. **Preserve the input.** Capture the raw string, declared identifier type and co-reported source identifiers before cleanup. Extract grade, loading, carrier and concentration into separate fields while retaining their link to the original material.
2. **Check exact evidence independently.** Query the existing registry by typed name, CAS and structure when supplied. Compare source mappings and supplier codes. [IdentityResolver](../condition_registry/identity.py) reconciles all the supplied channels. The combined CAS/name convenience method now uses this check. Hold conflicts even when a spelling matches perfectly.
3. **Generate candidates on misses.** Use a versioned, Unicode-preserving search key, typography variants, reviewed abbreviation expansions and exact component relationships. Tokenize `XPhos Pd G3` into a ligand candidate and a precursor form, then look for an established complex. Preserve metal, generation, counterion, stereochemistry, charge, hydrate, stoichiometry and formulation. Restrict fuzzy matching and model suggestions to review. Never use nearest-neighbor similarity to assign identity.
4. **Return a decision with evidence.** Keep identity, commercial product and formulation status separate. Return all candidates on ambiguity, the conflicting fields on disagreement, or the missing information needed to proceed. Preserve the existing registry statuses. A partial component list cannot count as a fully resolved recipe.
5. **Review and replay.** Send new universal aliases through [`add_substance_aliases`](../condition_registry/curation.py) with [validation](../condition_registry/validation.py) and [evidence records](../docs/new/condition_registry_identity_evidence_20261125.jsonl). Keep source and supplier decisions in versioned mapping records. Replay all affected labels and recipes, inspect every changed ID and test the same abbreviation in unrelated sources.

The [v2 normalizer](../condition_registry/normalization.py) retains Unicode, meaningful punctuation and formula case. Exact keys and spelling suggestions are separate. [Tests](../tests/condition_registry/test_name_safety.py) cover formula case, Greek letters, Chinese names, optical signs, primes, positional numbers and hydration separators.

## Which external resources help

I compared the [Beilstein whole-reagent list](https://github.com/Beilstein-Institut/BChemLookup/blob/800d41508798df556ec26401c5db4b6a64dbba8a/reagents.smi) and [Ligand2SMILES 0.1.0](https://pypi.org/project/Ligand2SMILES/0.1.0/) with all 838 Roche field/label pairs using the current normalized whole-name keys. They matched 109 pairs. Of these, 108 already resolved and the remaining match, BINAP, returned an ambiguous graph. Neither list covered a previously unresolved pair. They may help other sources. Test each proposed import for incremental matches and conflicts.

For unresolved high-demand items, prioritize source legends, manufacturer listings and exact composition evidence. Existing [compound lookup](../cas_tools/compound_lookup.py) and [PubChem](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest-tutorial) can suggest synonyms. Check candidate structures and depositor provenance. A short uppercase synonym alone is insufficient evidence.

## First acceptance test

Use the 69 prioritized gaps in `results/ai_native/reagent_commercial_plan_v1/name_review.csv` plus a frozen sample of currently resolved records. Include the cases above and a second source using overlapping short codes. Measure new correct links, false merges, unresolved cases, review time and unintended changes to previously resolved IDs. Require zero critical false merges in the challenge cases, no silent reassignment across sources and identical decisions on replay. Keep the 69 cases as development fixtures and reserve independent data for validation.
