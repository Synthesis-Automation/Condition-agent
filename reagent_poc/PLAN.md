# Commercial reagent and catalyst knowledge base

[Reaction panels](REACTION_PANELS.md) document the v0.13–v0.15 catalyst
structure review, transfer by edited sites and ranking evaluation.

The [v0.7 supplier checks](SUPPLIER_CHECKS.md) now cover the first 40
pending listings. Use the fixed panel to compare graph coverage and
keep human approvals separate from source matches.

Phase 1 plan · 26 December 2026 · Commercial materials and systems for synthetic chemistry, starting with pharmaceutical HTE.

**Implementation status.** The [v0.2 workbench](EXPANSION.md) adds four-source demand analysis, a fixed 300-material panel, supplier enrichment, local human review and a coverage dashboard to the [base library](README.md). The [name audit](NAME_RESOLUTION.md) and figures below describe earlier baselines. Commercial verification, blind review and acceptance targets remain open.

**Build a catalog of what chemists can actually source and combine.** Reuse the [condition registry](../condition_registry/README.md) for identity. Maintain a small set of sourced relationships between substances, commercial forms, catalyst systems and kits. Generate search groups and similarity views from those records. This lets a chemist add a supplier, ligand or base without editing a reaction taxonomy.

The first release should answer three questions.

1. What did this precedent use, including the exact catalyst form and any separately added components?
2. Which commercial products supply it, in which formulations, with what evidence and date? Is anything on our local list?
3. If I vary one component, which alternatives preserve the rest of the system, and which change something else?

The same records should support ELN cleanup, procurement review, inventory matching, HTE panel design and later reaction optimization. Live stock, dosing instructions and predicted performance each require additional evidence.

## Why start with catalysts

The original [panel](pd_ligands.v1.json) linked 13 ligands to 21 Pd precatalyst forms and five supplier products. Only two of those five product CAS numbers resolved in the initial registry. It contained 27,434 identities, of which 2,258 had at least one possible role. There was substantial reusable chemistry and a gap in commercial product identity.

The local Mcule snapshot dated 2026-08-02 matched 81/86 graph-bearing ligand records, 73/76 solvents, 29/31 coupling or condensation agents, 25/51 bases, **120/1,823 metal catalysts** and 1/11 reductants by exact structure. Different representations of metal complexes can also depress matches. These are leads from one snapshot. They establish neither product formulation nor current supply.

The [pinned Roche v2.1 data](https://github.com/georg-wuitschik-Roche/zScore-App/blob/2cec293e65bbfc0b3c6a1be4784eb7dc6fca6ee6/frontend/public/data/v2.1.parquet) provide a bounded demand sample of 72,142 wells across 595 ELNs. Use [the existing loader](source.py) to preserve plate and well references.

| Source field | Occurrences | Distinct labels | Labels covering 90% of occurrences | Occurrences resolved by direct name lookup |
|---|---:|---:|---:|---:|
| Catalyst | 56,600 | 236 | 67 | 48.7% |
| Ligand | 55,120 | 154 | 52 | 84.9% |
| Base | 61,978 | 149 | 23 | 96.5% |
| Primary solvent | 71,533 | 68 | 21 | 98.0% |
| Coupling reagent | 7,164 | 39 | 17 | 97.1% |
| Additive | 18,088 | 192 | 61 | 82.5% |

Trim whitespace, skip blanks and explicit `no ligand`, retain whole strings including mixtures and placeholders, then sort by frequency and label within each field. Direct lookup uses `resolve_identifier(..., identifier_type="name")` on all retained occurrences. A hit is an identity candidate. A field name alone cannot establish a role, and plate repetition can inflate frequency.

This gives **241 field/label pairs, 235 distinct strings** for the first review. Of those pairs, 172 resolve by name, 68 are unresolved and one is ambiguous (`BINAP`). Keep unspecified stereochemistry unresolved when it matters.

**First review batch.** Among the 67 catalyst labels, 37 are unresolved. The ten most frequent unresolved labels alone account for 14,150 of 56,600 catalyst entries, exactly 25%. Start with those ten and compare them against specialist product records and the existing pilot mappings. The first, `tBuBrettPhos Pd(allyl)OTf`, appears 2,753 times across 192 ELNs. Record the evidence or reason for leaving each open.

The local planning workspace `results/ai_native/reagent_commercial_plan_v1/` contains the analysis, `coverage.json` and `review_queue.csv`. The queue is a demand sample. Track commercial coverage separately.

## Resolve names before expanding the catalog

The [name and abbreviation plan](NAME_RESOLUTION.md) is the first work item. In this sample, **73.5% of successful name lookups rely on aliases**. Two public dictionaries provided no new whole-label matches for the 68 high-priority misses. Specialist supplier records give leads for the two largest gaps. Reuse typed aliases, add source-specific mappings for local shorthand, and review missing chemical identities and mixtures separately. Include successful lookups in the audit to catch false matches.

## What to store

Use versioned, linked records, with stable IDs and an evidence reference on every assertion. Keep the existing minimal substance format. Store additional properties and relationships separately, keyed by ID.

| Record | Content and identity rule |
|---|---|
| Substance | Reuse the registry ID, structure, aliases and possible roles. Distinguish stereoisomers, counterions, hydrates and defined complexes. Preserve raw identifiers and unresolved candidates when graphs are missing or conflict. |
| Material formulation | Link one or more substances to composition, concentration and units, carrier, support, hydration, assay and amount basis when known. Allow incomplete composition for a proprietary mixture or supported catalyst. |
| Supplier product | Supplier and product code with formulation revision, name, grade and source. Multiple products can supply one formulation. Keep original vendor category names as searchable source tags. |
| Offer and inventory | Date, region, pack, status and source per offer. Keep local list membership and measured stock by lot separate. An expired or missing offer leaves the product history intact. |
| System and kit | Record each component, its relationship and stoichiometry when known. Distinguish a bound ligand, a separately added ligand, a premix, a carrier and a kit member. A kit can hold alternatives in different wells. |
| Observation | Link exact reported inputs and roles to precedent, ELN, plate, well, context, endpoint and units. Preserve explicit controls, missing fields, failures and zero measurements separately. |

**Test the model with XPhos.** [TCI D5038](https://www.tcichemicals.com/CN/zh/p/D5038) and [TCI R0302](https://www.tcichemicals.com/CN/zh/p/R0302) share CAS 564483-18-7. The latter supplies about 0.125 mmol per HPMC capsule. Both lead to free XPhos, with distinct formulations. [JM Pd-170](https://matthey.com/products-and-markets/pgms-and-circularity/pgm-chemicals-and-catalysts/catalysts/pd-170) is a complex containing XPhos. A ligand label describing this complex adds no free-ligand charge. [JM Pd-172](https://matthey.com/products-and-markets/pgms-and-circularity/pgm-chemicals-and-catalysts/catalysts/pd-172) changes the ligand to SPhos while retaining the crotyl chloride form. XPhos Pd G3 instead changes the precursor form. Display these as different experimental choices.

## Phase 1 delivery sequence

| Milestone | Work | Evidence of completion |
|---|---|---|
| **1A · Name resolution** | Freeze the 69 high-priority unresolved or ambiguous pairs plus examples that currently match incorrectly. Collect supporting evidence and classify each gap before adding aliases. | Replay the raw names, preserve ambiguous alternatives and check all previously resolved IDs for unintended changes. |
| **1A · Product lookup** | Freeze the baseline and a small set of difficult cases. Map the existing 13 ligands, 21 forms and five products. Add the two TCI products, a solution, a hydrate, a supported catalyst, a premix and a multiwell kit. | For each example, show the reported identity, components, supplier code, provenance, uncertainties and local-list result. Verify the XPhos distinctions above, ambiguous BINAP and a conflicting vendor CAS. |
| **1B · Commercial coverage** | Review the 241 pairs. Import one authorized specialist collection and compare its additional verified products with Mcule. Add Pd, Cu and Ni precursors, free ligands and preformed complexes. Extend the same import to bases, acids, solvents, coupling reagents, additives, reductants and oxidants. | Publish a coverage table and exception list by role, metal, form and source. Include product links for the most common materials and show unresolved demand. |
| **1C · Breadth and upkeep** | Sample independent local inventory and precedents across amidation, alkylation, deprotection, reductive amination and redox chemistry. Include organocatalysts, photocatalysts, chiral catalysts and supported metals. Hold out one cross-metal screen and one supplier export until the rules are frozen. | Rebuild offline, compare two catalog versions, measure review effort and audit a blind sample. Demonstrate a second supplier and a new material category through data additions with the same schema. |

Use the [pharma reaction overview](../knowledge_base/top_commonly_used_reaction_types_in_pharma.md) to select additional samples. Balance well frequency with independent ELNs, distinct sources and a minimum sample per underrepresented role. Include secondary solvents and mixtures when checking complete recipes. This protects breadth against a few large Pd screens dominating the catalog.

### Growing beyond the seed

Maintain two queues. The **demand queue** collects unresolved materials from incoming precedents, lab lists and repeated user queries. The **catalog queue** collects new commercial products even if nobody in our data has tried them. Import all eligible records from a focused supplier collection and keep their original categories. For broad supplier catalogs, index the full feed separately and promote candidates using exact joins, role evidence or review. This keeps millions of unrelated building blocks out of the curated reagent list.

Prioritize the intersection of the queues, followed by gaps in underrepresented roles. Expose a catalog-only material as a possible exploration candidate with no measured behavior. Keep a frequently reported material with no verified supplier searchable as a sourcing gap. Track the number of additional exact products and covered recipes per hour of review for each new source.

### Sources to try in order

| Priority | Source | Use and limits |
|---|---|---|
| 1 | [Existing material checks](../docs/AI-native/materials.md), [supplier importer](../cas_tools/stock_portfolio.py), local stocking list and approved procurement exports when available | Reuse exact matching, supplier snapshots and regional evidence. Keep the existing common-commercial list as a separate retrosynthesis policy. |
| 2 | [Enamine catalysts and ligands](https://enamine.net/building-blocks/catalysts-and-ligands), [Johnson Matthey kits](https://matthey.com/products-and-markets/pgms-and-circularity/pgm-chemicals-and-catalysts/catalysts/homogeneous/catalyst-kits), [TCI](https://www.tcichemicals.com/CN/zh/p/R0302) | Try the separate Buchwald ligand and precatalyst collections first. Enamine stock downloads require login. Verify product-specific forms against individual listings. Start with cited examples while bulk access is evaluated. |
| 3 | [Strem CatKits](https://resources.strem.com/catkit.pdf), [Sigma KitAlysis Cu C–N](https://www.sigmaaldrich.com/KM/en/technical-documents/protocol/chemistry-and-synthesis/reaction-design-and-optimization/kitalysis-cucn-setup) and [ORD catalyst guidance](https://docs.open-reaction-database.org/en/latest/guides/catalysts.html) | Test premixed components, preweighed wells and separate additions. Keep panel membership independent of reaction outcomes. |
| 4 | [ChEBI FULL](https://www.ebi.ac.uk/chebi/downloads) under [CC BY 4.0](https://www.ebi.ac.uk/chebi/about/), [PubChem](https://pubchem.ncbi.nlm.nih.gov/docs/downloads) | Generate alias, role and structure candidates. Retain the depositing source and check its terms. Review graph conflicts before accepting links. |
| 5 | [eMolecules downloads](https://www.emolecules.com/data-downloads), [Chemspace API](https://chem-space.com/purchasing-saas/chemspace-api) | Benchmark incremental coverage before paying for access. Free eMolecules files give structures and identifiers. Detailed supplier offers require additional access. Chemspace needs an API key. |
| Validation | [Cernak C–N study](https://pubmed.ncbi.nlm.nih.gov/42308135/), [50,688 ORD records](https://huggingface.co/datasets/open-reaction-database/ord-data/blob/main/data/80/ord_dataset-805ad863feef48579d95d86a728035f4.parquet), [data terms](https://github.com/open-reaction-database/ord-data) | Use the Pd, Cu and Ni screen to test new labels, structures and empty controls. Count codes, unique structures and resolved IDs separately. The source has already been inspected for planning, so reserve a different untouched set for release evaluation. |
| Validation | [AIChemEco amide coupling data](https://github.com/aichemeco/amide_coupling/) | Test coverage outside metal catalysis on 95 reported condition combinations. Count distinct combinations alongside wells so repeated substrates do not dominate the result. |

### Keep maintenance small

1. **Import snapshots.** Record source ID, date, region, URL, terms, allowed use, checksum and adapter version. Prefer authorized SDF, CSV or Parquet exports. Keep supplier data local according to its terms. Store only permitted small fixtures, manifests and reviewed corrections in Git.
2. **Resolve conservatively.** Check existing registry identifiers and exact graphs. Auto-link unchanged, already reviewed source records. Send contradictory identifiers, ambiguous names, mixed labels and changed formulations to review. A supplier code links a listing. A CAS alone cannot decide its formulation.
3. **Review changes only.** Key decisions by source record and relevant content hash. Preserve accepted, rejected and unresolved decisions. For instance, the [JM kit table](https://matthey.com/products-and-markets/pgms-and-circularity/pgm-chemicals-and-catalysts/catalysts/phosphine-pi-allyl-catalyst-kit) and [Pd-161 page](https://matthey.com/products-and-markets/pgms-and-circularity/pgm-chemicals-and-catalysts/catalysts/pd-161) disagree on CAS. Keep both claims visible and block automatic merging.
4. **Publish reproducibly.** Validate schema, references and units. Build versioned JSON/Parquet records and a local SQLite search index. Review added, changed, withdrawn and stale records before switching snapshots. Retain the previous snapshot for rollback. Start monthly for bulk sources and refresh time-sensitive offers on demand where access permits.
5. **Use the agent for exceptions.** It can extract candidate facts from a cited page, explain a conflict and suggest missing records. Deterministic checks and reviewed evidence establish identity. Repeated queries should work offline without another model or web call.

Keep the pilot in `reagent_poc` in line with the [repository roadmap](../docs/new/type_agnostic_reaction_recommendation_implementation.md). Promote reusable substance, composition and role contracts to `condition_registry`. Keep offers in `cas_tools`, reaction observations in `reactive_taxonomy` and compatibility, retrieval and ranking in `condition_recommender`. Compose them through the existing material and precedent APIs. Supplier refreshes must preserve canonical recipe IDs.

### Proposed acceptance criteria

These are targets for the pilot. Record actual values and denominators before expanding.

- **Demand coverage.** Review all 241 pairs and extend into the remaining labels as needed. Aim for ≥90% of retained occurrences in each field mapped to reviewed identities or fully specified component lists. Report unresolved, ambiguous and partial matches separately. Also report distinct-label and equal-ELN coverage.
- **Commercial coverage.** Freeze a panel of up to 20 high-demand distinct materials per role across Roche and independent sources before supplier matching. Aim for ≥80% in each role with a dated, exact-form supplier product and traceable code. Report missing forms, local matches and live availability separately. Show how many complete recipes have every input covered.
- **Accuracy.** Blindly review 100 automatic links stratified across sources, roles and difficult forms, or all if fewer. Target ≥99% observed precision and zero known critical stereochemistry, formulation or double-addition errors. Publish sample sizes and uncertainty. Investigate every critical error before release.
- **Maintenance.** Replaying unchanged inputs must produce identical records and zero new review tasks. Measure minutes per 100 changed records and the fraction needing review. Initially target ≤20 manual decisions per 100 changed records after onboarding. Report identity changes separately from price and pack updates.

## After commercial coverage

Keep **structure and properties** separate from **observed behavior**. Provide overlapping neighborhoods with reasons. Use molecular graphs and donor features for ligands, annotate steric and electronic properties where available, and choose solvent and acid/base descriptors with units, medium and method. Evaluate [Kraken](https://ccas.nd.edu/research/resources/kraken/), [ACS solvent](https://acsgcipr.org/tools/solvent-tool/) and [acid/base](https://acsgcipr.org/tools/acid-base-selection-tool/) resources for this layer subject to reuse terms. Mark calculated values explicitly.

Generate context views from observed metal, components, reaction edits, partners and environments when available. Keep source-only annotations visible when structures are absent. Labels such as Pd–Suzuki and vendor group names can be useful filters without becoming required classification fields. Separate co-use frequency from measured performance in matched experiments.

For HTE, apply compatibility constraints first. Offer a close alternative, a chemically diverse alternative and a matched-screen alternative when supported, with evidence and differences for each. The prior Roche pilot scored only nine ELNs for one precursor form. Test any ranking on held-out whole experiments against frequency and structural baselines before making performance claims.
