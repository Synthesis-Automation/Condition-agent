# Three-column linear reaction schemes

Implemented 2026-10-03. This is presentation of supplied structures, not a
reaction-feasibility assessment or a chemistry-release gate.

The reusable `visualization.render_route_scheme_svg` returns standalone SVG bytes.
It lays out the sequence `starting material, arrow, intermediate, arrow, ...`
in three columns, reading left to right and then down. Intermediates appear once.
Arrows are labeled “Step 1”, “Step 2”, and so on. The final row may be incomplete.

## Usage

```python
from pathlib import Path
from visualization import render_route_scheme_svg

svg = render_route_scheme_svg([
    "CCO>>CC=O",
    "CC=O.N>>CCN",
    "CCN.CC(=O)Cl>>CCNC(C)=O",
])
Path("route.svg").write_bytes(svg)
```

These are illustrative structures, not an experimentally validated synthesis.

```powershell
python -m visualization.route_cli examples/linear_route_scheme.json results/route_scheme/linear_route.svg
```

CLI input is either a JSON list of reaction SMILES or an object with `steps`,
optional `title`, optional zero-based `main_reactant_index`, and optional boolean
`reagents_only` (default false for explicitly annotated CLI schemes). Each step is a
string or an object:

```json
{
  "reaction_smiles": "CC=O.N>>CCN",
  "basis": "proposed",
  "reagents": [{"text": "Supplied reagent name", "basis": "proposed"}],
  "above": [{"text": "Supplied reagent text", "basis": "proposed"}],
  "below": [{"text": "Supplied solvent, temperature and time", "basis": "proposed"}],
  "yield_info": null,
  "product_index": null
}
```

Annotations may also be plain strings, with basis `supplied`. The Python
equivalent uses immutable `RouteSchemeStep` and `SchemeAnnotation` objects.
Nothing infers conditions, yield, compound names, or evidence status. Original
reaction SMILES and annotation attribution are retained in SVG JSON metadata.

## Geometry and component policy

- Versioned geometry uses `visualization/definitions/route_scheme.v1.json`, schema 1.3.
- Arrows occupy 80% of their block width, centered under the annotations. This
  shortens their visible span without changing molecular scale. Arrow blocks start
  at 160 px; adjacent blocks have a 24 px gap. Long reagent names wrap at 20 characters.
- Three content-sized slots per row. Each slot fits its own block, so a large
  molecule does not widen an adjacent arrow. Row heights adapt
  to their contents. Structures reuse the existing `web_consistent` bond scale
  and colors; large structures increase canvas dimensions rather than shrink.
- The first block contains all first-step reactants with plus signs. Supply
  `main_reactant_index` to move the remaining reactants above the first arrow.
  Subsequent carried intermediates are determined by exact connectivity.
- Additional reactants and supplied middle-section agents are drawn above the
  arrow. By default, supplied annotation text and yield wrap in full. With
  `reagents_only=True`, the arrow shows explicit `reagents` annotations. With
  `compact_conditions=True`, it shows up to four lines summarizing supplied
  reagents, solvents, and short settings such as temperature and time.
  Both modes retain full procedures and yields in SVG metadata.
- Additional products are retained below their arrow under “Other products.”
  A unique next-step match selects the route product. Ambiguous selections,
  including a multiproduct last step, require `product_index`.
- Dot-separated fragments are treated as component occurrences. Salt grouping
  is not inferred. Specify product selection when needed; no counterion is
  silently removed. Stereo, protonation, isotope and tautomer differences are
  not automatically reconciled.

`reactive_taxonomy.reaction_sequence.connect_reaction_sequence` owns structural
matching. Canonical isomeric identities ignore map labels and SMILES traversal
order, but preserve charge, isotope and stereochemistry. A selected product must
match exactly one reactant of the next step. This does not validate atom mapping,
reaction edits, or chemical feasibility. It never forces a disconnected link.

## Workspace integration

Structured scientific answers use this renderer for declared linear routes.
The complete scheme precedes per-step evidence, rationale, limitations, and
experimental details. A caption explains the row reading order. Numbered arrows
match the step cards and show compact summaries from the supplied annotations,
such as “NaHCO3, dry THF, 16 h”. The summaries omit workup prose, unknown
annotations, and yields. Full procedures, yields, and citations are available
in the step details.
Supporting source reaction drawings are expandable while observed conditions,
source identity and cautions remain visible.
Individual step drawings remain available in the response. Agent presentation
instructions request complete route objects rather than repeated target schemes
or prose-only SMILES sequences.
Branched dependencies now use a chemical dependency diagram, described below.
Invalid structures or ambiguous linear connections retain the dependency overview
and individual reaction drawings, with a display warning.
The browser preserves the scheme scale using horizontal scrolling when needed.

Restart the workspace server and reload saved conversations to render the
new labels. The presentation includes `drawing_status`, `scheme_width` when
drawn, and `drawing_warning` on fallback.

This layout does not align common scaffolds across steps, abbreviate
substructures, or combine operations under one arrow.

## Branched routes (2026-10-13)

`visualization.render_branched_route_scheme_svg` accepts immutable
`BranchedRouteStep` objects. Each supplies reactant and product `SchemeMolecule`
objects, an ID, and `after_step_ids`. Dependencies must share explicit molecule
identifiers; missing parents, cycles, duplicate step IDs, and conflicting structure
declarations for the same molecule ID are rejected. No dependency or chemistry is
inferred from structure similarity.

The SVG places independent preparations side by side and subsequent reactions
below them. Arrows connect the declared dependency graph, including convergent
steps. Dependencies that skip layers use exterior lanes. Each panel contains its
complete reaction, so intermediate structures repeat at consuming steps. Step
numbers match the supplied route order. Geometry is validated from
`visualization/definitions/branched_route_scheme.v1.json`, schema 1.0; molecular
drawings reuse the existing annotated-scheme renderer. Original structures,
conditions, reagents, yields and their supplied attribution remain in metadata.
The workspace shows compact condition summaries in each numbered panel, using
the same supplied annotations as linear routes.

The presentation API now returns `drawing_status="branched_scheme"` with SVG
`image_url` and `scheme_width` for valid branched drawings. The browser shows one
route SVG, its top-to-bottom reading caption, and the existing step evidence.
The numbered dependency overview and individual reaction diagrams appear when
chemical route rendering falls back.
