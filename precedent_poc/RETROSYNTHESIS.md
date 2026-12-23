# Which bonds were formed inside this product core?

An ester in a product could come from esterification, from a starting
material that already contained it, or from a longer sequence. A product
search finds all three. Inspect the formed edits before using an example
to support a particular disconnection.

With an open `db`, adapt the core below. This optional example reports the
positions of both endpoints in **one embedding of one product component**.
It works for ring closures as well as joins between different inputs.

```python
from reactive_taxonomy.chemistry.smarts_cache import compile_smarts

core = "COC(=O)c1ccc(Cl)cc1"
pattern = compile_smarts(core, validate=True)
hits = db.substructure(core, side="product")
for row in hits[:20]:
    if row.graph_status != "resolved":
        print(row.ref, "unresolved")
        continue
    for edit in row.graph.edits:
        a, b = edit.product_atom_1, edit.product_atom_2
        if edit.edit_type != "formed" or a is None or b is None:
            continue
        if a.component_index != b.component_index:
            continue
        product = row.products[a.component_index]
        for match in product.GetSubstructMatches(pattern, useChirality=True, uniquify=False):
            if a.atom_index in match and b.atom_index in match:
                i, j = sorted((match.index(a.atom_index), match.index(b.atom_index)))
                if pattern.GetBondBetweenAtoms(i, j) is not None:
                    print(row.ref, (i, j), edit.evidence)
```

Positions are zero-based in the query. In the [executable controls](tests/test_retro_evidence.py),
methanol with 4-chlorobenzoyl chloride gives **(1, 2)**, the ester O–C bond.
An aryl amination elsewhere on a molecule carrying the same core gives
no internal join. A new bond in a co-product also does not qualify.
Symmetry can print the same bond more than once. Keep alternative placements
and count each observation once when measuring coverage.

The first 20 rows and RDKit's default embedding limit are exploratory.
An empty preview leaves coverage open. Inspect `db.get(ref).reaction_smiles`,
`row.graph.warnings`, material forms and the original experiment. Inferred
correspondence and pooled stages can limit what a match supports. Neither
the graph nor a supplier listing establishes feasibility.

If both reactant motifs are known, [use `site_matches`](SITE_EVIDENCE.md)
to check an intercomponent join. For an exact product, the
[precursor example](checks/retro_evidence.py) checks that the join belongs
to that product and looks up each precursor separately. Keep observations,
analogue transfer and any proposed route assembled from different articles
separate.

## What did the example change?

Two paired development studies on 23 December 2026 asked for up to two
routes per target. Each point required a distinct set of strategic joins,
a connected sequence ending at the correct isomer and direct or close
experimental support for the decisive step. The reports below are local.

| Six targets per study | Supported construction strategies | Supported methods |
|---|---:|---:|
| [Web alone → web with local precedents](../results/ai_native/retro_pilot_20261223/review.html) | 8 → 9 | 9 → 9 |
| [Web and local precedents → same tools plus the example](../results/ai_native/retro_example_20261223/review.html) | 9 → 8 | 10 → 9 |

The second study used different targets. Five pairs tied. For S-naproxen,
two example-assisted methods made the same side-chain C–C bond. Keep the
example available for inspecting evidence. These small, unblinded trials
with one attempt per arm do not establish a route-quality improvement.

In a [separate replay](../results/ai_native/retro_example_20261223/README.md),
we inspected the first 20 phenyl methylisoxazole hits in each snapshot.
Only 3 of 40 showed a new bond inside the core. That sample illustrates why
the bond check matters. It cannot measure coverage of the full library.
