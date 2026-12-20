# Design Principles for AI-Native Scientific Software

**Let the agent direct the investigation. Make each scientific operation predictable, inspectable, and reproducible.**

A scientist sets the question and the criteria for success. The agent chooses methods, tests hypotheses, and revises its approach as evidence accumulates. The software supplies reliable operations and makes their assumptions visible.

## What RDKit teaches us

RDKit predates modern AI agents, yet its Python interface gives them the freedom to investigate questions its developers never anticipated.

| Design principle | How RDKit illustrates it |
| --- | --- |
| Make the first step easy | A single call to `Chem.MolFromSmiles()` turns a familiar chemical notation into a molecule. |
| Model scientific concepts directly | Molecules, atoms, bonds, and conformers give the agent objects it can inspect and manipulate. |
| Make operations composable | An agent can combine substructure searches, graph traversal, and 3D measurements to define a new molecular descriptor. |
| Expose intermediate results | A search can return the matching atom indices, allowing the agent to examine why a structure matched. |
| Support rapid feedback | The agent can test a query on a few known compounds before screening a large library. |
| Make knowledge easy to find | Familiar Python conventions, [documentation and worked examples](https://www.rdkit.org/docs/GettingStartedInPython.html) help the agent discover and test unfamiliar methods. |
| Support reproducibility | Record inputs, parameters, and the RDKit version. For stochastic operations such as conformer generation, record the random seed as well. |

## Why assumptions matter

Should a search accept the opposite enantiomer? The answer depends on the scientific question.

```python
from rdkit import Chem

mol = Chem.MolFromSmiles("C[C@H](F)Cl")
query = Chem.MolFromSmiles("C[C@@H](F)Cl")

print(mol.HasSubstructMatch(query))                     # True
print(mol.HasSubstructMatch(query, useChirality=True))  # False
```

Both results are deterministic. RDKit’s [default substructure search](https://www.rdkit.org/docs/GettingStartedInPython.html#stereochemistry-in-substructure-matches) ignores stereochemistry. Both molecules have the same connectivity, but only the second call checks whether their configurations match.

## How much guidance should software provide?

Document assumptions, limitations, and failure modes thoroughly. Offer proven workflows as reusable options. Keep their individual operations accessible so agents can question a default, test an alternative, and verify the result independently.

**A practical design test**

Can an agent answer a question the developers never anticipated and give another scientist enough evidence to reproduce the result?
