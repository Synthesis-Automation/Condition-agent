An AI-native scientific software package should be designed for an agent to conduct its own investigation. With the increasly powerful AI agents, too much guidance/skill maybe counter-productive.

RDKit is an excellent example. Although it was developed long before modern AI agents, many of its design characteristics make it particularly suitable for agentic use.

Characteristic	Why it matters for agents

Simple entry point	The agent can start working with minimal setup.
Meaningful objects	Molecules, atoms and bonds correspond to scientific concepts.
Composability	Small functions can be combined to answer unexpected questions.
Inspectability	Intermediate results are accessible.
Programmability	The agent can create its own algorithms using Python.
Fast feedback	The agent can test hypotheses iteratively.
Familiar conventions	Existing Python knowledge and examples are reusable.![1797782000981](image/AA_AI_NATIVE_01/1797782000981.png)
Deterministic behavior	Scientific calculations are reproducible.

Another advantage of RDKit is its widespread documentation and publicly available example code, which likely contributes to how effectively language models use it.

Determinism is actually a desirable characteristic of AI-native scientific tools. The important distinction is who controls the investigation.
