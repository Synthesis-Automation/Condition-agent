"""Deterministic single-axis HTE selection over a prefiltered chemical pool."""

from dataclasses import dataclass
import json
from pathlib import Path

from condition_registry.similarity import morgan_tanimoto

DEFINITION_VERSION = "hte_selection.v1@1.0"
_PATH = Path(__file__).with_name("definitions") / "hte_selection.v1.json"


def _load_rules(path: Path) -> tuple[tuple[str, ...], float, int, int]:
    data = json.loads(path.read_text("utf-8"))
    if (
        not isinstance(data, dict)
        or data.keys()
        != {
            "schema_version",
            "definition_version",
            "cycle",
            "minimum_close",
            "minimum_experiments",
            "maximum_budget",
        }
        or data["schema_version"] != "hte_selection.v1"
        or data["definition_version"] != DEFINITION_VERSION
        or not isinstance(data["cycle"], list)
        or not all(isinstance(s, str) for s in data["cycle"])
        or sorted(data["cycle"]) != ["close", "diverse", "matched"]
        or type(data["minimum_close"]) not in (float, int)
        or not 0 <= data["minimum_close"] < 1
        or any(
            type(data[k]) is not int or data[k] < 1
            for k in ("minimum_experiments", "maximum_budget")
        )
    ):
        raise ValueError("Invalid HTE selection definition")
    return (
        tuple(data["cycle"]),
        data["minimum_close"],
        data["minimum_experiments"],
        data["maximum_budget"],
    )


_CYCLE, _MIN_CLOSE, DEFAULT_MINIMUM_EXPERIMENTS, _MAX_BUDGET = _load_rules(_PATH)


@dataclass(frozen=True)
class PanelCandidate:
    """Eligible material with the graph varied in the screen and matched support."""

    substance_id: str
    smiles: str
    experiments: int = 0
    matched_groups: int = 0
    supply_rank: int = 0

    def __post_init__(self) -> None:
        if not isinstance(self.substance_id, str) or not self.substance_id.strip():
            raise ValueError("A panel candidate requires a substance ID")
        if any(
            type(n) is not int or n < 0 for n in (self.experiments, self.matched_groups)
        ):
            raise ValueError("Matched support must be nonnegative integer counts")
        if type(self.supply_rank) is not int:
            raise ValueError("Supply rank must be an integer")


@dataclass(frozen=True)
class PanelPick:
    """One alternative and its closest fingerprint distance to prior selections."""

    substance_id: str
    strategy: str
    structure: float
    min_distance: float


def validate_budget(budget: int, minimum_experiments: int) -> None:
    """Validate a total well budget that includes one reference well."""
    if type(budget) is not int or not 1 <= budget <= _MAX_BUDGET:
        raise ValueError(
            f"Choose a budget from 1 to {_MAX_BUDGET} including the reference."
        )
    if type(minimum_experiments) is not int or minimum_experiments < 1:
        raise ValueError("Choose a positive integer minimum experiment count.")


def select_alternatives(
    reference_smiles: str,
    candidates: tuple[PanelCandidate, ...],
    *,
    budget: int,
    minimum_experiments: int = DEFAULT_MINIMUM_EXPERIMENTS,
) -> tuple[PanelPick, ...]:
    """Cycle through close, supported and maximin alternatives, omitting the reference.

    The closeness threshold is a heuristic. Matched picks favor evidence counts
    regardless of outcome, and supply rank breaks ties only within a strategy.
    """
    validate_budget(budget, minimum_experiments)
    if morgan_tanimoto(reference_smiles, reference_smiles) is None:
        raise ValueError("A scorable reference graph is required.")
    if len({c.substance_id for c in candidates}) != len(candidates):
        raise ValueError("Panel candidates must have distinct substance IDs.")

    structure = {}
    for candidate in candidates:
        score = morgan_tanimoto(reference_smiles, candidate.smiles)
        if score is not None and score < 1:
            structure[candidate] = score
    distance = {c: 1 - s for c, s in structure.items()}
    picks = []
    while distance and len(picks) < budget - 1:
        for strategy in _CYCLE:
            ranks = {}
            for c, gap in distance.items():
                if strategy == "close":
                    if structure[c] < _MIN_CLOSE:
                        continue
                    priority = (-structure[c],)
                elif strategy == "matched":
                    if c.experiments < minimum_experiments:
                        continue
                    priority = (-c.experiments, -c.matched_groups)
                else:
                    priority = (-gap,)
                ranks[c] = (*priority, -c.supply_rank, c.substance_id)
            if not ranks:
                continue
            best = min(ranks, key=ranks.__getitem__)
            picks.append(
                PanelPick(
                    best.substance_id, strategy, structure[best], distance.pop(best)
                )
            )
            if len(picks) == budget - 1:
                return tuple(picks)
            # A fingerprint collision adds no diversity, even across distinct IDs.
            for c in tuple(distance):
                score = morgan_tanimoto(best.smiles, c.smiles)
                if score is None or score == 1:
                    del distance[c]
                else:
                    distance[c] = min(distance[c], 1 - score)
    return tuple(picks)
