"""Deterministic single-axis HTE selection over a prefiltered chemical pool."""

from collections.abc import Mapping
from dataclasses import dataclass
import json
from pathlib import Path
from types import MappingProxyType

from condition_registry.similarity import morgan_tanimoto

DEFINITION_VERSION = "hte_selection.v1@1.3"
OBJECTIVES = ("balanced", "performance", "exploration", "frequency")
_PATH = Path(__file__).with_name("definitions") / "hte_selection.v1.json"


def _load_rules(path: Path) -> tuple[Mapping[str, tuple[str, ...]], float, int, int]:
    data = json.loads(path.read_text("utf-8"))
    modes = data.get("objectives") if isinstance(data, dict) else None
    if (
        not isinstance(modes, dict)
        or data.keys()
        != {
            "schema_version",
            "definition_version",
            "objectives",
            "minimum_close",
            "minimum_experiments",
            "maximum_budget",
        }
        or data["schema_version"] != "hte_selection.v1"
        or data["definition_version"] != DEFINITION_VERSION
        or set(modes) != set(OBJECTIVES)
        or not isinstance(modes["balanced"], list)
        or not all(isinstance(s, str) for s in modes["balanced"])
        or sorted(modes["balanced"]) != ["close", "diverse", "matched"]
        or modes["performance"] != ["higher_area", "frequent", "nearest"]
        or modes["frequency"] != ["frequent", "nearest"]
        or modes["exploration"] != ["diverse"]
        or type(data["minimum_close"]) not in (float, int)
        or not 0 <= data["minimum_close"] < 1
        or any(
            type(data[k]) is not int or data[k] < 1
            for k in ("minimum_experiments", "maximum_budget")
        )
    ):
        raise ValueError("Invalid HTE selection definition")
    return (
        MappingProxyType({key: tuple(value) for key, value in modes.items()}),
        data["minimum_close"],
        data["minimum_experiments"],
        data["maximum_budget"],
    )


_STRATEGIES, _MIN_CLOSE, DEFAULT_MINIMUM_EXPERIMENTS, _MAX_BUDGET = _load_rules(_PATH)


@dataclass(frozen=True)
class PanelCandidate:
    """Eligible material with the graph varied in the screen and matched support."""

    substance_id: str
    smiles: str
    experiments: int = 0
    matched_groups: int = 0
    supply_rank: int = 0
    candidate_wells: int = 0
    plate_median_delta: float | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.substance_id, str) or not self.substance_id.strip():
            raise ValueError("A panel candidate requires a substance ID")
        if any(
            type(n) is not int or n < 0
            for n in (self.experiments, self.matched_groups, self.candidate_wells)
        ):
            raise ValueError("Experimental support must be nonnegative integer counts")
        delta = self.plate_median_delta
        if delta is not None and (
            type(delta) not in (int, float)
            or not -100 <= delta <= 100
            or not 0 < self.experiments <= self.matched_groups <= self.candidate_wells
        ):
            raise ValueError(
                "LC area change requires a valid delta and matched support"
            )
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


def validate_objective(objective: str) -> None:
    """Reject unsupported objectives before loading data or selecting wells."""
    if not isinstance(objective, str) or objective not in OBJECTIVES:
        raise ValueError("Choose an HTE objective from " + ", ".join(OBJECTIVES))


def _priority(
    strategy: str,
    item: PanelCandidate,
    similarity: float,
    distance: float,
    minimum_experiments: int,
) -> tuple[float, ...] | None:
    """Return a lower-is-better rank, or skip a candidate lacking evidence."""
    if strategy == "diverse":
        return (-distance,)
    if strategy == "nearest":
        return (-similarity,)
    if strategy == "close":
        return (-similarity,) if similarity >= _MIN_CLOSE else None
    if strategy == "frequent":
        return (-item.candidate_wells,) if item.candidate_wells else None
    if item.experiments < minimum_experiments:
        return None
    support = (-item.experiments, -item.matched_groups)
    if strategy == "matched":
        return support
    if strategy == "higher_area":
        delta = item.plate_median_delta
        return (-delta, *support) if delta is not None and delta > 0 else None
    raise ValueError("Unknown HTE strategy")


def select_alternatives(
    reference_smiles: str,
    candidates: tuple[PanelCandidate, ...],
    *,
    budget: int,
    role: str = "",
    objective: str = "balanced",
    minimum_experiments: int = DEFAULT_MINIMUM_EXPERIMENTS,
) -> tuple[PanelPick, ...]:
    """Choose distinct alternatives with a fixed reference counted in the budget.

    Balanced cycles strategies. Exploration repeats maximin selection. Performance
    exhausts each evidence tier before using the next. Historical area changes
    compare a candidate to this reference and do not estimate reaction yield.
    """
    validate_budget(budget, minimum_experiments)
    validate_objective(objective)
    if morgan_tanimoto(reference_smiles, reference_smiles, role=role) is None:
        raise ValueError("A scorable reference graph is required.")
    if len({c.substance_id for c in candidates}) != len(candidates):
        raise ValueError("Panel candidates must have distinct substance IDs.")

    structure = {}
    for candidate in candidates:
        score = morgan_tanimoto(reference_smiles, candidate.smiles, role=role)
        if score is not None and score < 1:
            structure[candidate] = score
    distance = {c: 1 - s for c, s in structure.items()}
    picks = []
    while distance and len(picks) < budget - 1:
        for strategy in _STRATEGIES[objective]:
            ranks = {}
            for c, gap in distance.items():
                priority = _priority(
                    strategy, c, structure[c], gap, minimum_experiments
                )
                if priority is not None:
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
                score = morgan_tanimoto(best.smiles, c.smiles, role=role)
                if score is None or score == 1:
                    del distance[c]
                else:
                    distance[c] = min(distance[c], 1 - score)
            if objective in {"performance", "frequency"}:
                # Restart at the strongest evidence tier for every well.
                break
    return tuple(picks)
