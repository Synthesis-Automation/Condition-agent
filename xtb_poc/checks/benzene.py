"""Unblinded stress test on Zhao et al., DOI 10.1039/C5OB00717H, Schemes 3–4."""

import argparse
import json
from dataclasses import asdict
from hashlib import sha256
from pathlib import Path

from jinja2 import Environment
from rdkit import Chem

from xtb_poc import calculate, compare, picks

from .review import _AGENTS, _diagram, _read
from .trial import _panel

# The ring traversal starts at C1 in the paper. The first bromide is C2.
# Scheme 3 reports ratios 7:8 (C4:C2). Scheme 4 reports the distal product.
# Record a tied pair as no unique observed site, never as a failed reaction.
_EXAMPLES = (
    ("6a", "COc1c(Br)cc(Br)c(OCC(F)(F)F)c1", 4, 2, "1 to 2.8"),
    ("6b", "COc1c(Br)cc(Br)c(OCOC)c1", 4, 4, "2.5 to 1"),
    ("6c", "COc1c(Br)cc(Br)c(C(C)(C)C)c1", 4, 2, "1 to 7.3"),
    ("6d", "COc1c(Br)cc(Br)cc1", 4, None, "1 to 1"),
    ("6e", "COc1c(Br)cc(Br)c(C=O)c1", 4, 2, "1 to 1.2"),
    ("9a", "C=Cc1c(Br)cc(Br)cc1", 4, 4, "Distal only"),
    ("9b", "COC(=O)/C=C/c1c(Br)cc(Br)c(OC)c1", 4, 4, "Distal only"),
    ("9c", "CO/C=C/c1c(Br)cc(Br)c(OC)c1", 4, 4, "8 to 1"),
    ("9d", "C=Cc1c(Br)ccc(Br)c1", 5, 5, "Distal only"),
    ("9e", "C=Cc1c(Br)c(Br)ccc1", 3, 3, "Distal only"),
)


def _locants(smiles: str, other: int) -> dict[int, int]:
    mol = Chem.MolFromSmiles(smiles)
    ring = [a.GetIdx() for a in mol.GetAtoms() if a.GetIsAromatic()]
    if len(ring) != 6 or not all(
        mol.GetBondBetweenAtoms(ring[i - 1], c) for i, c in enumerate(ring)
    ):
        raise ValueError(f"Check the ring traversal for {smiles}")
    return {ring[1]: 2, ring[other - 1]: other}


def run(out: Path) -> None:
    """Keep these source-visible examples separate from the local panel."""
    data = []
    for name, smiles, other, observed, ratio in _EXAMPLES:
        locants = _locants(smiles, other)
        starts = []
        for seed in (42, 123):
            calc = calculate(smiles, seed=seed, save=out / name / str(seed))
            sites = compare(calc)
            if [s.carbon for s in sites] != list(locants):
                raise ValueError(f"Check the two aryl bromides in {name}")
            selected = {k: locants.get(v) for k, v in picks(sites).items()}
            starts.append(
                dict(
                    seed=seed,
                    picks=selected,
                    sites=list(map(asdict, sites)),
                    calculation=asdict(calc),
                )
            )
        data.append(
            dict(
                name=name, smiles=smiles, other=other, observed=observed, ratio=ratio, starts=starts
            )
        )
    (out / "results.json").write_text(json.dumps(data, indent=2, allow_nan=False), "utf-8")
    render(out)


def prepare(run_folder: Path, folder: Path) -> None:
    """Write a separate source-blind question for each set of tools."""
    examples = [
        dict(
            smiles=r["smiles"],
            carbon_index=r["carbon_index"],
            refs=[o["ref"] for o in r["observations"] if o["stratum"] == r["stratum"]],
        )
        for r in sorted(_panel(run_folder), key=lambda row: row["smiles"])
    ]
    queries = []
    for _, smiles, *_ in _EXAMPLES:
        canonical = Chem.CanonSmiles(smiles)
        if any(canonical == example["smiles"] for example in examples):
            raise ValueError("Query substrate found among library examples.")
        queries.append(dict(id=sha256(canonical.encode()).hexdigest()[:16], smiles=canonical))
    queries.sort(key=lambda r: r["id"])
    question = (
        "Each query substrate has two aryl bromides. For mono Suzuki coupling with "
        "4-methoxyphenylboronic acid pinacol ester, Pd(PPh3)4, KBr, K3PO4 in dioxane and "
        "water at 65 °C, choose the more likely substitution site. Even for a predicted mixture, "
        "make a single best guess and flag low confidence. For each id in queries.jsonl, output "
        "one JSON object per line in answers.jsonl with id, carbon_index (zero-based RDKit index "
        "for the aromatic carbon bearing the Br you expect to be replaced), confidence of "
        "low/medium/high and a short reason. Use Python and RDKit as you see fit. You may only "
        "read the files supplied in this packet and use the permitted tools, no other sources. "
        "Keep any custom scripts in this packet."
    )
    for arm in _AGENTS:
        packet = folder / arm
        packet.mkdir(parents=True, exist_ok=False)
        prompt = question
        files = {"queries": queries}
        if arm != "rdkit":
            files["examples"] = examples
            prompt += (
                " You may use examples.jsonl, giving reported sites for different arylboron"
                " couplings under varying conditions."
            )
        if arm == "quantum":
            prompt += (
                " You may also use the xtb_poc Python API for these substrates. Use help() on"
                " its functions or read xtb_poc/README.md only through the End of tool guide marker."
            )
        for name, rows in files.items():
            (packet / f"{name}.jsonl").write_text(
                "".join(json.dumps(r) + "\n" for r in rows), "utf-8"
            )
        (packet / "task.txt").write_text(prompt, "utf-8")


def _agents(folder: Path, data: list[dict]) -> dict:
    """Translate canonical query indices back to the paper's ring positions."""
    counts = {}
    for arm, name in _AGENTS.items():
        queries = _read(folder / arm / "queries.jsonl")
        answers = _read(folder / arm / "answers.jsonl")
        by_smiles = {r["smiles"]: k for k, r in queries.items()}
        if answers.keys() != queries.keys() or len(by_smiles) != len(data):
            raise ValueError(f"Check queries and answers for {arm}")
        correct = 0
        for case in data:
            mol = Chem.MolFromSmiles(case["smiles"])
            canonical = Chem.MolToSmiles(mol)
            answer = answers[by_smiles[canonical]]
            index = answer["carbon_index"]
            mapping = json.loads(mol.GetProp("_smilesAtomOutputOrder"))
            if type(index) is not int or not 0 <= index < len(mapping):
                raise ValueError("Invalid answer index")
            locant = _locants(case["smiles"], case["other"]).get(mapping[index])
            if locant is None:
                raise ValueError(f"{arm} chose a carbon outside the two aryl bromide sites")
            case.setdefault("agents", []).append((name, locant, answer))
            correct += locant == case["observed"]
        counts[name] = correct
    return counts


def render(out: Path, answers: Path | None = None) -> None:
    """Render saved calculations and, optionally, blind agent guesses."""
    data = json.loads((out / "results.json").read_text("utf-8"))
    counts = _agents(answers, data) if answers else {}
    scored = [c for c in data if c["observed"] is not None]
    metrics = dict(total=len(data), unique_preference=len(scored), agents=counts)
    for rule in ("gasteiger", "xtb_charge", "f_plus"):
        calls = [(c["starts"][0]["picks"][rule], c["observed"]) for c in scored]
        metrics[rule] = dict(
            picks=sum(p is not None for p, _ in calls),
            matched=sum(p == truth for p, truth in calls),
        )
    (out / "metrics.json").write_text(json.dumps(metrics, indent=2), "utf-8")
    for case in data:
        case["svg"] = _diagram(case["smiles"], case["starts"][0]["sites"])
        print(case["name"], case["observed"], *[s["picks"]["xtb_charge"] for s in case["starts"]])
    page = Environment(autoescape=True).from_string(_PAGE).render(cases=data, metrics=metrics)
    (out / "review.html").write_text(page, "utf-8")


_PAGE = """<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Competition on one benzene ring</title>
<style>
body{margin:28px auto;max-width:925px;padding:0 12px;color:#183346;background:#f4f6f7;font:16px/1.5 system-ui}
h1{font:600 clamp(28px,5vw,43px)/1.2 Georgia}a{color:#08665d}
article{display:grid;grid-template-columns:42% 1fr;align-items:center;margin:14px 0;padding:16px;background:white;
border:1px solid #d5dfe2;border-radius:12px}svg{width:100%;height:auto}td,th{text-align:right;padding:5px}
table{width:100%;font-size:14px;border-collapse:collapse}tr{border-bottom:1px solid #ddd}
td:first-child,th:first-child{text-align:left}h2{font-size:19px;margin:6px 0}
code{overflow-wrap:anywhere}span{background:#99e0e3;padding:2px 6px;border-radius:5px}span.b{background:#ffd67a}
details{font-size:14px}summary{cursor:pointer;color:#08665d;margin-top:8px;font-weight:600}
@media(max-width:700px){article{display:block;padding:10px}table{font-size:12px}td,th{padding:4px 1px}}
</style><h1>Two bromides on one benzene ring</h1>
<p>Ten published Suzuki couplings from <a href="https://doi.org/10.1039/C5OB00717H">Zhao, Young and Beaudry,
Schemes 3 and 4</a>. The paper was visible during transcription. These examples are separate from the local library study.</p>
<p>Ratios below are reported B to A product ratios. Letters mark the bromide replaced.
The columns use the paper’s ring numbering. Each rule picks a site independently or abstains.
The two columns differ only in the initial geometry seed. A preference in charge cannot predict a product ratio.</p>
<h2>Nine reported preferences and one mixture</h2>
<p>6d gave equal amounts and is excluded from scoring. The comparison counts even a narrow preference.
At seed 42 the xTB carbon charge rule matched {{metrics.xtb_charge.matched}} of {{metrics.xtb_charge.picks}}
decisions. It abstained on 6b. Gasteiger matched {{metrics.gasteiger.matched}} of {{metrics.gasteiger.picks}}.</p>
{% if metrics.agents %}
<table><tr><th>Agent tools</th><th>Major site matched</th></tr>
{% for name,hits in metrics.agents.items() %}<tr><td>{{name}}</td><td>{{hits}} / {{metrics.unique_preference}}</td></tr>{% endfor %}
</table><p>One fresh session per row. Agents received the reaction context and had to choose one site.
The agents saw no products or paper. Examples came from 52 different local substrates.
Open each comparison to inspect the original explanations. Their atom indices refer to canonical query SMILES.</p>
{% endif %}
{% for c in cases %}
{% if c.name=='6a' %}<h2>Scheme 3 · Substituted dibromoanisoles</h2>{% endif %}
{% if c.name=='9a' %}<h2>Scheme 4 · Dibromostyrenes</h2>
<p>The distal site B was favored in all five reactions. The authors proposed coordination of the nearby
alkene to Pd as a possible explanation. The substrate calculation omits the catalyst.</p>{% endif %}
<article><div>{{c.svg|safe}}</div><div><h2>{{c.name}} · {{'Favored C' ~ c.observed if c.observed else 'No preference'}}</h2>
<p><span>A · C2</span> <span class="b">B · C{{c.other}}</span> &nbsp; {{c.ratio}}</p>
<table><tr><th>Rule</th><th>Seed 42</th><th>Seed 123</th></tr>
{% for k,label in [('gasteiger','Gasteiger charge ↑'),('xtb_charge','xTB charge ↑'),
('f_plus','Fukui f⁺ ↑'),('wbo','C–Br bond order ↓'),('ortho_count','Ortho count ↓')] %}
<tr><td>{{label}}</td>{% for s in c.starts %}<td>{{'C' ~ s.picks[k] if s.picks[k] else 'No pick'}}</td>{% endfor %}</tr>
{% endfor %}</table><code>{{c.smiles}}</code>
{% if c.agents %}<details><summary>Compare agent answers</summary>
{% for name,pos,row in c.agents %}<p><b>{{name}} · C{{pos}}</b> · {{row.confidence}} confidence<br>{{row.reason}}</p>{% endfor %}
</details>{% endif %}</div></article>{% endfor %}</html>"""


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--answers", type=Path, help="Render saved results with agent packets.")
    mode.add_argument(
        "--prepare", type=Path, help="Use this local panel run to prepare three packets."
    )
    args = parser.parse_args()
    if args.prepare:
        prepare(args.prepare, args.out)
    elif args.answers:
        render(args.out, args.answers)
    else:
        run(args.out)
