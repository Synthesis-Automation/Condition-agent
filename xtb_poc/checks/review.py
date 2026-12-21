"""Build a self-contained, illustrated comparison from the saved blind predictions."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

from jinja2 import Environment
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

from .trial import score

_AGENTS = {
    "rdkit": "RDKit",
    "precedents": "RDKit + examples",
    "quantum": "RDKit + examples + xTB",
}

_RULES = {
    "gasteiger": "Gasteiger charge ↑",
    "xtb_charge": "xTB charge ↑",
    "f_plus": "Fukui f⁺ ↑",
    "wbo": "C–Br bond order ↓",
    "ortho_count": "Ortho count ↓",
}


def _read(path: Path) -> dict[str, dict]:
    records = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        row = json.loads(line)
        if row["id"] in records:
            raise ValueError(f"Duplicate ID {row['id']} in {path}")
        records[row["id"]] = row
    return records


def _diagram(smiles: str, sites: list[dict]) -> str:
    mol = Chem.MolFromSmiles(smiles)
    atoms, bonds = {}, {}
    colors = ((0.60, 0.88, 0.89), (1, 0.84, 0.48))
    for site, letter, color in zip(sites, "AB", colors, strict=True):
        carbon, br = site["carbon"], site["bromine"]
        bond = mol.GetBondBetweenAtoms(carbon, br)
        if (
            not bond
            or mol.GetAtomWithIdx(br).GetAtomicNum() != 35
            or mol.GetAtomWithIdx(carbon).GetAtomicNum() != 6
        ):
            raise ValueError(f"Invalid C–Br indices {carbon}, {br} for {smiles}")
        mol.GetAtomWithIdx(br).SetProp("atomNote", letter)
        atoms[carbon] = atoms[br] = bonds[bond.GetIdx()] = color
    draw = rdMolDraw2D.MolDraw2DSVG(440, 250)
    draw.drawOptions().annotationFontScale = 0.85
    draw.drawOptions().padding = 0.10
    draw.DrawMolecule(
        mol,
        highlightAtoms=list(atoms),
        highlightBonds=list(bonds),
        highlightAtomColors=atoms,
        highlightBondColors=bonds,
    )
    draw.FinishDrawing()
    svg = draw.GetDrawingText()
    return svg[svg.index("<svg") :]


def _case(smiles: str, label: dict, pred: dict) -> dict:
    if any(row.get("smiles", smiles) != smiles for row in (label, pred)):
        raise ValueError(f"Different substrates for ID {label['id']}")
    sites = sorted(pred["sites"], key=lambda site: site["carbon"])
    letters = {s["carbon"]: letter for s, letter in zip(sites, "AB", strict=True)}
    observed = letters[label["carbon_index"]]
    picks = {}
    for key in _RULES:
        pick = pred["picks"].get(key)
        if any(s.get(key) is None for s in sites):
            picks[key] = "Missing"
        else:
            picks[key] = letters[pick] if pick is not None else "Tie"
    pair = (picks["gasteiger"], picks["xtb_charge"])
    category = "Unpaired"
    if set(pair) <= {"A", "B"}:
        category = {
            (True, True): "Both matched",
            (False, False): "Neither matched",
            (True, False): "Gasteiger only",
            (False, True): "xTB only",
        }[pair[0] == observed, pair[1] == observed]
    mol = Chem.MolFromSmiles(smiles)
    shared = mol.GetRingInfo().AreAtomsInSameRing(*(s["carbon"] for s in sites))
    ring = "Same ring" if shared else "Different rings"
    return dict(
        label=label,
        smiles=smiles,
        sites=sites,
        svg=_diagram(smiles, sites),
        ring=ring,
        observed=observed,
        picks=picks,
        category=category,
        status=pred["status"],
    )


def _summary(cases: list[dict]) -> dict:
    rows = []
    for key in _RULES:
        picks = [case["picks"][key] for case in cases]
        matched = sum(case["picks"][key] == case["observed"] for case in cases)
        n = picks.count("A") + picks.count("B")
        rows.append((key, matched, n, picks.count("Tie"), picks.count("Missing")))
    pairs = [case["category"] for case in cases if case["category"] != "Unpaired"]
    return dict(
        n=len(cases),
        rows=rows,
        pairs=pairs,
        errors=sum(case["status"] != "ok" for case in cases),
        unstable=sum(bool(case.get("unstable")) for case in cases),
    )


def _trials(run: Path, cases: list[dict], repeat: bool) -> dict:
    """Include optional independent agent answers, with all guesses visible."""
    rounds = []
    indexed = {case["label"]["id"]: case for case in cases}
    title = "Repeat" if repeat else "Initial"
    for folder in ("trial", "reverse"):
        root = (run / "repeat" if repeat else run) / folder
        if not (root / "scores.json").exists():
            continue
        result = score(run, reverse=folder == "reverse", repeat=repeat, save=False)
        rounds.append(result)
        for arm, name in _AGENTS.items():
            for key, row in _read(root / arm / "answers.jsonl").items():
                case = indexed[key]
                letter = next(
                    tag
                    for tag, site in zip("AB", case["sites"])
                    if site["carbon"] == row["carbon_index"]
                )
                case.setdefault("agents", []).append((title, name, letter, row))
                if arm == "quantum":
                    earlier = result["by_id"]["precedents"][key]
                    current = result["by_id"][arm][key]
                    change = (
                        "Agent gain"
                        if current and not earlier
                        else "Agent loss"
                        if earlier and not current
                        else "Both agents missed"
                        if not current
                        else "Both agents matched"
                    )
                    case.setdefault("changes", {})[title] = change
    if not rounds:
        return {}
    summary = {}
    for group in ("All", "Same ring", "Different rings"):
        ids = [
            i
            for r in rounds
            for i in r["by_id"]["rdkit"]
            if group == "All" or indexed[i]["ring"] == group
        ]
        summary[group] = dict(
            n=len(ids),
            hits={
                arm: sum(r["by_id"][arm].get(i, False) for r in rounds for i in ids)
                for arm in _AGENTS
            },
        )
    return dict(title=title, groups=summary, examples=[r["examples"] for r in rounds])


def _validate(run: Path) -> tuple[dict, dict]:
    protocol = json.loads(Path(__file__).with_name("protocol.json").read_text(encoding="utf-8"))
    summary = run / "panel/summary.json"
    panel = json.loads(summary.read_text(encoding="utf-8"))
    manifest = run / "manifest.json"
    metadata = json.loads(manifest.read_text(encoding="utf-8"))
    if metadata["protocol"] != protocol["version"]:
        raise ValueError("Prediction and display protocols differ")
    if metadata["input_sha256"] != panel["sha256"]["inputs.jsonl"]:
        raise ValueError("Prediction input hash disagrees with panel")
    files = {
        "predictions.jsonl": metadata["predictions_sha256"],
        "panel/inputs.jsonl": metadata["input_sha256"],
        "panel/labels.jsonl": panel["sha256"]["labels.jsonl"],
    }
    for path, digest in files.items():
        if hashlib.sha256((run / path).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Checksum mismatch: {path}")
    protocol["geometry"] = protocol["geometry"].replace("seed 42", f"seed {metadata['seed']}")
    return protocol, panel


def _check_repeat(run: Path, cases: list[dict]) -> dict | None:
    """Flag changes including a move to or from abstention."""
    manifest = run / "seed123/manifest.json"
    if not manifest.exists():
        return None
    meta = json.loads(manifest.read_text("utf-8"))
    first = json.loads((run / "manifest.json").read_text("utf-8"))
    path = manifest.parent / "predictions.jsonl"
    if (
        any(meta[k] != first[k] for k in ("input_sha256", "executable_sha256", "protocol"))
        or hashlib.sha256(path.read_bytes()).hexdigest() != meta["predictions_sha256"]
    ):
        raise ValueError("Geometry repeat does not match the panel or executable.")
    repeat = _read(path)
    if set(repeat) != {case["label"]["id"] for case in cases}:
        raise ValueError("Unexpected geometry repeat IDs")
    for case in cases:
        row = repeat[case["label"]["id"]]
        if row["status"] != "ok" or case["status"] != "ok":
            continue
        letters = {s["carbon"]: tag for s, tag in zip(case["sites"], "AB")}
        second = letters.get(row["picks"]["xtb_charge"], "Tie")
        if second != case["picks"]["xtb_charge"]:
            case["unstable"] = second
    return meta


def render(run: Path) -> Path:
    """Join by substrate ID after scoring and save a portable HTML review."""
    protocol, panel = _validate(run)
    inputs = _read(run / "panel/inputs.jsonl")
    labels = _read(run / "panel/labels.jsonl")
    predictions = _read(run / "predictions.jsonl")
    if not inputs or inputs.keys() != labels.keys() or inputs.keys() != predictions.keys():
        raise ValueError("Check panel and predictions for missing or unexpected IDs")
    cases = [_case(row["smiles"], labels[key], predictions[key]) for key, row in inputs.items()]
    repeat_geometry = _check_repeat(run, cases)
    groups = {}
    for stratum in sorted({c["label"]["stratum"] for c in cases}):
        groups[stratum] = _summary([c for c in cases if c["label"]["stratum"] == stratum])
    groups[""] = _summary(cases)
    primary = "C-C (C-B cleavage)" if "C-C (C-B cleavage)" in groups else ""
    rounds = [r for repeat in (False, True) if (r := _trials(run, cases, repeat))]
    results = dict(protocol=protocol["version"], agents=rounds, descriptors=groups)
    (run / "metrics.json").write_text(json.dumps(results, indent=2), "utf-8")
    template = Environment(autoescape=True).from_string(_PAGE)
    out = run / "review.html"
    page = template.render(
        groups=groups,
        cases=cases,
        rules=_RULES,
        primary=primary,
        panel=panel,
        protocol=protocol,
        rounds=rounds,
        repeat=repeat_geometry,
        benzene=(run / "benzene/review.html").is_file(),
        agents=_AGENTS,
    )
    out.write_text(page, encoding="utf-8")
    return out


_PAGE = """<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Aryl bromide site comparison</title>
<style>
*{box-sizing:border-box}body{margin:0 auto;padding:32px 18px 60px;max-width:980px;background:#f4f6f7;color:#182f42;font:16px/1.5 system-ui}
h1,h2,p{margin:0 0 12px}h1{font:600 clamp(28px,5vw,43px)/1.2 Georgia}h2{font-size:20px}
small{font-size:12px;letter-spacing:1.6px;font-weight:700;color:#126761}
section,article,aside{background:white;border:1px solid #d5dfe2;border-radius:12px;padding:20px;margin:12px 0 22px}
aside p{font-size:14px;margin:12px 0 0}.agents p{margin:6px 0}
header,nav{display:flex;align-items:center;gap:10px;justify-content:space-between;flex-wrap:wrap}
select,input{font:inherit;border:1px solid #b6c8cf;background:white;padding:7px;color:inherit;border-radius:6px;max-width:100%}
input{flex:1;min-width:145px}table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums;font-size:14px}
th,td{text-align:right;padding:8px 4px;border-bottom:1px solid #edf0f1}th:first-child,td:first-child{text-align:left}
tbody tr:nth-child(3){border-top:2px solid #cbd9de}td:first-child{font-weight:550}
meter{margin-left:10px;width:28%;accent-color:#14766f}p,summary,#count{color:#455f72}
section p{font-size:14px;margin:12px 0 0}article p{margin:0}section p:first-child{margin:0 0 10px}
.grid{display:grid;grid-template-columns:43% 1fr;align-items:center;margin:10px 0}
svg{width:100%;height:auto;display:block}.A,.B{padding:2px 6px;border-radius:5px;color:#18323c}
.A{background:#99e0e3}.B{background:#ffd67a}.hit{color:#08665d;font-weight:bold}
code{overflow-wrap:anywhere;font-size:13px}summary{cursor:pointer;font-weight:600;margin-top:8px}
details,article header{overflow-wrap:anywhere;font-size:14px}li{margin:8px 0}.error{color:#9e3d25;overflow-wrap:anywhere}
@media(max-width:730px){.grid{display:block}svg{max-width:400px;margin:auto}section,article{padding:12px}body{padding:18px 10px}
th,td{font-size:12px;padding:7px 2px}meter{display:none}nav>*{width:100%}select,input{font-size:14px}}
</style>
<small>DEVELOPMENT STUDY &nbsp; / &nbsp; ARYL BROMIDES</small>
<h1>Which C–Br bond changed?</h1>
<p>Each rule compares two sites using only the substrate. The reported product identifies the carbon where Br was replaced.
This comparison cannot establish reaction rates or exclusive substitution. It omits catalysts, partners and conditions.</p>
{% if benzene %}<p><a href="benzene/review.html">Two bromides on one benzene ring · Explore ten published cases →</a></p>{% endif %}
<details><summary>Study design and limits</summary>
<p>{{protocol.unit}} {{protocol.primary}}</p>
{% if panel %}<p>{{panel.retained_rows}} of {{panel.candidate_rows}} candidate observations entered the panel.
{{panel.conflicting_substrates}} substrate{{'s' if panel.conflicting_substrates!=1}} with conflicting reported sites excluded.
Substrates with both qualifying C–C and other records count once in the C–C group.</p>{% endif %}
<p>{{protocol.geometry}} Charges and f⁺ refer to the carbon bonded to Br.
The ortho count includes neighboring ring atoms with a third heavy neighbor. Bond order is the Wiberg index.</p>
<p>{{protocol.ties}}</p>
<p>For example, the preferred coupling position in 2,4-dibromopyridine changed from C2 to C4
when the Pd(OAc)₂ to PPh₃ ratio changed from 1:4 to 1:1 in
<a href="https://doi.org/10.1021/jacs.1c05294">this study, Figure 1</a>.</p></details><br>
{% if rounds %}
<h2>Agent decisions on Pd C–C couplings</h2>
<aside><table><thead><tr><th>Agent tools</th>{% for r in rounds %}<th>{{r.title}}</th>{% endfor %}
</tr></thead><tbody>
{% for arm,name in agents.items() %}<tr><td>{{name}}</td>
{% for r in rounds %}<td><b>{{r.groups.All.hits[arm]}} / {{r.groups.All.n}}</b></td>{% endfor %}
</tr>{% endfor %}
</tbody></table>
<p>Each session chose one site per substrate without seeing the product. The two halves supplied
{{rounds[0].examples|join(' and ')}} example substrates respectively in the last two rows.
The repeat uses fresh sessions on the same molecules. Session variability and the small sample
limit what we can attribute to xTB.</p>
<details><summary>Same ring or different rings?</summary>
{% for group in ['Same ring','Different rings'] %}
<table><thead><tr><th>{{group}}</th>{% for r in rounds %}<th>{{r.title}}</th>{% endfor %}</tr></thead>
<tbody>{% for arm,name in agents.items() %}<tr><td>{{name}}</td>
{% for r in rounds %}<td>{{r.groups[group].hits[arm]}} / {{r.groups[group].n}}</td>{% endfor %}</tr>{% endfor %}</tbody></table>
{% endfor %}
<p>This exploratory split uses RDKit ring membership. It includes heteroaromatic rings.
The example packets exclude observations with the same citation text as any test record in that half.</p>
</details></aside>
{% endif %}
<h2>Individual descriptor rules</h2>
<header><strong>One vote per substrate</strong><select id="group" aria-label="Reaction group">
{% for name,g in groups.items() %}<option value="{{name}}" {% if name==primary %}selected{% endif %}>
{{name or 'All reactions'}} · {{g.n}}{{' · primary' if name and name==primary}}</option>{% endfor %}
</select></header>
{% for name,g in groups.items() %}
<section data-group="{{name}}" {% if name!=primary %}hidden{% endif %}>
{% set both = g.pairs.count("Both matched") %}{% set gt = g.pairs.count("Gasteiger only") %}{% set xt = g.pairs.count("xTB only") %}
<p><b>Both charge rules chose a site for {{g.pairs|length}} of {{g.n}} substrates.</b>
{% if g.pairs %}On those cases xTB matched {{both+xt}} and Gasteiger matched {{both+gt}}.
Both matched on {{both}}, xTB alone on {{xt}}, Gasteiger alone on {{gt}} and neither on {{g.pairs.count("Neither matched")}}.{% endif %}</p>
<table><thead><tr><th>Rule</th><th>Matched / picks</th><th>Ties</th><th>Missing</th></tr></thead><tbody>
{% for key,hits,n,ties,missing in g.rows %}
<tr><td>{{rules[key]}}</td><td>{{hits}} / {{n}}{% if n %} · <b>{{'%.0f'|format(100*hits/n)}}%</b>
<meter min="0" max="{{n}}" value="{{hits}}"></meter>{% endif %}</td><td>{{ties}}</td><td>{{missing}}</td></tr>
{% endfor %}</tbody></table>
<p>Arrows indicate the higher or lower value. The last three rules are exploratory.
Percentages exclude ties and missing values. {{g.errors}} xTB failure{{'s' if g.errors!=1}}.</p>
{% if repeat %}<p>Changing the starting geometry to seed {{repeat.seed}} changed the xTB charge decision
on {{g.unstable}} substrate{{'s' if g.unstable!=1}}, including moves to or from a tie.</p>{% endif %}
</section>{% endfor %}
<h2>Inspect the sites</h2>
<p>Atom indices start at zero in the input SMILES. Filters below change only the displayed cases.</p>
<nav><select id="pair" aria-label="Charge comparison"><option value="">All charge comparisons</option>
{% for kind in ['xTB only','Gasteiger only','Both matched','Neither matched','Unpaired'] %}<option>{{kind}}</option>{% endfor %}
<option>Calculation errors</option>
{% if repeat %}<option>Geometry sensitive</option>{% endif %}
<optgroup label="Location"><option>Same ring</option><option>Different rings</option></optgroup>
{% if rounds %}<optgroup label="Adding xTB to the agent">
<option>Agent gain</option><option>Agent loss</option><option>Both agents missed</option>
<option>Both agents matched</option></optgroup>{% endif %}</select>
<input id="query" type="search" placeholder="Find SMILES, ID or reference" aria-label="Search cases">
<b id="count" aria-live="polite">{{cases|length}} shown</b></nav>
{% for c in cases %}
<article data-group="{{c.label.stratum}}" data-pair="{{c.category}}" data-error="{{c.status!='ok'}}"
 data-ring="{{c.ring}}" data-change="{{c.changes.values()|join('|') if c.changes else ''}}"
 data-geometry="{{'Geometry sensitive' if c.unstable else ''}}">
<header><b>{{c.label.id}} · {{c.label.stratum}}</b><span>{{c.ring}} · {{c.category}}</span>
<b class="{{c.observed}}">Reported site {{c.observed}}</b></header>
{% if c.status!='ok' %}<p class="error">{{c.status}}</p>{% endif %}
<div class="grid"><div>{{c.svg|safe}}</div>
<table><thead><tr><th>Rule</th>{% for s in c.sites %}{% set a = 'AB'[loop.index0] %}
<th><span class="{{a}}">{{a}}</span><br>C{{s.carbon}}–Br{{s.bromine}}</th>{% endfor %}<th>Pick</th></tr></thead>
<tbody>{% for key,name in rules.items() %}<tr><td>{{name}}</td>{% for s in c.sites %}
<td>{{'%.6g'|format(s[key]) if s.get(key) is not none else '—'}}</td>{% endfor %}
<td class="{{'hit' if c.picks[key]==c.observed else ''}}">{{c.picks[key]}}</td></tr>{% endfor %}</tbody></table></div>
<code>{{c.smiles}}</code>
{% if c.unstable %}<p class="error">Geometry sensitive · xTB charge selected {{c.unstable}} with seed {{repeat.seed}}.</p>{% endif %}
{% if c.agents %}
<details class="agents"><summary>Agent answers · {% for key,value in c.changes.items() %}
{{' / ' if not loop.first}}{{key}} · {{value|lower}}{% endfor %}</summary>
{% for title,name,letter,row in c.agents %}{% if loop.changed(title) %}<h3>{{title}}</h3>{% endif %}
<p><b>{{name}}</b> · <span class="{{letter}}">{{letter}}</span>
· {{row.confidence}} confidence</p><p>{{row.reason}}</p><br>{% endfor %}
<p>These are the agents’ original interpretations. Check them against the structures and reports.</p>
</details>{% endif %}
<details><summary>Source records · {{c.label.refs|length}}</summary>
<ol>{% for obs in c.label.observations %}<li><b>{{obs.ref}}</b> · {{obs.stratum}} · {{obs.yield_pct}}% reported yield
<p>{{obs.reference}}</p><code>{{obs.reaction_smiles}}</code>
{% if obs.graph_warnings %}<p>Graph flags · {{obs.graph_warnings|join(', ')}}</p>{% endif %}</li>
{% else %}{% for ref in c.label.refs %}<li>{{ref}}</li>{% endfor %}{% endfor %}</ol></details></article>
{% endfor %}
<script>
const [group,pair,query,count]=['group','pair','query','count'].map(id=>document.getElementById(id));
const cards=Array.from(document.querySelectorAll('article'),el=>[el,el.textContent.toLowerCase()]);
function filter(){
  document.querySelectorAll('section').forEach(el=>el.hidden=group.value!==el.dataset.group);
  let shown=0;
  for(const [el,text] of cards){
    const match=pair.value==='Calculation errors'?el.dataset.error==='True':!pair.value||
      pair.value===el.dataset.pair||pair.value===el.dataset.ring||pair.value===el.dataset.geometry||el.dataset.change.split('|').includes(pair.value);
    el.hidden=(group.value&&group.value!==el.dataset.group)||!match||!text.includes(query.value.trim().toLowerCase());
    if(!el.hidden) shown++;
  }
  count.textContent=shown+' shown';
}
for(const control of [group,pair,query]) control.addEventListener('input',filter);
filter();
</script></html>"""


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    print(render(parser.parse_args().run))
