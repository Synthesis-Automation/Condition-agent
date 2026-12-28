"""Build an offline review of the single-step benchmark from its frozen inputs."""

from __future__ import annotations

from base64 import b64encode
from html import escape
import json
from pathlib import Path
from typing import Any

from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

from condition_recommender.corpus_io import file_sha256

from .assays import add_assays
from .benchmark import summarize


_ARMS = {
    "original": "Original order", "retained": "Retained examples",
    "full": "Full support", "product_only": "Product only",
}
_SOURCES = {"literature": "Literature", "patent": "USPTO", "cbyd": "Chemistry by Design"}
_OUTCOMES = {"gain": "Recovered", "loss": "Displaced", "other": "Neither matched"}
_Row = dict[str, Any]


def _summary(source: str, stats: _Row) -> str:
    n = stats["targets"]
    rows = []
    for arm, name in _ARMS.items():
        metrics = stats["arms"][arm]
        cells = "".join(
            f'<td>{x} <small>{x/n:.1%}</small></td>'
            for x in (metrics[f"top{k}"] for k in (1, 3, 5, 10))
        )
        rows.append(f'<tr class="{arm}"><th>{name}</th>{cells}<td>{metrics["mrr"]:.3f}</td></tr>')
    effects = []
    for arm in ("original", "retained"):
        test = stats[f"full_vs_{arm}"]
        effects.append(
            f'<p>Full support vs {_ARMS[arm].lower()} &nbsp; '
            f'<b class="gain">+{test["gains"]} recovered</b> &nbsp; '
            f'<b class="loss">−{test["losses"]} displaced</b> &nbsp; '
            f'{test["ties"]} tied &nbsp; · &nbsp; p = {test["exact_p"]:.4g}</p>'
        )
    return f"""
    <section data-source="{escape(source)}" {'hidden' if source else ''}>
    <div class="facts"><div><strong>{n}</strong> targets</div>
    <div><strong>{stats['targets_with_candidates']}</strong> with proposals</div>
    <div><strong>{n-stats['out_of_list']}</strong> with the reported set in the list</div>
    <div><strong>{stats['out_of_list']}</strong> beyond reranking</div></div>
    <div class="scroll"><table><thead><tr><th>Selection rule</th><th>Top 1</th><th>Top 3</th>
    <th>Top 5</th><th>Top 10</th><th>MRR</th></tr></thead><tbody>{''.join(rows)}</tbody></table></div>
    <p>Each column counts targets with the reported precursor set in the first <i>k</i> places
    out of all {n} targets. Misses score zero in mean reciprocal rank (MRR).</p>
    <p>{stats['count_mismatch']} of {stats['proposals']} proposals use a different number
    of contributing molecules from every usable linked example. This affects
    {stats['first_count_mismatch']} original first choices.</p>
    {''.join(effects)}
    </section>"""


def _diagram(smiles: str, drawings: dict[str, str]) -> str:
    if smiles not in drawings:
        molecule = Chem.MolFromSmiles(smiles)
        if molecule is None:
            raise ValueError(f"Unable to draw structure {smiles}")
        draw = rdMolDraw2D.MolDraw2DSVG(600, 244)
        draw.drawOptions().includeMetadata = False
        draw.DrawMolecule(molecule)
        draw.FinishDrawing()
        drawings[smiles] = b64encode(draw.GetDrawingText().encode()).decode("ascii")
    return f'<button class="mol" title="Enlarge structure"><img alt="{escape(smiles)}"></button>'


def _choice(
    case: _Row, result: _Row, arm: str, evidence: _Row, drawings: dict[str, str],
) -> str:
    position = result["orders"][arm][0]
    choice = case["candidates"][position]
    details = result["details"][position]
    # The original ranking did not score against a single paired witness.
    pool = "retained" if arm == "retained" else "full"
    best = details[pool]
    paired = " → ".join(f"{m['score']:.3f}" if m else "unavailable"
                        for m in (details["retained"], details["full"]))
    hit = '<b class="gain">Reported set</b>' if result["ranks"][arm] == 1 else "Different set"
    body = f"""<div class="choice"><h3>{_ARMS[arm]} <span>{hit}</span></h3>
    {_diagram(choice['precursors'], drawings)}
    <p>Similarity with retained → full support &nbsp; <b>{paired}</b></p>
    <details><summary>Original rank {position+1} · SMILES and template ID</summary>
    <code>{escape(choice['precursors'])}</code><code>{escape(choice['template_id'])}</code></details>
    <h4>Closest {'retained example' if pool == 'retained' else 'training observation'}
    {'· shown for context' if arm == 'original' else ''}</h4>"""
    if not best:
        return body + "<p>No comparable observation.</p></div>"
    rid = best["reaction_id"]
    record = evidence[rid]
    if record.get("source_transfer_blocked") or record.get("mode") == "all_inputs_fallback":
        raise ValueError(f"Excluded training observation {rid}")
    partners = " / ".join(f"{n:.3f}" for n in best["partner_similarities"])
    measurements = record.get("outcomes", [])
    totals = [v.get("value") for v in measurements if v.get("outcome_type") == "reported_yield_pct"]
    outcomes = [
        f"{v['outcome_type'].replace('_pct', '').replace('_', ' ')} {v['value']}"
        f"{'%' if v['outcome_type'].endswith('_pct') else ''}" for v in measurements
        if v.get("value") is not None and not (
            v["outcome_type"] == "reported_product_yield_pct" and v["value"] in totals
        )
    ]
    return body + f"""
    <p><b>{best['score']:.3f}</b> similarity &nbsp; · &nbsp; Product {best['product_similarity']:.3f}
    &nbsp; · &nbsp; Partners {partners}</p>
    <div class="reaction">{_diagram(record['precursors'], drawings)}<b>→</b>
    {_diagram(record['product'], drawings)}</div>
    <code>{escape(rid)}</code>
    <p>{escape(' · '.join(outcomes)) if outcomes else 'Outcome unavailable in this panel'}</p>
    <details><summary>Source details · {details['compared']} of {details['linked']} links comparable in full</summary>
    <code>{escape(record['precursors'])}&gt;&gt;{escape(record['product'])}</code>
    <code>{escape(record.get('reference') or 'No reference ID')}</code>
    {escape(record.get('citation') or '')}</details></div>"""


def _mismatches(case: _Row, row: _Row, drawings: dict[str, str]) -> str:
    missed = []
    for i, d in enumerate(row["details"]):
        if not d.get("count_mismatch"):
            continue
        choice = case["candidates"][i]
        counts = ", ".join(f"{n} ({count} rows)" for n, count in d["observed_counts"].items())
        missed.append(f"""<div class="choice"><h3>Original rank {i+1}</h3>
        {_diagram(choice['precursors'], drawings)}
        <p>Proposed input count {d['precursor_count']} · Linked input counts {escape(counts)}</p>
        <details><summary>SMILES and template ID</summary><code>{escape(choice['precursors'])}</code>
        <code>{escape(choice['template_id'])}</code></details></div>""")
    if not missed:
        return ""
    return f"""<template data-source="{escape(case['source'])}" data-arm="mismatch" data-kind="gap"
    data-id="{escape(case['id'])}"><article><h3>Target</h3>{_diagram(case['target'], drawings)}
    <p>No linked observation has the proposed number of contributing molecules. Check whether
    the proposal uses a ring closure where the sources joined separate reactants. The pilot leaves
    these ranks unchanged. This gap alone cannot rule out a reaction.</p>
    <div class="two">{''.join(missed)}</div></article></template>"""


def _changed(case: _Row, row: _Row, evidence: _Row, drawings: dict[str, str]) -> str:
    cards = []
    for arm in ("original", "retained"):
        if row["orders"][arm][:1] == row["orders"]["full"][:1]:
            continue
        before, after = row["ranks"][arm], row["ranks"]["full"]
        kind = "gain" if after == 1 else "loss" if before == 1 else "other"
        change = f"{before} → {after}" if before else "absent from list"
        rid, source = escape(case["id"]), case["source"]
        cards.append(f"""
        <template data-source="{escape(source)}" data-arm="{arm}" data-kind="{kind}" data-id="{rid}">
        <article><header><b class="{kind}">{_OUTCOMES[kind]}</b>
        <span>Reported rank &nbsp; {change}</span><span>{escape(_SOURCES.get(source, source))}</span></header>
        <details><summary>{rid}</summary><code>{escape(case['reference'])}</code>
        <code>{escape(case['expected'])}&gt;&gt;{escape(case['target'])}</code></details>
        <div class="two"><div><h3>Target</h3>{_diagram(case['target'], drawings)}</div>
        <div><h3>Reported precursors</h3>{_diagram(case['expected'], drawings)}</div></div>
        <div class="two">{_choice(case, row, arm, evidence, drawings)}
        {_choice(case, row, 'full', evidence, drawings)}</div></article></template>""")
    return "".join(cards)


def render(folder: Path) -> Path:
    """Write a self-contained HTML page. Verify its bindings to the scored panel."""
    summary = json.loads((folder / "summary.json").read_bytes())
    hard = "evidence_mapped.json" in summary["inputs"]
    name = "evidence_mapped.json" if hard else "evidence.json"
    for path in ("cases.json", name):
        if file_sha256(folder / path) != summary["inputs"][path]:
            raise ValueError(f"Changed report input {path}")
    evidence = json.loads((folder / name).read_bytes())
    if summary.get("assays_sha256"):
        if file_sha256(folder / "assays.json") != summary["assays_sha256"]:
            raise ValueError("Changed report input assays.json")
        add_assays(folder, evidence)
    cases = json.loads((folder / "cases.json").read_bytes())
    if summary.get("comparison_sha256") and file_sha256(folder / "comparison.json") != summary["comparison_sha256"]:
        raise ValueError("Changed comparison record")
    results = json.loads((folder / "comparison.json").read_bytes())
    if summarize(results) != summary["all"]:
        raise ValueError("Comparison does not match the panel summary")
    drawings: dict[str, str] = {}
    cards = []
    for case, row in zip(cases, results, strict=True):
        if (case["id"], case["source"]) != (row["id"], row["source"]):
            raise ValueError("Comparison row and target differ")
        cards.append(_changed(case, row, evidence, drawings))
        cards.append(_mismatches(case, row, drawings))
    sources = summary["by_source"]
    options = "".join(f'<option value="{escape(s)}">{escape(_SOURCES.get(s, s))}</option>'
                      for s in sources) if len(sources) > 1 else ""
    sections = _summary("", summary["all"]) + "".join(_summary(k, v) for k, v in sources.items() if options)
    title = "Chemistry by Design replay" if hard else "Literature and patent study"
    note = json.loads((folder / "audit.json").read_bytes())["note"] if hard else ""
    output = folder / "review.html"
    data = json.dumps(drawings).replace("<", r"\u003c")
    output.write_text(f"""<!doctype html><html lang="en"><meta charset="utf-8">
    <meta name="viewport" content="width=device-width, initial-scale=1">
    <title>{title} · Single-step selection</title><style>{_STYLE}</style>
    <main><header><h4>Retro POC &nbsp; / &nbsp; Single-step selection &nbsp; / &nbsp; Development</h4>
    <select aria-label="Source" id="source" {'' if options else 'hidden'}>
    <option value="">All sources</option>{options}</select></header>
    <h1>{title}</h1>
    <p>Can a closer training example help recover the reported starting materials?
    Each method reorders the same proposals. A different choice can still be chemically plausible.</p>
    {sections}
    <details><summary>How to read this study</summary>
    <p>The retained rule uses up to eight examples per template. Full support searches all comparable
    linked observations. Both select the largest geometric mean of Morgan similarities for the product
    and its one-to-one matched precursors from one observation. Product only ignores partner similarity.
    Unscored proposals and those with compatibility flags stay in their original slots.</p>
    <p>Exact recovery preserves stereochemistry. A gain or loss counts a change in rank-one recovery.
    The two-sided sign test uses only gains and losses. Ties include changes between two different
    unreported options. Missing outcomes do not show experimental success. No yield enters the ranking.</p>
    <code>{escape(summary['rule'])}</code></details>
    <h2>Changed first choices and evidence gaps</h2>
    <nav><select aria-label="Compare full support against" id="arm">
    <option value="original">Original → full</option><option value="retained">Retained → full</option>
    <option value="mismatch">Precursor count mismatch</option>
    </select><select aria-label="Decision change" id="kind"><option value="">All changes</option>
    <option value="gain">Recovered</option><option value="loss">Displaced</option>
    <option value="other">Neither matched</option></select>
    <button id="prev" aria-label="Previous case">←</button>
    <select id="jump" aria-label="Choose case"></select><button id="next" aria-label="Next case">→</button></nav>
    <div id="case" aria-live="polite"></div><footer>{escape(note)}</footer></main>
    <dialog aria-label="Enlarged structure"><form method="dialog"><button>Close</button></form>
    <img alt=""><code></code></dialog>
    {''.join(cards)}<script>const drawings = {data};{_SCRIPT}</script></html>""", encoding="utf-8")
    return output


_SCRIPT = """
const byId=id=>document.getElementById(id), jump=byId('jump');
const dialog=document.querySelector('dialog');
byId('case').onclick=e=>{
  const image=e.target.closest('.mol')?.querySelector('img');
  if (!image) return;
  dialog.querySelector('img').src=image.src;
  dialog.querySelector('code').textContent=image.alt;
  dialog.showModal();
};
let cases=[];
function display() {
  const i=jump.selectedIndex, slot=byId('case');
  byId('prev').disabled=i<=0;
  byId('next').disabled=i===cases.length-1;
  if(i<0){slot.textContent='No changed first choices for this filter.';return;}
  slot.replaceChildren(cases[i].content.cloneNode(true));
  slot.querySelectorAll('img').forEach(img=>img.src='data:image/svg+xml;base64,'+drawings[img.alt]);
}
function filter() {
  const s=byId('source').value,a=byId('arm').value,k=byId('kind').value;
  byId('kind').hidden=a==='mismatch';
  document.querySelectorAll('section').forEach(row=>row.hidden=row.dataset.source!==s);
  cases=[...document.querySelectorAll('template')].filter(({dataset:d})=>
    d.arm===a && (!s||d.source===s) && (a==='mismatch'||!k||d.kind===k));
  cases.sort((x,y)=>['gain','loss','other'].indexOf(x.dataset.kind)-['gain','loss','other'].indexOf(y.dataset.kind));
  jump.replaceChildren(...cases.map((c,i)=>new Option((i+1)+' / '+cases.length+' · '+c.dataset.id,i)));
  display();
}
for(const name of ['arm','source','kind']) byId(name).onchange=filter;
jump.onchange=display;
byId('prev').onclick=()=>{jump.selectedIndex--;display()};
byId('next').onclick=()=>{jump.selectedIndex++;display()};
filter();
"""

_STYLE = """
*{box-sizing:border-box}
body{margin:0;background:#f2f5f6;color:#15304a;font:16px/1.5 system-ui,sans-serif}
main{max-width:1130px;margin:auto;padding:28px 4vw 50px}
header,nav,.facts{display:flex;align-items:center;gap:12px;flex-wrap:wrap}
header,.facts{justify-content:space-between}
h1,h2,h3,h4,p{margin:10px 0}
h1{font-size:clamp(28px,4vw,40px);line-height:1.15;letter-spacing:-.04em}
h2{margin-top:32px}
h3{font-size:17px} h3 span{float:right;font-weight:400;font-size:14px}
h4{font-size:13px;text-transform:uppercase;letter-spacing:.07em;color:#527088}
section,article,.choice{padding:18px;border:1px solid #d6e0e6;border-radius:12px;background:white;margin:16px 0}
.facts{padding-bottom:18px;color:#42586c}.facts strong{display:block;color:#173b57;font-size:27px}
.scroll{overflow:auto}table{width:100%;border-collapse:collapse;white-space:nowrap;font-variant-numeric:tabular-nums}
th,td{text-align:right;border-top:1px solid #e6eaed;padding:9px}
th:first-child{text-align:left}small{color:#516a7b}
tr.full{background:#e2f5ef;font-weight:bold}
.gain{color:#00725e}.loss{color:#ab3927}.other{color:#536b7d}
p,details,footer{font-size:14px;color:#435768}details,code{overflow-wrap:anywhere}
code{display:block;font:13px/1.5 Consolas,monospace;margin:7px 0}
summary,button,select{cursor:pointer}summary{color:#185883}
nav{margin:12px 0}button,select{font:inherit;padding:7px 12px;border:1px solid #b5c7d1;
border-radius:7px;background:white;color:#15304a;min-width:0;max-width:100%}
button:disabled{opacity:.45}#jump{flex:1;max-width:340px}
.two,.reaction{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:16px}
.reaction{grid-template-columns:minmax(0,1fr) auto minmax(0,1fr);align-items:center;gap:2px}
img,.mol{display:block;width:100%;height:auto}.choice{margin-bottom:0}
.mol{border:none;cursor:zoom-in;padding:0}
dialog{width:min(96vw,1040px);border:0;border-radius:12px}dialog::backdrop{background:#142c44bf}
.choice h4{margin-top:18px;border-top:1px solid #dae3e9;padding-top:13px}
@media(max-width:730px){.two{grid-template-columns:1fr}#jump{flex-basis:50%}section,article,.choice{padding:12px}
.reaction{grid-template-columns:1fr}.reaction b{text-align:center;transform:rotate(90deg)}}
"""
