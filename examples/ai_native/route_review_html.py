"""Create a self-contained, masked route comparison from a reviewer packet."""

from __future__ import annotations

import argparse
import csv
from html import escape
import json
from pathlib import Path
import re
from typing import Any

from rdkit import Chem
from rdkit.Chem import Draw, rdChemReactions

_CASE = re.compile(r"^## (R\d+)[ \t]*$", re.MULTILINE)
_SIDE = re.compile(r"^### (R\d+) · ([XYZ])[ \t]*$", re.MULTILINE)
_ROUTE = re.compile(r"^#{1,4}\s+Route\s+([123])\b(.*)$", re.IGNORECASE | re.MULTILINE)
_STEP = re.compile(r"^\s*(?:(?:[-*]|\d+[.)])\s+)?\x60*([^\s>|]+>>[^\s>|]+)\x60*(?:\s*\|\s*(.*))?$")
_FIELDS = (
    "packet", "case_id", "side", "willing_to_try", "source_verified", "critical_misattribution",
    "strategy", "alternative_strategies", "source_locator", "reason",
)


def _svg(structure: str) -> str:
    """Draw the exact submitted graph or reaction without interpreting bond changes."""
    params = Chem.SmilesParserParams()
    params.parseName = False

    def molecule(smiles: str) -> Chem.Mol:
        mol = Chem.MolFromSmiles(smiles, params)
        if mol is None or not 1 <= mol.GetNumAtoms() <= 300:
            raise ValueError("Invalid or oversized structure")
        return mol

    if ">>" in structure:
        substrates, product = structure.split(">>")
        reaction = rdChemReactions.ChemicalReaction()
        for part in substrates.split("."):
            reaction.AddReactantTemplate(molecule(part))
        reaction.AddProductTemplate(molecule(product))
        svg = Draw.ReactionToImage(reaction, subImgSize=(260, 165), useSVG=True)
    else:
        drawer = Draw.rdMolDraw2D.MolDraw2DSVG(425, 135)
        drawer.DrawMolecule(molecule(structure))
        drawer.FinishDrawing()
        svg = drawer.GetDrawingText()
    return svg[svg.index("<svg"):]


def _drawing(structure: str, title: str) -> str:
    """Preserve unreadable proposals for review rather than silently dropping a step."""
    try:
        svg = _svg(structure)
    except (ValueError, RuntimeError, OverflowError):
        return f'<p class="warning">Unable to draw {escape(title)}. Check the original SMILES.</p>'
    return f'<button type="button" class="diagram" aria-label="Enlarge {escape(title)}">{svg}</button>'


def _route(markdown: Any, text: str, title: str) -> str:
    steps, notes = [], []
    for line in text.splitlines():
        match = _STEP.fullmatch(line.strip())
        if not match:
            notes.append(line)
            continue
        structure, conditions = (part.strip(" \x60") for part in match.groups(""))
        label = f"Step {len(steps) + 1}"
        steps.append(
            f'<figure><figcaption><b>{label}</b> {escape(conditions)}</figcaption>'
            + _drawing(structure, f"{title} · {label}")
            + f'<details><summary>SMILES</summary><code>{escape(structure)}</code></details></figure>'
        )
    if not steps:
        steps.append('<p class="warning">No formatted steps found. Check the submission below.</p>')
    return "".join(steps) + markdown.render("\n".join(notes))


def _form(index: int, title: str) -> str:
    return f'<fieldset data-index="{index}"><legend>{title} · Preferred route</legend>' + "".join(
        f'<label>{label}<select name="{key}"><option value="">Choose</option>'
        '<option>yes</option><option>no</option><option>unknown</option></select></label>'
        for key, label in (
            ("willing_to_try", "Would you try this route first?"),
            ("source_verified", "Did you verify its support?"),
            ("critical_misattribution", "Is evidence critically misattributed?"),
        )
    ) + """
    <label>Accepted first strategy<input name="strategy" placeholder="A, or blank if rejected"></label>
    <label>Distinct acceptable alternatives<input name="alternative_strategies" placeholder="B,C or blank"></label>
    <label>Source locator<input name="source_locator" placeholder="Publication and specific example"></label>
    <label>Reason<textarea name="reason" rows="5" placeholder="Decisive evidence, risks and gaps"></textarea></label>
    </fieldset>"""


def _submission(markdown: Any, text: str, title: str, index: int | None) -> str:
    sections = _ROUTE.split(text)
    intro, routes, tabs = sections[0], [], []
    for i in range(1, len(sections), 3):
        rank, heading, body = sections[i:i + 3]
        selected = 'aria-pressed="true"' if not routes else 'aria-pressed="false"'
        tabs.append(f'<button {selected} data-rank="{len(routes)}">Route {rank}</button>')
        content = _route(markdown, heading + "\n" + body, f"{title} · Route {rank}")
        routes.append(f'<div class="route"{"" if not routes else " hidden"}>{content}</div>')
    if not routes:
        routes.append(_route(markdown, intro, title) if index is not None else markdown.render(intro))
        intro = ""
    return (
        f'<article><h3>{title}</h3><div class="schemes"><nav>{"".join(tabs)}</nav>'
        + markdown.render(intro) + "".join(routes)
        + '</div><div class="original">' + markdown.render(text)
        + '<details><summary>Original text</summary><pre>' + escape(text) + "</pre></details></div>"
        + (_form(index, title) if index is not None else '<p class="absent">No review row.</p>')
        + "</article>"
    )


def render_review(directory: Path) -> None:
    """Render review.html from masked answers.md and an unfilled form.csv only."""
    from markdown_it import MarkdownIt

    md = MarkdownIt("commonmark", {"html": False, "breaks": True}).disable("image")
    md.validateLink = lambda url: url.lower().startswith(("https://", "http://"))
    with (directory / "form.csv").open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        if tuple(reader.fieldnames or ()) != _FIELDS:
            raise ValueError("Unexpected review form fields")
        rows = list(reader)
    indices = {}
    for i, row in enumerate(rows):
        if (None in row or None in row.values() or any(row[k] for k in _FIELDS[3:])
                or not row["packet"] or row["packet"] != rows[0]["packet"]):
            raise ValueError("Expected a single blank review form")
        pair = row["case_id"], row["side"].upper()
        if pair in indices:
            raise ValueError("Duplicate review form row")
        indices[pair] = i
    blocks = _CASE.split((directory / "answers.md").read_text("utf-8-sig"))
    pages = {}
    for i in range(1, len(blocks), 2):
        case, content = blocks[i:i + 2]
        sections = _SIDE.split(content)
        target = re.search(r"Target \x60([^\x60\n]+)\x60", sections[0])
        if not target or case in pages or len(sections) != 10:
            raise ValueError(f"Malformed case {case}")
        smiles = target[1]
        entries = {}
        for j in range(1, len(sections), 3):
            key, side, answer = sections[j:j + 3]
            if key != case or side in entries:
                raise ValueError(f"Mismatched submission {case} {side}")
            index = indices.pop((key, side), None)
            if (index is None) != (answer.strip() == "No submission by the deadline."):
                raise ValueError(f"Unmatched review form row for {case} {side}")
            entries[side] = _submission(md, answer, f"{case} · {side}", index)
        grid = "".join(entries[side] for side in "XYZ")
        pages[case] = (
            f'<section id="{case}"{"" if not pages else " hidden"}><div class="target">'
            f'<div><h2>{case} · Target</h2><code>{escape(smiles)}</code></div>'
            + _drawing(smiles, f"{case} target")
            + f'</div><div class="grid">{grid}</div></section>'
        )
    if not pages or indices:
        raise ValueError("Empty packet or unmatched review form rows")
    options = "".join(f"<option>{key}</option>" for key in pages)
    data = json.dumps([_FIELDS, rows], ensure_ascii=True).replace("<", r"\u003c")
    html = (
        _HEAD.replace("CASE_OPTIONS", options)
        + md.render(blocks[0]) + "</details>" + "".join(pages.values())
        + "</main><script>const [columns,rows]=" + data + ";\n" + _SCRIPT + "</script></body></html>"
    )
    html = html.replace('<a href=', '<a target="_blank" rel="noopener noreferrer" href=')
    (directory / "review.html").write_text(html, encoding="utf-8")


_HEAD = """<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="referrer" content="no-referrer">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'">
<title>Route comparison · Independent review</title>
<style>
*{box-sizing:border-box}
[hidden],.original,fieldset,.absent,.tips{display:none!important}
body{margin:0;color:#16363c;background:#eef3f3;font:16px/1.5 Segoe UI,Arial,sans-serif}
header{background:#11343a;color:white;padding:11px 3%;position:sticky;top:0;z-index:2;display:flex;
align-items:center;justify-content:space-between;gap:12px;flex-wrap:wrap}
main{width:95%;max-width:2020px;margin:12px auto 36px}
h1,h2,h3{font-size:20px;margin:0;line-height:1.35}
nav{display:flex;align-items:center;flex-wrap:wrap;gap:5px}
button,input,textarea,select{font:inherit;border:1px solid #b6ccca;border-radius:6px;padding:8px;
background:white;color:#16363c;max-width:100%}
button,select{cursor:pointer}button{font-size:14px;font-weight:600;line-height:1.3}
button:disabled{opacity:.45;cursor:default}
button:not(:disabled):hover,button:focus-visible,summary:focus-visible{outline:2px solid #229b80;outline-offset:1px}
header select,header button{background:#204b52;border-color:#41666a;color:white}
button[aria-pressed=true],#export{color:#0a3b33;background:#b9efda;border-color:#76c2aa}
#progress{font-size:13px;color:#dcf4f3}
.guide,.target,article{background:white;border:1px solid #d2e0df;border-radius:12px;padding:14px 18px}
.guide{margin:12px 0;padding:10px 18px}
summary,a{color:#046d64;cursor:pointer;font-weight:600;overflow-wrap:anywhere}
code,pre{font:14px/1.4 Consolas,monospace;white-space:pre-wrap;overflow-wrap:anywhere;color:#225459}
.target{display:flex;align-items:center;justify-content:space-between;gap:10px;margin-bottom:12px;padding:4px 18px}
.target h2{margin-bottom:5px}.target .diagram{max-width:380px}
.grid{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:12px}
article{min-width:0;overflow-wrap:anywhere}
article h3{margin:4px 0 12px;color:#14635a}article p{margin:10px 0}
article nav{margin-bottom:13px}
article ul,article ol{padding-left:22px}
figure{margin:12px 0 18px;border-bottom:1px solid #dce5e4;padding-bottom:8px;break-inside:avoid}
figcaption{background:#edf5f2;padding:7px 10px;border-radius:6px;font-size:14px}
figcaption b{color:#12554b;margin-right:8px}
figure details{font-size:13px}
.diagram{display:block;width:100%;padding:0;border:0;cursor:zoom-in}
svg{display:block;width:100%;height:auto}
dialog{border:0;border-radius:13px;max-width:95vw;width:1200px}
dialog::backdrop{background:#0b242ad4}
dialog svg{max-height:72vh}
dialog nav{justify-content:space-between;color:#16363c}
.warning{color:#8e3617}
legend,.tips{font-weight:600;color:#145850}
fieldset{padding:10px 0;border:0;margin:0;min-width:0}
label{display:flex;flex-direction:column;gap:3px;margin:8px 0;font-size:15px}
label:has(select){flex-direction:row;align-items:center;justify-content:space-between}
input,textarea{width:100%}
body[data-view=original] .schemes,body[data-view=score] .schemes{display:none}
body[data-view=original] .original,body[data-view=score] :is(fieldset,.absent,.tips){display:block!important}
@media(max-width:1020px){
  header{position:static}.grid{grid-template-columns:1fr}.target{flex-wrap:wrap;padding:16px}
}
@media print{
  header,.guide,nav,fieldset,.tips,dialog{display:none!important}
  section[hidden],.route[hidden],body[data-view] .schemes{display:block!important}
  body[data-view] .original{display:none!important}
  section{break-before:page}.grid{grid-template-columns:1fr 1fr 1fr}
  body{font-size:10pt;background:white}article{padding:6px}
}
</style></head>
<body data-view="schemes">
<header>
<h1>Route comparison</h1>
<nav aria-label="Target">
<button id="back" aria-label="Previous target">←</button>
<select id="case" aria-label="Current target">CASE_OPTIONS</select>
<button id="next" aria-label="Next target">→</button>
</nav>
<nav aria-label="View">
<button data-view="schemes" aria-pressed="true">Steps</button>
<button data-view="original" aria-pressed="false">Full answers</button>
<button data-view="score" aria-pressed="false">Assess</button>
</nav>
<span id="progress" aria-live="polite"></span>
<button id="export">Export review CSV</button>
</header>
<dialog id="zoom"><nav><b></b><button id="close">Close</button></nav><div></div></dialog>
<main>
<div>Choose a route in each column. Select a drawing to enlarge it. Entries stay on this page only.
Export your CSV before closing.</div>
<p class="tips">Judge each preferred route independently. Reuse a letter for the same key strategy on this target.
Record additional credible strategies once each. Ignore cosmetic changes.</p>
<details class="guide"><summary>Review criteria and instructions</summary>
"""

_SCRIPT = r"""
const $ = id => document.getElementById(id);
const chooser = $('case');
function showCase() {
  for (const section of document.querySelectorAll('section')) section.hidden = section.id !== chooser.value;
  $('back').disabled = chooser.selectedIndex === 0;
  $('next').disabled = chooser.selectedIndex === chooser.length - 1;
  window.scrollTo(0, 0);
}
chooser.onchange = showCase;
$('back').onclick = () => {chooser.selectedIndex--; showCase()};
$('next').onclick = () => {chooser.selectedIndex++; showCase()};
showCase();
for (const tab of document.querySelectorAll('button[data-view]')) {
  tab.onclick = () => {
    document.body.dataset.view = tab.dataset.view;
    for (const other of tab.parentElement.children) other.setAttribute('aria-pressed', other === tab);
    window.scrollTo(0, 0);
  };
}
for (const tab of document.querySelectorAll('button[data-rank]')) {
  tab.onclick = () => {
    for (const other of tab.parentElement.children) other.setAttribute('aria-pressed', other === tab);
    tab.closest('article').querySelectorAll('.route').forEach((box,i) => box.hidden = i !== +tab.dataset.rank);
  };
}
const zoom = $('zoom');
for (const button of document.querySelectorAll('.diagram')) {
  button.onclick = () => {
    zoom.querySelector('b').textContent = button.getAttribute('aria-label').replace(/^Enlarge /,'');
    zoom.querySelector('div').replaceChildren(button.querySelector('svg').cloneNode(true));
    zoom.showModal();
  };
}
$('close').onclick = () => zoom.close();
const forms = [...document.querySelectorAll('fieldset')];
function progress() {
  const count = forms.filter(f => [...f.elements].some(e => e.value.trim())).length;
  $('progress').textContent = count + ' of ' + rows.length + ' started';
}
function formCSV() {
  const quote = value => '"' + value.replaceAll('"','""') + '"';
  const data = rows.map(r => ({...r}));
  for (const form of forms) {
    for (const field of form.elements) {
      let value = field.value.trim();
      if (['strategy','alternative_strategies'].includes(field.name)) value = value.toUpperCase().replace(/\s*,\s*/g,',');
      data[form.dataset.index][field.name] = value.replace(/^([=+\-@])/,"'$1");
    }
  }
  return '\ufeff' + [columns.join(','),...data.map(r=>columns.map(c=>quote(r[c])).join(','))].join('\r\n') + '\r\n';
}
let dirty = false;
for (const form of forms) form.oninput = () => {dirty = true; progress()};
progress();
window.onbeforeunload = event => {
  if (dirty) {event.preventDefault(); event.returnValue = true}
};
$('export').onclick = () => {
  const link = document.createElement('a');
  link.href = URL.createObjectURL(new Blob([formCSV()], {type:'text/csv;charset=utf-8'}));
  link.download = 'adjudicated.csv';
  link.click();
  dirty = false;
  setTimeout(()=>URL.revokeObjectURL(link.href),10000);
};
"""

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Directory holding masked answers.md and blank form.csv")
    render_review(parser.parse_args().directory)
