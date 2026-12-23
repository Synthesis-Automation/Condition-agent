// Draw only local RDKit images. Proposed conditions and titles are plain text.
import { $, el, button, picture, modal, copyButton, loading } from './ui.js';

const targetStatus = {
  exact: 'Exact target',
  mismatch: 'Target mismatch',
  more_specific_stereo: 'Product adds stereochemistry',
  unavailable: 'Target comparison unavailable',
};

// Reopening a thread and exporting it can request the same expensive stereo check.
// Keep only recent checks in this tab, including any requests still in progress.
const recent = new Map();
function check(api, product, text, pasted) {
  const key = JSON.stringify([product, text, pasted]);
  if (!recent.has(key)) {
    if (recent.size >= 4) recent.delete(recent.keys().next().value);
    const request = api('routes', { product, text, pasted });
    recent.set(key, request);
    request.catch(() => {
      if (recent.get(key) === request) recent.delete(key);
    });
  }
  return recent.get(key);
}

function diagram(route) {
  const { report } = route;
  const uncertain = route.steps.some(s => s.stereo && !s.stereo.status.endsWith('_retained'));
  const clear = report.status === 'no_findings' && !uncertain;
  const summary = report.status === 'invalid' ? 'Invalid step'
    : clear ? 'No structural flags' : 'Review needed';
  const panel = el('section', 'route-panel',
    el('div', 'route-head', el('h3', '', route.title),
      el('span', clear ? 'pill' : 'warning',
        summary + ' · ' + (targetStatus[report.target_match] || report.target_match))));
  for (const [k, step] of route.steps.entries()) {
    const n = k + 1;
    const label = 'Step ' + n;
    const card = el('div', 'route-step', el('div', 'route-label', el('b', '', label),
      el('span', '', step.conditions || 'Conditions unspecified')));
    if (step.svg) {
      const expand = button('', '', () => {
        modal(route.title + ' · ' + label, 'large').append(picture(step.svg, step.smiles),
          el('p', '', step.conditions), el('pre', '', step.smiles), copyButton(step.smiles, 'Copy reaction'));
      }, 'route-image', 'Enlarge ' + label);
      expand.append(picture(step.svg, step.smiles));
      card.append(expand);
    } else {
      card.append(el('pre', '', step.smiles), el('p', 'warning', step.drawing_error || 'Cannot draw this step.'));
    }
    const meta = step.depends_on.length ? 'Uses step ' + step.depends_on.join(', ') :
      report.steps[k].products.length ? 'Starting inputs' : 'Invalid input';
    card.append(el('details', 'route-raw',
      el('summary', '', meta + ' · Reaction SMILES'), el('pre', '', step.smiles),
      copyButton(step.smiles, 'Copy reaction')));
    for (const issue of report.findings.filter(f => f.step === n))
      card.append(el('p', 'warning', issue.message));
    if (step.stereo) {
      const { status, correspondence } = step.stereo;
      card.append(el('p', status.endsWith('_retained') ? 'hint' : 'warning',
        'Stereo · ' + status.replaceAll('_', ' ') + ' · ' + correspondence.replaceAll('_', ' ')));
    }
    panel.append(card);
  }
  for (const issue of report.findings.filter(f => !f.step)) panel.append(el('p', 'warning', issue.message));
  panel.append(el('p', 'hint', 'Checks cover structures, intermediate handoffs and target identity. ' +
    'Unmapped stereochemical changes can go undetected. Review selectivity and feasibility separately.'));
  return panel;
}

export async function displayRoutes(node, product, text, api, pasted = false) {
  const box = el('div', 'route-output', loading('Checking proposed steps…'));
  node.append(box);
  try {
    const { routes } = await check(api, product, text, pasted);
    if (!node.isConnected) return;
    if (!routes.length) throw new Error('No forward steps found. Use reactants>>product | conditions.');
    const blocks = node.querySelectorAll('pre > code.language-route');
    if (blocks.length && blocks.length === routes.length) {
      blocks.forEach((code, index) => {
        const original = code.parentElement;
        const heading = original.previousElementSibling;
        if (heading?.matches('h1,h2,h3,h4,h5,h6') && heading.textContent === routes[index].title)
          heading.remove();
        original.replaceWith(diagram(routes[index]));
      });
      box.remove();
    } else box.replaceChildren(...routes.map(diagram));
  } catch (error) {
    box.replaceChildren(el('p', 'warning', error.message));
  }
}

export function manualRoutes(item, api, save) {
  const section = $('manual-routes');
  section.replaceChildren();
  section.hidden = !item.product;
  if (!item.product) return;
  const output = el('div');
  const input = el('textarea', 'mono');
  input.value = item.routeText || '';
  input.rows = 7;
  input.maxLength = 150000;
  input.placeholder = '## Route 1\nCCO>>CC=O | oxidation\nCC=O>>CC(=O)O | oxidation';
  const editor = el('details', 'route-editor', el('summary', '', 'Check a pasted route'),
    el('label', '', 'Forward reactions', input),
    el('p', 'hint', 'One reactants>>product | conditions line per step. Separate alternatives with ## Route headings. Checked routes stay in this chat.'),
    el('div', 'actions',
      button('Draw and check', 'check', () => {
        item.routeText = input.value.trim();
        output.replaceChildren();
        if (!item.routeText) output.append(el('p', 'warning', 'Paste at least one step.'));
        else displayRoutes(output, item.product, item.routeText, api, true);
        save();
      }, 'secondary'),
      button('Clear', '', () => {
        input.value = '';
        item.routeText = '';
        output.replaceChildren();
        save();
      })), output);
  section.append(editor);
  if (item.routeText) {
    editor.addEventListener('toggle', () => {
      if (editor.open && !output.hasChildNodes() && item.routeText)
        displayRoutes(output, item.product, item.routeText, api, true);
    });
  }
}

export async function routeExport(item, api) {
  const entries = item.messages.slice(item.structureStart || 0)
    .filter(m => m.role === 'assistant' && m.text.includes('>'));
  const checks = [];
  if (item.routeText) entries.unshift({ text: item.routeText, job: 'pasted' });
  for (const { text, job } of entries) {
    try {
      const { routes } = await check(api, item.product, text, job === 'pasted');
      for (const route of routes)
        checks.push({ job, title: route.title, report: route.report,
          conditions: route.steps.map(s => s.conditions), stereo: route.steps.map(s => s.stereo) });
    } catch (error) {
      checks.push({ job, error: error.message });
    }
  }
  return checks;
}
