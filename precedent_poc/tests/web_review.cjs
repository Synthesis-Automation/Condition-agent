// The registry and UI are real. Intercept every review write and use a small in-memory queue.
const { chromium, expect } = require('../../web/reaction_recommender/node_modules/@playwright/test');
const assert = require('node:assert/strict');

async function run(browser) {
  const page = await browser.newPage({ viewport: { width: 1366, height: 900 }, serviceWorkers: 'block' });
  page.setDefaultTimeout(45000);
  const at = selector => page.locator(selector);
  const dialog = at('#reagent-dialog');
  const root = at('#reagent-page');
  const input = name => root.locator('[name="' + name + '"]');
  const action = name => root.getByRole('button', { name, exact: true });
  const tab = tool => dialog.locator('button[data-tool=' + tool + ']').click();
  const base = 'http://127.0.0.1:' + (Number(process.env.PILOT_PORT) || 8017);
  const errors = [], decisions = [];
  const shot = async name => {
    if (process.env.PILOT_TEST_SHOTS)
      await page.screenshot({ path: process.env.PILOT_TEST_SHOTS + '/' + name + '.png' });
  };
  const fits = async width => {
    await page.setViewportSize({ width, height: 845 });
    for (const selector of ['#reagent-dialog', '#reagent-page', '.rv-list', '.rv-detail']) {
      if (!await at(selector).count()) continue;
      const excess = await at(selector).evaluate(node => node.scrollWidth - node.clientWidth);
      assert.ok(excess <= 2, selector + ' overflows by ' + excess + ' at ' + width);
    }
    assert.ok(await at('.rv-choice').evaluateAll(nodes => nodes.every(node =>
      node.scrollHeight <= node.clientHeight + 2)), 'Review labels overlap at ' + width);
  };
  page.on('pageerror', err => errors.push(err.message));
  await page.route('**/api/workspace', async route => {
    const response = await route.fetch();
    const config = await response.json();
    if (!config.agent) {
      config.agent = true;
      config.models = [{ id: 'offline', label: 'Offline', reasoning_efforts: [] }];
    }
    await route.fulfill({ response, json: config });
  });
  await page.route('**/api/turn**', route => {
    errors.push('Unexpected model request');
    return route.abort();
  });
  let ready = true, conflict = false;
  const scope = 'roche-v2.1', role = 'Ligand';
  const target = { name: 'XPhos', substance_id: 'cas:564483-18-7', cas: '564483-18-7' };
  const lead = { supplier: 'Demo supplier', supplier_record_id: 'L-33',
    source_url: 'https://example.com/lead', snapshot_date: '2026-01-02' };
  const proposal = { supplier: 'Proposed supplier', code: 'P-1', name: target.name, form: 'substance',
    details: 'Demo only', url: 'https://example.com/proposal', as_of: '2026-01-01', cas: target.cas };
  const item = (id, kind, props = {}) => ({ id, kind, state: 'pending', scope, role, label: id, occurrences: 10,
    parents: 3, examples: ['DEMO:1:A1'], identifiers: [{ identifier_type: 'name', value: id }],
    status: 'unresolved', substance_id: '', name: '', candidates: [], warnings: [], offers: [], conflicts: [],
    decision: null, in_panel: false, ...props });
  const items = [
    item('Demo alias', 'name', { mapping_scope: 'expanded-conditions/hitea' }),
    item('Demo alternatives', 'name', { status: 'ambiguous', candidates: [target] }),
    item('Demo conflict', 'conflict', { conflicts: [{ supplier: 'Demo', code: 'C-1', url: 'https://example.com/c',
      conflict: 'Conflicting supplier CAS', conflict_url: 'https://example.com/c2' }] }),
    item('Demo ID', 'identifier', { warnings: ['CHARGED_FRAGMENT_CHECK_WHOLE_FORM'] }),
    item('Demo product', 'product', { ...target, in_panel: true, offers: [lead], proposed_product: proposal }),
    item('Demo covered', 'covered', { ...target, in_panel: true, state: 'accepted' }),
    ...Array.from({ length: 5 }, (_, i) => item('Extra ' + i, 'name')),
  ];
  const revision = () => 'test-revision-' + decisions.length;
  // Never send a decision beyond the browser, even if a test assertion fails.
  await page.route('**/api/reagents/**', async route => {
    const request = route.request();
    const tool = new URL(request.url()).pathname.split('/').pop();
    const body = request.postDataJSON();
    const send = (json, status = 200) => route.fulfill({ json, status });
    if (tool === 'coverage') return send({ ready, revision: revision(), message: 'Test snapshot not prepared',
      sources: [{ scope, occurrences: 140, included: 110 }],
      fields: [{ scope, role, occurrences: 110, labels: 11, resolved: 80, components: 2, linked: 3, review: 28 }],
      totals: { pending: 10 - decisions.length, accepted: 0, rejected: 0, corrected: 0, materials: 2,
        linked: 1, proposed: 1, matched: 2, missing_graph: 0, with_any_evidence: 2 },
      panel: [{ role, materials: 2, linked: 1, proposed: 1, matched: 2, missing_graph: 0 }], catalog_size: 37,
      supplier_summary: { matched_ids: 1, distinct_ids: 5 }, proposals: 1 });
    if (tool === 'queue') {
      const matches = items.filter(i => (!body.state || body.state === i.state)
        && (!body.kind || (body.kind === 'panel' ? i.in_panel : body.kind === 'leads' ? i.offers.length
          : body.kind === 'proposals' ? i.proposed_product : body.kind === i.kind))
        && (!body.text || i.label.includes(body.text) || i.substance_id === body.text));
      return send({ revision: revision(), total: matches.length, items: matches.slice(body.offset, body.offset + body.limit) });
    }
    if (tool === 'decide') {
      if (conflict) return send({ detail: 'The queue has changed.' }, 409);
      const selected = items.find(i => i.id === body.id);
      if (!selected || body.revision !== revision()) return send({ detail: 'Outdated submission' }, 409);
      selected.state = { accept: 'accepted', reject: 'rejected', correct: 'corrected' }[body.verdict];
      selected.decision = body;
      decisions.push(body);
      return send({ revision: revision(), state: selected.state });
    }
    if (tool === 'lookup') {
      const response = await route.fetch();
      return send({ ...await response.json(), supplier_leads: [lead], pending_products: [proposal] });
    }
    if (['search', 'products'].includes(tool)) return route.continue();
    errors.push('Unexpected endpoint ' + tool);
    return route.abort();
  });
  await page.goto(base + '/#chat');
  await at('#question').fill('Keep this draft.');
  await at('#reagents').click();
  await expect(root).toContainText('Demo supplier', { timeout: 45000 });
  await action('Review proposed products').click();
  await expect(input('kind')).toHaveValue('proposals');
  await expect(input('text')).toHaveValue(target.substance_id);
  await expect(input('code')).toHaveValue('P-1');
  await at('#reagent-back').click();
  ready = false;
  await tab('coverage');
  await expect(root).toContainText('Test snapshot not prepared');
  ready = true;
  await action('Check again').click();
  await expect(root).toContainText('110 of 140');
  await expect(root).toContainText('2 panel materials have at least one source');
  await expect(root).toContainText('72.7%');
  await expect(root).toContainText('1 of 5 materials');
  for (const [label, kind] of [['Supplier leads · 1', 'leads'], ['Product proposals · 1', 'proposals']]) {
    await action(label).click();
    await expect(input('kind')).toHaveValue(kind);
    await expect(input('state')).toHaveValue('');
    await expect(at('.rv-choice')).toContainText(['XPhosDemo product']);
    await at('#reagent-back').click();
  }
  await tab('products');
  await action('Browse supplier leads').click();
  await expect(input('kind')).toHaveValue('leads');
  await expect(input('state')).toHaveValue('');
  await tab('coverage');
  await expect(root).toContainText('110 of 140');
  await shot('review-coverage');
  await fits(390);
  await fits(320);
  await action('Browse materials').click();
  await expect(at('.rv-choice')).toHaveCount(2);
  await expect(input('state')).toHaveValue('');
  await expect(input('supplier')).toHaveValue(proposal.supplier);
  await fits(320);
  await shot('review-product-mobile');
  await at('.rv-choice').last().click();
  await expect(input('verdict')).toHaveCount(0);
  await at('.rv-choice').first().click();
  await action('Use lead').click();
  await expect(input('code')).toHaveValue('L-33');
  await expect(input('url')).toHaveValue('');
  await expect(input('as_of')).toHaveValue('');
  await fits(1366);
  await tab('review');
  await expect(at('.rv-choice')).toHaveCount(8);
  await fits(320);
  await fits(1366);
  await action('Next').click();
  await expect(root).toContainText('9–10 of 10');
  await action('Previous').click();
  await expect(at('.rv-detail h3').first()).toHaveText('Demo alias');
  await shot('review-queue');
  await action('Check name in source').click();
  await expect(input('scope')).toHaveValue('expanded-conditions/hitea');
  await at('#reagent-back').click();
  await input('search_name').fill('XPhos');
  await input('search_name').press('Enter');
  const hit = at('.rv-match').filter({ hasText: target.substance_id }).first();
  await hit.getByText('Inspect').click();
  await expect(at('.rg-main h2')).toHaveText('XPhos');
  await at('#reagent-back').click();
  await hit.getByText('Use ID').click();
  await expect(input('substance_id')).toHaveValue(target.substance_id);
  const save = async verdict => {
    await input('verdict').selectOption(verdict);
    await input('reviewer').fill('Browser test');
    await input('evidence').fill('Synthetic test record');
    await action('Save decision').click();
  };
  await expect(input('verdict').locator('option[value=accept]')).toHaveCount(0);
  await save('correct');
  await expect(at('.rv-message')).toContainText('Demo alias · corrected');
  assert.equal(decisions[0].substance_id, target.substance_id);
  await input('kind').selectOption('conflict');
  await expect(at('.rv-detail')).toContainText('Conflicting supplier CAS');
  await expect(input('verdict').locator('option')).toHaveCount(2);
  await save('reject');
  await expect(at('.rv-message')).toContainText('Demo conflict · rejected');
  assert.equal(decisions[1].substance_id, undefined);
  await input('kind').selectOption('product');
  await expect(input('code')).toHaveValue('P-1');
  await input('code').fill('P-2');
  await save('correct');
  await expect(at('.rv-message')).toContainText('Demo product · corrected');
  assert.deepEqual(decisions[2].product, { ...proposal, code: 'P-2' });
  await input('state').selectOption('corrected');
  await expect(at('.rv-detail')).toContainText('Synthetic test record');
  await input('kind').selectOption('name');
  await expect(at('.rv-detail')).toContainText('Demo alternatives');
  await action('Use ID').click();
  await save('accept');
  await expect(at('.rv-message')).toContainText('Demo alternatives · accepted');
  await input('kind').selectOption('identifier');
  await expect(root).toContainText('Confirm the full material and counterions');
  conflict = true;
  await save('reject');
  await expect(root).toContainText('The queue has changed.');
  await expect(action('Save decision')).toBeDisabled();
  await action('Reload queue').click();
  await expect(action('Save decision')).toBeEnabled();
  await input('reviewer').fill('Do not copy this name');
  await input('evidence').fill('Private evidence');
  await action('Research in chat').click();
  await expect(dialog).toBeHidden();
  await expect(at('#question')).toHaveValue(/^Keep this draft\.\n\nResearch a candidate/);
  const draft = await at('#question').inputValue();
  assert.ok(draft.includes('"label":"Demo ID"'));
  assert.doesNotMatch(draft, /Do not copy|Private evidence|DEMO:1:A1/);
  assert.equal(decisions.length, 4);
  assert.deepEqual(errors, []);
  console.log('Passed coverage, panel, filtering, registry search, local decision forms, stale revision and mobile checks.');
}

(async () => {
  const browser = await chromium.launch({ channel: process.env.PILOT_BROWSER || 'chrome' });
  try { await run(browser); } finally { await browser.close(); }
})().catch(err => { console.error(err); process.exitCode = 1; });
