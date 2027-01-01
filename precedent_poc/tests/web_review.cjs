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
  let ready = true, conflict = false, saltRecovery;
  const reads = [];
  await page.route('**/api/evidence', route => {
    const body = route.request().postDataJSON();
    reads.push(body);
    const patent = body.library === 'patents';
    const identifiers = patent ? ['[K+]', '[K+]', 'O=C([O-])[O-]'] : ['O=C([O-])[O-].[K+].[K+]'];
    return route.fulfill({ json: [{ id: body.refs[0], ref: 'demo', identifiers: identifiers.map(value =>
      ({ source_field: patent ? 'reaction_middle_field' : 'reagent1', value })) }] });
  });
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
    item('Demo alternatives', 'name', { status: 'ambiguous', occurrences: 18, candidates: [target] }),
    item('Demo conflict', 'conflict', { status: 'review', occurrences: 12,
      identifiers: [{ identifier_type: 'mfcd', value: 'MFCD00012453' },
        { identifier_type: 'smiles', value: 'CCO' }], conflicts: [{
      supplier: 'Demo', code: 'C-1', url: 'https://example.com/c',
      conflict: 'Conflicting supplier CAS', conflict_url: 'https://example.com/c2' }] }),
    item('Demo ID', 'identifier', { warnings: ['CHARGED_FRAGMENT_CHECK_WHOLE_FORM'] }),
    item('Demo product', 'product', { ...target, in_panel: true, offers: [lead], proposed_product: proposal }),
    item('Demo covered', 'covered', { ...target, in_panel: true, state: 'accepted' }),
    item('Demo partial', 'identifier', { status: 'partial', occurrences: 15,
      reported_form: { name: 'Sodium hydroxide in water', kind: 'solution', sources: [],
        components: [{ kind: 'solute', name: 'Sodium hydroxide', substance_id: 'cas:1310-73-2' }],
        component_claims: [{ value: 'MFCD00003548', candidates: ['cas:1310-73-2'] }],
        caution: 'Concentration unspecified.' },
      warnings: ['FORM_EVIDENCE_ONLY'] }),
    ...Array.from({ length: 4 }, (_, i) => item('Extra ' + i, 'name')),
  ];
  const revision = () => 'test-revision-' + decisions.length;
  // Never send a decision beyond the browser, even if a test assertion fails.
  await page.route('**/api/reagents/**', async route => {
    const request = route.request();
    const tool = new URL(request.url()).pathname.split('/').pop();
    const body = request.postDataJSON();
    const send = (json, status = 200) => route.fulfill({ json, status });
    if (tool === 'coverage') return send({ ready, revision: revision(), message: 'Test snapshot not prepared',
      sources: [{ scope, occurrences: 140, included: 110 }, ...(saltRecovery ?
        ['patent-routes', 'expanded-conditions'].map(key =>
          ({ scope: key, sha256: key + '-hash', occurrences: 0, included: 0, groups: 0, returned_groups: 0 })) : [])],
      fields: [{ scope, role, occurrences: 110, labels: 11, resolved: 80, components: 2, linked: 3, review: 28 }],
      corpus_fields: [{ scope, role, corpus: 'demo_corpus', labels: 11, occurrences: 110,
        resolved_groups: 9, resolved: 80, graph_groups: 8, graph_uses: 69, graph_role_groups: 7,
        graph_role_uses: 55, form_uses: 15, form_component_uses: 12 }],
      totals: { pending: 10 - decisions.length, accepted: 0, rejected: 0, corrected: 0, materials: 2,
        linked: 1, proposed: 1, matched: 2, missing_graph: 0, with_any_evidence: 2 },
      panel: [{ role, materials: 2, linked: 1, proposed: 1, matched: 2, missing_graph: 0 }], catalog_size: 37,
      supplier_summary: { matched_ids: 1, distinct_ids: 5 }, proposals: 1, salt_recovery: saltRecovery,
      supplier_verification: { panel_pending: {
        corroborated: { materials: 0, roche_uses: 0 }, hold: { materials: 1, roche_uses: 22 },
        incomplete: { materials: 0, roche_uses: 0 }, unchecked: { materials: 0, roche_uses: 0 },
      } } });
    if (tool === 'queue') {
      if (body.kind === 'supplier_holds') return send({ revision: revision(), total: 1,
        items: [{ ...items.find(i => i.proposed_product), roche_uses: 22, supplier_check: {
          ...proposal, status: 'hold', findings: ['Graph conflict'], registry_smiles: 'CCO',
          source: { ...proposal, source_url: proposal.url, issues: ['Demo caution'], smiles: 'CO' } } }] });
      const matches = items.filter(i => (!body.state || body.state === i.state)
        && (!body.kind || (body.kind === 'panel' ? i.in_panel : body.kind === 'leads' ? i.offers.length
          : body.kind === 'proposals' ? i.proposed_product
          : body.kind === 'gaps' ? ['name', 'conflict', 'identifier'].includes(i.kind)
            && !i.warnings.includes('CHARGED_FRAGMENT_CHECK_WHOLE_FORM')
          : body.kind === i.kind))
        && (!body.text || i.label.includes(body.text) || i.substance_id === body.text));
      if (body.kind === 'gaps') matches.sort((a, b) => b.occurrences - a.occurrences);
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
  const gapHint = root.getByText('Excludes fragments with a net charge', { exact: false });
  const checkGaps = async () => {
    await expect(input('kind')).toHaveValue('gaps', { timeout: 45000 });
    await expect(input('state')).toHaveValue('pending');
    await expect(gapHint).toBeVisible();
    await expect(at('.rv-choice')).toHaveCount(8);
    await expect(at('.rv-choice strong')).toContainText([
      'Demo alternatives', 'Sodium hydroxide in water', 'Demo conflict', 'Demo alias'
    ]);
    await expect(at('.rv-list')).not.toContainText('Demo ID');
    await expect(at('.rv-list')).not.toContainText('Demo product');
    await expect(at('.rv-detail h3').first()).toHaveText('Demo alternatives');
  };
  await page.goto(base + '/#gaps');
  await checkGaps();
  await at('.rv-choice').filter({ hasText: 'Sodium hydroxide in water' }).click();
  await expect(at('.rv-detail')).toContainText('Sodium hydroxide in water');
  await expect(at('.rv-detail')).toContainText('MFCD00003548');
  await expect(at('.rv-detail')).toContainText('Product unconfirmed');
  await expect(at('.rv-detail')).not.toContainText('FORM_EVIDENCE_ONLY');
  await fits(320);
  await fits(1366);
  await at('.rv-choice').filter({ hasText: 'Demo conflict' }).click();
  await action('Check recorded identifiers').click();
  await expect(input('mfcd')).toHaveValue('MFCD00012453');
  await expect(input('smiles')).toHaveValue('CCO');
  // The first real lookup can also initialize the registry on a cold server.
  await expect(at('.rg-main')).toContainText('conflict', { timeout: 45000 });
  await at('#reagent-close').click();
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
  await expect(root).toContainText('72.7% single identity · 80 of 110 uses · 2 component lists · 28 unresolved uses');
  await root.getByText('Identity, structure and role by corpus').click();
  await expect(at('.rv-corpus')).toContainText('Reported form in 15 uses');
  await expect(at('.rv-corpus')).toContainText('12 have a separate identifier for a component');
  await expect(at('.rv-corpus .rv-rate')).toHaveCount(6);
  await expect(at('.rv-corpus .rv-rate').last()).toContainText('50.0% · 55');
  await fits(320);
  await fits(1366);
  await expect(root.getByText('Inferred salt candidates')).toHaveCount(0);
  await expect(root).toContainText('1 of 5 materials');
  await action('On hold · 1').click();
  await expect(input('kind')).toHaveValue('supplier_holds');
  await expect(input('state')).toBeDisabled();
  await expect(at('.rv-choice')).toContainText('22 Roche field uses');
  await expect(at('.rv-detail')).toContainText('Graph conflict');
  await expect(input('verdict').locator('option[value=accept]')).toHaveCount(0);
  await root.getByText('Compare supplier and registry').click();
  await expect(at('.rv-source-check')).toContainText('Demo caution');
  await expect(at('.rv-source-check code')).toHaveText(['CO', 'CCO']);
  await fits(320);
  await fits(1366);
  await at('#reagent-back').click();
  await action('Review identity gaps').click();
  await checkGaps();
  await at('#reagent-back').click();
  await action('Identity gaps').click();
  await expect(input('scope')).toHaveValue(scope);
  await checkGaps();
  await input('kind').selectOption('product');
  await expect(gapHint).toBeHidden();
  await expect(input('code')).toHaveValue('P-1');
  await input('kind').selectOption('gaps');
  await checkGaps();
  await at('#reagent-back').click();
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
  saltRecovery = {
    scope: 'patent-routes', fragment_uses: 30, candidate_uses: 24, candidate_observations: 11,
    corroborated_observations: 3, held_uses: { MULTIPLE_PAIRINGS: 4, source_graph_review: 2 },
    mixed_ions: { fragment_uses: 8, corroborated_uses: 4, whole_graph_uses: 0,
      unmatched_count: 1, unmatched_preview: [
        { observations: 1, fragment_uses: 4, ions: ['[Na+]', '[OH-]', '[K+]', '[I-]'], examples: ['DEMO:held'] }
      ], groups: [
      { reason: 'matching_source_slots', observations: 1, fragment_uses: 4,
        ions: ['[Na+]', '[OH-]', '[K+]', '[I-]'], source_slots: [['[Na+]', '[OH-]'], ['[K+]', '[I-]']],
        materials: [{ name: 'Sodium hydroxide', substance_id: 'cas:1310-73-2', smiles: '[Na+].[OH-]' },
          { name: 'Potassium iodide', substance_id: 'cas:7681-11-0', smiles: '[K+].[I-]' }],
        examples: [], witness_examples: [{ route_id: 'DEMO:split', witness_id: 'DEMO:grouped' }] },
    ] },
    source_reviews: [{ title: 'Disputed drawing', reason: 'Check the bond order', smiles: 'demo',
      examples: [], observations: 1, corroborated_observations: 1, fragment_uses: 2,
      sources: ['https://example.com/record'] }],
    candidates: [
      { substance_id: 'cas:1310-73-2', name: 'Sodium hydroxide', smiles: '[Na+].[OH-]',
        ions: ['[Na+]', '[OH-]'], observations: 3, fragment_uses: 6, intact_uses: 12, examples: [],
        corroborated_observations: 0, witness_examples: [] },
      { substance_id: 'cas:584-08-7', name: 'Potassium carbonate', smiles: 'O=C([O-])[O-].[K+].[K+]',
        ions: ['O=C([O-])[O-]', '[K+]', '[K+]'], observations: 7, fragment_uses: 14, intact_uses: 4,
        examples: ['DEMO:source-reference'], corroborated_observations: 2,
        witness_examples: [{ route_id: 'DEMO:route', witness_id: 'DEMO:other' }] },
    ],
  };
  await tab('coverage');
  await expect(root).toContainText('110 of 140');
  await expect(root).toContainText('24 of 30 retained ion uses');
  await expect(root).toContainText('11 observations, including 3 corroborated by USPTO-Condition');
  await expect(root).toContainText('excluded from resolved identity counts');
  await expect(root).toContainText('72.7% single identity · 80 of 110 uses');
  await shot('review-coverage');
  const mixed = root.getByText('Mixed ion fields · 8 uses');
  await mixed.click();
  await expect(root).toContainText('4 uses with candidates · 4 held for review');
  await expect(root.locator('.rv-mixed button:visible')).toHaveText(['Sodium hydroxide', 'Potassium iodide']);
  await root.locator('.rv-mixed').getByText('Structure and evidence').click();
  await expect(root.locator('.rv-mixed')).toContainText('[Na+].[OH-]');
  await expect(root.locator('.rv-mixed')).toContainText('[K+].[I-]');
  await expect(root.locator('.rv-mixed')).toContainText('Addition order is unknown.');
  const pending = root.getByText('Frequent ungrouped ion lists · 1 of 1');
  await pending.click();
  const ungrouped = root.locator('.rv-unmatched');
  await expect(ungrouped).toContainText('[Na+] · [OH-] · [K+] · [I-]');
  await expect(ungrouped.getByRole('button')).toHaveText(['Patent route 1']);
  await ungrouped.getByRole('button').click();
  await expect(ungrouped.locator('.rv-originals dd')).toHaveCount(3);
  assert.deepEqual(reads.splice(0), [{ library: 'patents', sha256: 'patent-routes-hash', refs: ['DEMO:held'] }]);
  await pending.click();
  await mixed.click();
  await root.getByText('Binary salt candidates · 2').click();
  const salts = root.locator('.rv-salts li');
  await expect(salts.locator('button:visible')).toHaveText(['Potassium carbonate', 'Sodium hydroxide']);
  await expect(salts.first()).toContainText('O=C([O-])[O-] · [K+] · [K+]');
  await expect(salts.first()).toContainText('7 observations · 2 corroborated');
  await expect(salts.first()).toContainText('14 ion uses');
  await expect(salts.last()).toContainText('3 observations · 0 corroborated');
  await salts.first().getByText('Structure and evidence').click();
  assert.equal(reads.length, 0);
  await action('Compare pair 1').click();
  await expect(salts.first().locator('.rv-originals dd')).toHaveText(['[K+]', '[K+]', 'O=C([O-])[O-]', 'O=C([O-])[O-].[K+].[K+]']);
  assert.deepEqual(reads.sort((a, b) => a.library.localeCompare(b.library)), [
    { library: 'expanded', sha256: 'expanded-conditions-hash', refs: ['DEMO:other'] },
    { library: 'patents', sha256: 'patent-routes-hash', refs: ['DEMO:route'] },
  ]);
  await action('Patent route 1').click();
  await expect(salts.first().locator('.rv-originals dd')).toHaveCount(3);
  assert.deepEqual(reads[2].refs, ['DEMO:source-reference']);
  await salts.first().getByText('Observation IDs').click();
  await expect(salts.first().getByText('DEMO:source-reference')).toBeVisible();
  await expect(salts.first().getByText('DEMO:route → DEMO:other')).toBeVisible();
  await root.getByText('Why ion uses were held').click();
  await expect(root.getByText('multiple pairings', { exact: false })).toBeVisible();
  await root.getByText('Structures held for review · 1').click();
  await expect(root.getByText('Disputed drawing')).toBeVisible();
  await expect(root.locator('.rg-warning a')).toHaveAttribute('href', 'https://example.com/record');
  await expect(root.locator('.rv-salts')).not.toContainText('Disputed drawing');
  await action('Potassium carbonate').click();
  await expect(input('query')).toHaveValue('cas:584-08-7');
  await expect(root).toContainText('Inferred salt candidate for patent-routes');
  await expect(root).not.toContainText('Recorded in patent-routes');
  await at('#reagent-back').click();
  await expect(salts.first().getByText('DEMO:source-reference')).toBeVisible();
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
  await action('Check recorded identifiers').click();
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
