// Real registry, supplier catalog, active record IDs and optional paired Roche wells.
// Works with --no-agent. Never submit a model request.
const { chromium, expect } = require('../../web/reaction_recommender/node_modules/@playwright/test');
const assert = require('node:assert/strict');

async function run(browser) {
  const page = await browser.newPage({ viewport: { width: 1366, height: 900 } });
  page.setDefaultTimeout(75000);
  const base = 'http://127.0.0.1:' + (Number(process.env.PILOT_PORT) || 8017);
  const at = sel => page.locator(sel);
  const dialog = at('#reagent-dialog');
  const results = at('#reagent-page');
  const action = name => dialog.getByRole('button', { name, exact: true });
  const click = name => action(name).click();
  const tab = tool => at('[data-tool=' + tool + ']').click();
  const input = name => results.locator('[name=' + name + ']');
  const back = () => at('#reagent-back').click();
  const shot = async name => {
    if (process.env.PILOT_TEST_SHOTS)
      await page.screenshot({ path: process.env.PILOT_TEST_SHOTS + '/' + name + '.png' });
  };
  const errors = [];
  page.on('pageerror', err => errors.push(err.message));
  await page.route('**/api/turn**', route => {
    errors.push('Unexpected model request');
    return route.abort();
  });
  const workspace = page.waitForResponse('**/api/workspace');
  await page.goto(base + '/#chat');
  const config = await (await workspace).json();
  await expect(at('#boot')).toBeHidden({ timeout: 75000 });
  // A display label may differ from the original name. Preserve each group's
  // complete typed input, and keep repeated claims available for review.
  const grouped = await page.evaluate(async () => {
    const { ingredientButtons } = await import('/assets/reagents.js');
    const lookups = [];
    const box = ingredientButtons({
      ref: 'ref', ids: [[], ['EtOH', '64-17-5', 'CO'], ['first', 'second'], ['Pd(OAc)2', 'MFCD00012453']],
      labels: ['Ethanol', 'First display label', 'Palladium acetate'],
      identifiers: ['name', 'cas', 'smiles', 'name', 'name', 'name', 'mfcd'].map((identifier_type, i) =>
        ({ identifier_type, value: ['EtOH', '64-17-5', 'CO', 'first', 'second', 'Pd(OAc)2', 'MFCD00012453'][i] })),
    }, (params, origin) => lookups.push({ params, origin }), 'expanded');
    box.querySelectorAll('button').forEach(button => button.click());
    return lookups;
  });
  assert.deepEqual(grouped[0].params, { query: 'EtOH', cas: '64-17-5', smiles: 'CO' });
  assert.equal(grouped[0].origin.ref, 'expanded:ref');
  assert.deepEqual(grouped[1].params, {});
  assert.deepEqual(grouped[1].origin.choices.map(c => c.value), ['first', 'second']);
  assert.deepEqual(grouped[2].params, { query: 'Pd(OAc)2', mfcd: 'MFCD00012453' });
  // Only an explicit candidate from the server may add a salt lookup.
  const salt = await page.evaluate(async () => {
    const { ingredientButtons } = await import('/assets/reagents.js');
    const ions = ['O=C([O-])[O-]', '[K+]', '[K+]'];
    const record = { ref: 'ref', ids: ions.map(ion => [ion]), labels: ions,
      identifiers: ions.map(value => ({ identifier_type: 'smiles', value })) };
    const context = { status: 'candidate', name: 'Potassium carbonate', substance_id: 'cas:584-08-7',
      ions, positions: [1, 2, 3], smiles: ions.join('.'), witness_id: 'DEMO:witness' };
    const lookups = [];
    const render = salt_context => ingredientButtons({ ...record, salt_context },
      (params, origin) => lookups.push({ params, origin }), 'patents', 'patent-routes');
    const candidate = render(context);
    const buttons = [...candidate.querySelectorAll('button')];
    buttons.forEach(b => b.click());
    const held = render({ ...context, status: 'held' });
    const reviewed = render({ status: 'held', ions, witness_id: 'DEMO:held',
      source_review: { title: 'Review required', reason: 'Different graph', sources: ['https://example.com/ref'] } });
    return { titles: buttons.map(b => b.textContent), lookups,
      reviewed: reviewed.querySelector('.rv-salt-ref').textContent,
      reviewedButtons: reviewed.querySelectorAll('button').length,
      witness: candidate.querySelector('.rv-salt-ref').textContent,
      held: held.querySelectorAll('button').length, heldWitness: held.querySelector('.rv-salt-ref'),
      absent: render().querySelectorAll('button').length };
  });
  assert.deepEqual(salt.titles, ['O=C([O-])[O-]', '[K+]', '[K+]', 'Inferred salt candidate · Potassium carbonate']);
  assert.equal(salt.held, 3);
  assert.equal(salt.absent, 3);
  assert.equal(salt.heldWitness, null);
  assert.equal(salt.reviewedButtons, 3);
  assert.match(salt.reviewed, /Different graph.*DEMO:held/);
  assert.match(salt.witness, /USPTO-Condition match.*DEMO:witness/);
  assert.deepEqual(salt.lookups.slice(0, 3).map(x => x.params.smiles), salt.titles.slice(0, 3));
  assert.deepEqual(salt.lookups[3].params, { query: 'cas:584-08-7' });
  assert.equal(salt.lookups[3].origin.ref, 'patents:ref');
  assert.equal(salt.lookups[3].origin.witness, 'DEMO:witness');
  assert.deepEqual(salt.lookups[3].origin.inferredIons, salt.titles.slice(0, 3));
  const groupedSlots = await page.evaluate(async () => {
    const { ingredientButtons } = await import('/assets/reagents.js');
    const ions = ['[Cl-]', '[Na+]', '[K+]', '[OH-]'];
    const slots = [{ name: 'Sodium chloride', substance_id: 'cas:7647-14-5', smiles: '[Cl-].[Na+]' },
      { name: 'Potassium hydroxide', substance_id: 'cas:1310-58-3', smiles: '[K+].[OH-]' }];
    const requests = [];
    const display = witness_id => ingredientButtons({
      ref: 'ref', ids: ions.map(ion => [ion]), labels: ions,
      identifiers: ions.map(value => ({ value, identifier_type: 'smiles' })),
      salt_context: { status: 'partitioned', ions, slots, witness_id },
    }, (params, origin) => requests.push({ params, origin }));
    const box = display('DEMO:partition');
    box.querySelectorAll('details button').forEach(button => button.click());
    return { requests, absent: display('').querySelectorAll('details button').length };
  });
  assert.equal(groupedSlots.absent, 0);
  assert.deepEqual(groupedSlots.requests.map(r => r.params.query), ['cas:7647-14-5', 'cas:1310-58-3']);
  assert.deepEqual(groupedSlots.requests[0].origin.inferredIons, ['[Cl-]', '[Na+]']);
  assert.equal(groupedSlots.requests[1].origin.witness, 'DEMO:partition');
  if (config.agent) await at('#question').fill('Keep this question.');
  await at('#reagents').click();
  await expect(at('.rg-main h2')).toHaveText('XPhos', { timeout: 45000 });
  await expect(results.locator('.rg-example')).toHaveText('Example');
  await expect(at('.rg-profile img')).toBeVisible();
  await expect(results).toContainText('564483-18-7');
  await expect(results).toContainText('Active ingredient only');
  await expect(action('Add to chat draft')).toHaveCount(config.agent ? 1 : 0);
  await shot('reagent-lookup');
  await input('query').fill('64-17-5');
  await expect(results.locator('.rg-example')).toHaveCount(0);
  await expect(results.locator('.rg-report')).toHaveCount(0);
  await input('query').fill('XPhos');
  await input('query').press('Enter');
  await expect(at('.rg-main h2')).toHaveText('XPhos');
  await expect(results.locator('.rg-example')).toHaveCount(0);
  await click('TCI · R0302');
  await expect(at('.rg-main')).toContainText('Active ingredient only');
  await back();
  await click('Check stock');
  await expect(at('.rg-stock')).toContainText('Local list', { timeout: 45000 });
  await expect(at('.rg-stock')).toContainText('Supplier index');
  await at('.rg-section').getByRole('button', { name: 'XPhos Pd(crotyl)Cl', exact: true }).click();
  await expect(results).toContainText('Same precursor');
  await expect(results).toContainText('SPhos Pd(crotyl)Cl');
  await click('Compare ligands');
  await expect(results).toContainText('SPhos · 0.543', { timeout: 30000 });
  await expect(results).toContainText('AmPhos · 0.094');
  if (await input('context').count()) {
    await expect(input('form')).toHaveValue('Pd(crotyl)Cl');
    const chosen = input('context').locator('option').filter({ hasText: 'Suzuki-Miyaura · ArB(OH)2 + ArBr ·' });
    await input('context').selectOption(await chosen.getAttribute('value'));
    const pair = at('.rg-pairs article').filter({ hasText: 'SPhos' }).first();
    await expect(pair).toContainText('74 backgrounds · 11 plates', { timeout: 30000 });
    await expect(pair.locator('.rg-stat strong')).toHaveText(['37', '33', '4', /.+/, '7.22']);
    await shot('reagent-screen');
    await pair.locator('summary').click();
    await expect(pair.locator('.rg-pair')).toHaveCount(3);
    await expect(pair).toContainText('ELN032036-099');
    await expect(pair).toContainText('A6 (84.50)');
    await click('SPhos');
    await expect(at('.rg-main h2')).toHaveText('SPhos');
    await back();
    await expect(pair.locator('.rg-pair').first()).toBeVisible();
  } else {
    await expect(results).toContainText('Structural comparisons remain available');
  }
  await back();
  await click('BINAP');
  await expect(at('.rg-main')).toContainText('ambiguous');
  await expect(at('.rg-section .rg-chip')).toHaveCount(2);
  await expect(action('Compare ligands')).toHaveCount(0);
  await click('Pd/C');
  await expect(results).toContainText('Composition only');
  await input('query').fill('EtOH');
  await at('.rg-search summary').click();
  await input('cas').fill('564483-18-7');
  await input('cas').press('Enter');
  await expect(at('.rg-main')).toContainText('conflict');
  await expect(action('Check stock')).toHaveCount(0);
  await input('query').fill('');
  await input('cas').fill('');
  await input('smiles').fill('CN(C)C(On1nnc2ccccc21)=[N+](C)C.F[P-](F)(F)(F)(F)F');
  await input('smiles').press('Enter');
  await expect(results).toContainText('O-linked HBTU drawing');
  await expect(results).toContainText('distinct isomers');
  await expect(at('.rg-warning a')).toHaveCount(3);
  await expect(action('Check stock')).toHaveCount(0);
  await input('smiles').fill('CCO');
  await input('smiles').press('Enter');
  await expect(at('.rg-main')).toContainText('64-17-5');
  await input('smiles').fill('');
  await input('mfcd').fill('MFCD00012453');
  await input('mfcd').press('Enter');
  await expect(at('.rg-main')).toContainText('3375-31-3');
  await input('mfcd').fill('');
  await input('query').fill('QPhos');
  await input('query').press('Enter');
  await expect(at('.rg-main')).toContainText('312959-24-3');
  await input('query').fill('Octanoic acid, TMEDA');
  await input('scope').selectOption('roche-v2.1');
  await input('query').press('Enter');
  await expect(results).toContainText('Reported components');
  await tab('search');
  await input('role').selectOption('base');
  await expect(at('.rg-hit')).toHaveCount(20);
  await click('Next');
  await expect(results).toContainText('21–');
  await click('Previous');
  await expect(results).toContainText('1–20');
  await at('.rg-hit').first().click();
  await expect(at('.rg-main')).toContainText('resolved');
  await back();
  await expect(input('role')).toHaveValue('base');
  await tab('products');
  await input('supplier').selectOption('Johnson Matthey');
  await input('form').selectOption('complex');
  await click('Johnson Matthey · Pd-161');
  await expect(at('.rg-main')).toContainText('conflict');
  await expect(at('.rg-item a')).toHaveCount(2);
  await shot('reagent-conflict');
  await back();
  await expect(input('supplier')).toHaveValue('Johnson Matthey');
  await click('Johnson Matthey · Pd-170');
  await expect(at('.rg-main h2')).toHaveText('XPhos Pd(crotyl)Cl');
  if (config.agent) {
    await click('Add to chat draft');
    await expect(at('#question')).toHaveValue(/^Keep this question\.\n\nCheck XPhos Pd\(crotyl\)Cl.*Pd-170/);
  } else await page.keyboard.press('Escape');
  await expect(dialog).toBeHidden();

  // Test stacked dialogs with a real observation from the active sample.
  let ref = 'r360.d0463ddf75';
  if (config.dataset.rows !== 257499) {
    const response = page.waitForResponse('**/api/search');
    await at('#all').click();
    await at('.example').filter({ hasText: 'C35' }).click();
    ref = (await (await response).json()).rows[0].ref;
  }
  await page.goto(base + '/#record=' + ref);
  const material = at('#body .source-names button');
  const original = ref === 'r360.d0463ddf75';
  await (original ? material.filter({ hasText: 'XPhos' }) : material.first()).click();
  await expect(results).toContainText('Recorded in ' + ref);
  await expect(results.locator('.rg-example')).toHaveCount(0);
  if (original) await expect(at('.rg-main h2')).toHaveText('XPhos');
  await page.keyboard.press('Escape');
  await expect(dialog).toBeHidden();
  await expect(at('#modal')).toBeVisible();
  if (original) {
    await material.filter({ hasText: 'XPhos' }).click();
    await at('.rg-main summary').click();
    await click('Filter precedents');
    await expect(at('#filters [name=ingredient]')).toHaveValue('564483-18-7');
    await expect(at('[data-view=search]')).toHaveAttribute('aria-pressed', 'true');
    await at('#filters button[type=submit]').click();
    await expect(at('#results .record').first()).toBeVisible({ timeout: 45000 });
    await at('#results .show-ids').first().click();
    await expect(at('#results .record').first()).toContainText('564483-18-7');
  }
  if (await at('#modal').isVisible()) await at('#close').click();
  await at('#theme').click();
  await page.goto(base + '/#reagents');
  await expect(at('.rg-main h2')).toHaveText('XPhos');
  for (const width of [390, 320]) {
    await page.setViewportSize({ width, height: 800 });
    await expect(dialog).toBeVisible();
    await shot('reagent-mobile-' + width);
    for (const node of [dialog, results]) assert.ok(await node.evaluate(n => n.scrollWidth <= n.clientWidth + 2));
  }
  await click('Compare ligands');
  await expect(results).toContainText('SPhos ·', { timeout: 30000 });
  assert.ok(await results.evaluate(n => n.scrollWidth <= n.clientWidth + 2));
  await shot('reagent-mobile-compare');
  assert.deepEqual(errors, []);
  console.log('Passed reagent lookup, registry, products, Pd comparison, record, draft and mobile checks. Agent enabled = ' + config.agent);
}

(async () => {
  const browser = await chromium.launch({ channel: process.env.PILOT_BROWSER || 'chrome' });
  try { await run(browser); } finally { await browser.close(); }
})().catch(err => { console.error(err); process.exitCode = 1; });
