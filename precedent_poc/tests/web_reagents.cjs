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
      ref: 'ref', ids: [[], ['EtOH', '64-17-5', 'CO'], ['first', 'second']],
      labels: ['Ethanol', 'First display label'],
      identifiers: ['name', 'cas', 'smiles', 'name', 'name'].map((identifier_type, i) =>
        ({ identifier_type, value: ['EtOH', '64-17-5', 'CO', 'first', 'second'][i] })),
    }, (params, origin) => lookups.push({ params, origin }), 'expanded');
    box.querySelectorAll('button').forEach(button => button.click());
    return lookups;
  });
  assert.deepEqual(grouped[0].params, { query: 'EtOH', cas: '64-17-5', smiles: 'CO' });
  assert.equal(grouped[0].origin.ref, 'expanded:ref');
  assert.deepEqual(grouped[1].params, {});
  assert.deepEqual(grouped[1].origin.choices.map(c => c.value), ['first', 'second']);
  if (config.agent) await at('#question').fill('Keep this question.');
  await at('#reagents').click();
  await expect(at('.rg-main h2')).toHaveText('XPhos', { timeout: 45000 });
  await expect(at('.rg-profile img')).toBeVisible();
  await expect(results).toContainText('564483-18-7');
  await expect(results).toContainText('Active ingredient only');
  await expect(action('Add to chat draft')).toHaveCount(config.agent ? 1 : 0);
  await shot('reagent-lookup');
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
  await expect(results).toContainText('AmPhos · unavailable');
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
  await input('smiles').fill('CCO');
  await input('smiles').press('Enter');
  await expect(at('.rg-main')).toContainText('64-17-5');
  await input('smiles').fill('');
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
