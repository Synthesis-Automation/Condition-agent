// Real tool endpoints in an isolated browser. The only possible chat response is a local fixture.
const { chromium, expect: check } = require('../../web/reaction_recommender/node_modules/@playwright/test');
const assert = require('node:assert/strict');
const expect = check.configure({ timeout: 75000 });

async function run(browser) {
  const page = await browser.newPage({ viewport: { width: 1366, height: 900 } });
  page.setDefaultTimeout(75000);
  const base = 'http://127.0.0.1:' + (Number(process.env.PILOT_PORT) || 8017);
  const at = sel => page.locator(sel);
  const click = sel => at(sel).click();
  const draft = at('#question');
  const tools = at('#reagent-dialog');
  const search = '#sidebar [data-view=search]';
  const pins = '.top [data-view=pins]';
  const calls = [], errors = [];
  const screenshot = async name => {
    if (process.env.PILOT_TEST_SHOTS)
      await page.screenshot({ path: process.env.PILOT_TEST_SHOTS + '/navigation-' + name + '.png' });
  };
  const checkWidths = async (...selectors) => {
    for (const selector of selectors) {
      const excess = await at(selector).evaluate(node => node.scrollWidth - node.clientWidth);
      assert.ok(excess <= 2, selector + ' overflows by ' + excess + ' at ' + page.viewportSize().width);
    }
  };
  page.on('pageerror', e => errors.push(e.message));
  await page.route('**/api/turn**', async route => {
    if (route.request().method() === 'POST') {
      calls.push(route.request().postDataJSON());
      return route.fulfill({ status: 202, json: { job: 'local-' + calls.length } });
    }
    return route.fulfill({ json: {
      status: 'complete', answer: 'Example answer for navigation testing.', sources: {}, unresolved: 0,
    } });
  });
  const workspace = page.waitForResponse('**/api/workspace');
  await page.goto(base + '/#chat');
  const config = await (await workspace).json();
  await expect(draft).toBeVisible();
  await expect(at('#sidebar #reagents, #sidebar #hte-designer, ' + search)).toHaveCount(3);
  await expect(at(pins)).toBeVisible();
  if (!config.agent && await at('#evidence-panel').isVisible()) await click('#panel-close');
  await expect(at('#evidence-panel')).toBeHidden();
  if (config.agent) {
    const request = 'What evidence should I check for XPhos?';
    await draft.fill(request);
    await click('#all');
    const example = at('#body .suggestion').filter({ hasText: 'Which alternatives to XPhos' });
    const prompt = await example.textContent();
    await example.click();
    await expect(at('#modal')).toBeHidden();
    await expect(draft).toHaveValue(request + '\n\n' + prompt);
    assert.equal(calls.length, 0);
    await draft.press('Enter');
    await expect(at('#agent-view .message.assistant')).toHaveCount(1);
    assert.equal(calls[0].question, request + '\n\n' + prompt);
  }
  const initial = config.agent ? 'Keep my question about solvent choice.' : 'CCO';
  await draft.fill(initial);
  const verifyChat = async text => {
    await expect(draft).toHaveValue(text);
    if (config.agent) await expect(at('#agent-view .message.assistant')).toContainText('Example answer');
    assert.equal(calls.length, config.agent ? 1 : 0);
  };
  await click(search);
  await expect(at('#search-view')).toBeVisible();
  await expect(draft).toBeVisible();
  if (config.agent) await expect(at('#agent-view .message.assistant')).toBeVisible();
  await click('#filter');
  const full = config.dataset.rows === 257499;
  if (full) {
    await click('#more-filters summary');
    await at('#filters [name=ingredient]').fill('564483-18-7');
  } else {
    await at('#filters [name=formed_bond]').fill('C-N');
  }
  await click('#filters [type=submit]');
  const first = at('#results .record').first();
  await expect(first).toBeVisible();
  const ref = await first.locator('.reference').textContent();
  await first.locator('[data-ref]').click();
  await expect(at('#pin-count')).toHaveText('1');
  await checkWidths('main', '#composer', '#evidence-panel', '#search-view');
  await screenshot('search');
  const width = async () => (await at('#evidence-panel').boundingBox()).width;
  const before = await width();
  await click('#panel-expand');
  await expect(at('#panel-expand')).toHaveAttribute('aria-pressed', 'true');
  await expect.poll(width).toBeGreaterThan(before);
  await click('#panel-expand');
  await expect(at('#panel-expand')).toHaveAttribute('aria-pressed', 'false');
  await expect.poll(width).toBe(before);

  // A record's ingredient can be inspected without losing the source or its filters.
  await first.locator('.row').click();
  await expect(at('#modal .reference')).toHaveText(ref);
  if (full) {
    await at('#body .source-names button').filter({ hasText: 'XPhos' }).first().click();
    await expect(at('.rg-main h2')).toHaveText('XPhos');
    await expect(at('#reagent-page')).toContainText('Recorded in ' + ref);
    await click('#reagent-close');
    await expect(at('#modal .reference')).toHaveText(ref);
  }
  const addRecord = at('#modal .source-meta').getByRole('button', { name: 'Add to chat draft', exact: true });
  if (config.agent) {
    await addRecord.click();
    await expect(at('#modal')).toBeHidden();
    await expect(at('#evidence-panel')).toBeHidden();
    const text = await draft.inputValue();
    assert.ok(text.startsWith(initial + '\n\n') && text.includes(ref));
    await verifyChat(text);
    await click(search);
  } else {
    await expect(addRecord).toHaveCount(0);
    await click('#close');
  }
  const beforeTools = await draft.inputValue();
  await expect(first.locator('.reference')).toHaveText(ref);
  await expect(first.locator('[data-ref]')).toHaveAttribute('aria-pressed', 'true');
  // Switching to another sidebar tool must not destroy the live search.
  await first.locator('.show-ids').click();
  await click('#reagents');
  await expect(tools).toBeVisible();
  await expect(at('#evidence-panel')).toBeHidden();
  assert.equal(await tools.evaluate(node => node.matches(':modal')), false);
  await expect(draft).toBeVisible();
  await verifyChat(beforeTools);
  await click('#reagent-close');
  await expect(first.locator('.record-ids')).toBeVisible();
  await click('#panel-close');
  await expect(draft).toBeFocused();
  await verifyChat(beforeTools);
  await click(pins);
  await expect(at('#shortlist .reference')).toHaveText(ref);
  await at('#shortlist textarea').fill('Compare the reported ligand.');
  await screenshot('shortlist');
  await click('#panel-close');
  // The direct HTE tool resolves the actual reference and uses the same designer as lookup.
  await click('#hte-designer');
  const form = at('#reagent-page [data-tool=designer]');
  await form.locator('[name=query]').fill('XPhos Pd(crotyl)Cl');
  await form.locator('[type=submit]').click();
  await expect(at('.rg-hte-controls')).toBeVisible();
  await expect(at('.rg-hte-results .rg-well').first()).toContainText('XPhos Pd(crotyl)Cl');
  await checkWidths('main', '#composer', '#reagent-dialog', '#reagent-page');
  await verifyChat(beforeTools);
  await screenshot('panel');
  const add = tools.getByRole('button', { name: 'Add to chat draft', exact: true });
  if (config.agent) {
    await add.click();
    assert.ok((await draft.inputValue()).startsWith(beforeTools + '\n\n'));
    await expect(draft).toHaveValue(/HTE panel[\s\S]*XPhos/);
  } else {
    await expect(add).toHaveCount(0);
    await click('#reagent-close');
    await expect(draft).toHaveValue(initial);
  }
  await expect(tools).toBeHidden();
  const currentDraft = await draft.inputValue();
  await verifyChat(currentDraft);
  await click('#new');
  if (!config.agent && await at('#evidence-panel').isVisible()) await click('#panel-close');
  await expect(draft).toHaveValue('');
  await expect(at('#pin-count')).toHaveText('0');
  await at('#recent button').first().click();
  await verifyChat(currentDraft);
  await expect(at('#pin-count')).toHaveText('1');
  await click(pins);
  await expect(at('#shortlist textarea')).toHaveValue('Compare the reported ligand.');
  await click('#panel-close');
  await page.goto(base + '/#hte');
  await expect(form.locator('[name=query]')).toBeVisible();
  await page.keyboard.press('Escape');
  await expect(tools).toBeHidden();
  await verifyChat(currentDraft);

  for (const width of [390, 320]) {
    await page.setViewportSize({ width, height: 800 });
    await click('#toggle');
    await expect(at(search)).toBeVisible();
    await screenshot('sidebar-' + width);
    await click(search);
    await expect(first.locator('.reference')).toHaveText(ref);
    await checkWidths('#evidence-panel', '#search-view');
    await screenshot('search-' + width);
    await click('#panel-close');
    await expect(draft).toBeInViewport();
    await click(pins);
    await expect(at('#shortlist textarea')).toHaveValue('Compare the reported ligand.');
    await checkWidths('#evidence-panel', '#shortlist');
    await click('#panel-close');
    await click('#toggle');
    await click('#hte-designer');
    await expect(form.locator('[name=query]')).toBeVisible();
    await checkWidths('#reagent-dialog', '#reagent-page');
    await screenshot('hte-' + width);
    await click('#reagent-close');
    await verifyChat(currentDraft);
    await checkWidths('main', '#composer', '.top');
  }
  assert.deepEqual(errors, []);
  console.log('Passed search, source return, reference lookup, HTE, chat, shortlist and mobile navigation. Agent enabled = ' + config.agent);
}

(async () => {
  const browser = await chromium.launch({ channel: process.env.PILOT_BROWSER || 'chrome' });
  try { await run(browser); } finally { await browser.close(); }
})().catch(err => { console.error(err); process.exitCode = 1; });
