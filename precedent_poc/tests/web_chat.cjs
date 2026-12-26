// Real structure checks and local storage. No model calls or external searches.
const { chromium, expect: check } = require('../../web/reaction_recommender/node_modules/@playwright/test');
const assert = require('node:assert/strict');
const fs = require('node:fs/promises');
const expect = check.configure({ timeout: 30000 });

async function run(browser) {
  const page = await browser.newPage({ viewport: { width: 1360, height: 900 } });
  const base = 'http://127.0.0.1:' + (Number(process.env.PILOT_PORT) || 8017);
  const at = s => page.locator(s);
  const mode = name => at('[data-mode=' + name + ']');
  const input = at('#question');
  const calls = [], errors = [];
  let config, searches = 0;
  page.on('pageerror', e => errors.push(e.message));
  page.on('request', r => { if (r.url().endsWith('/api/search')) searches++; });
  await page.route('**/api/workspace', async route => {
    const response = await route.fetch();
    config = await response.json();
    await route.fulfill({ response });
  });
  await page.route('**/api/turn**', async route => {
    if (route.request().method() === 'POST') {
      calls.push(route.request().postDataJSON());
      return route.fulfill({ status: 202, json: { job: 'job-' + calls.length } });
    }
    const answer = calls.length === 1
      ? 'Example only\nCC>>CCO\nEthanol (CAS 64-17-5). XPhos (cas:564483-18-7).'
      : 'Follow-up complete.';
    await route.fulfill({ json: { status: 'complete', answer, sources: {}, unresolved: 0 } });
  });
  async function shot(name) {
    if (process.env.PILOT_TEST_SHOTS)
      await page.screenshot({ path: process.env.PILOT_TEST_SHOTS + '/' + name + '.png' });
  }
  async function submit(text) {
    const count = await at('.message.assistant').count();
    await input.fill(text);
    await input.press('Enter');
    await expect(at('.message.assistant')).toHaveCount(count + 1);
    return calls.at(-1);
  }
  await page.goto(base);
  await expect(input).toBeVisible();
  await expect(at('#welcome')).toBeVisible();
  await expect(at('#scheme')).toBeHidden();
  await expect(at('#recent button')).toHaveCount(0);
  assert.equal(searches, 0);
  await shot('chat-home');
  for (const width of [390, 320, 1280]) {
    await page.setViewportSize({ width, height: 820 });
    for (const s of ['main', '#composer', '#modes', '.top', '#starters']) {
      assert(await at(s).evaluate(e => e.scrollWidth <= e.clientWidth + 1), s + ' at ' + width);
    }
    if (width === 390) await shot('chat-mobile');
  }
  if (!config.agent) {
    await expect(at('#modes')).toBeHidden();
    await expect(at('#web-option')).toBeHidden();
    await input.fill('CCO');
    await input.press('Enter');
    await expect(at('#molecule img')).toHaveAttribute('alt', 'CCO');
    await expect(at('#manual-routes')).toBeVisible();
    assert.equal(calls.length, 0);
    assert.deepEqual(errors, []);
    console.log('Local compound entry passed without an agent.');
    return;
  }
  await expect(mode('general')).toHaveAttribute('aria-pressed', 'true');
  const question = 'What is the difference between conversion and yield?';
  const general = await submit(question);
  assert.equal(general.question, question);
  assert.equal(general.smiles, '');
  assert.equal(general.product, '');
  assert.deepEqual(general.libraries, {});
  await expect(at('#welcome')).toBeHidden();
  await expect(at('#crumb')).toHaveText(question.slice(0, 45));
  await expect(at('.message .rg-cas')).toHaveText(['CAS 64-17-5', 'cas:564483-18-7']);
  await page.getByRole('button', { name: 'Look up CAS 564483-18-7' }).click();
  await expect(at('.rg-main h2')).toHaveText('XPhos');
  await at('#reagent-close').click();
  await expect(at('.message .citations')).toHaveCount(0);
  assert.equal(calls.length, 1);

  await mode('retro').click();
  await input.fill('CC(=O)O\nCompare plausible precursors.');
  await expect(at('#detected img')).toHaveAttribute('alt', 'CC(=O)O');
  await at('#web-option').click();
  await at('#send').click();
  await expect(at('.message.assistant')).toHaveCount(2);
  assert.equal(calls[1].history.length, 2);
  assert.equal(calls[1].product, 'CC(=O)O');
  assert.equal(calls[1].search.product, 'CC(=O)O');
  assert.equal(calls[1].smiles, '');
  assert.equal(calls[1].question, '[Retrosynthesis]\nCompare plausible precursors.');
  assert.equal(calls[1].live_literature, true);
  await expect(at('#live')).not.toBeChecked();
  await expect(at('#molecule img')).toHaveAttribute('alt', 'CC(=O)O');
  await expect(at('.route-panel')).toHaveCount(0);
  await page.reload();
  await expect(mode('retro')).toHaveAttribute('aria-pressed', 'true');
  await mode('general').click();
  const followup = await submit('What are its functional groups?');
  assert.equal(followup.question, 'What are its functional groups?');
  assert.equal(followup.product, 'CC(=O)O');
  assert.equal(followup.history[2].text, calls[1].question);
  assert.equal(followup.live_literature, false);
  const download = page.waitForEvent('download');
  await at('#export').click();
  const data = JSON.parse(await fs.readFile(await (await download).path(), 'utf8'));
  assert.deepEqual(data.route_checks, []);
  assert.deepEqual(data.messages.filter(m => m.role === 'user').map(m => m.mode),
    ['general', 'retro', 'general']);

  await at('#new').click();
  await expect(mode('general')).toHaveAttribute('aria-pressed', 'true');
  await mode('conditions').click();
  await input.fill('CC>>C1');
  await input.press('Enter');
  await expect(at('#input-error')).not.toBeEmpty();
  assert.equal(calls.length, 3);
  await input.fill('CCBr.N>>CCN');
  await expect(at('#detected img')).toBeVisible();
  await shot('chat-reaction');
  await input.press('Enter');
  await expect(at('.message.assistant')).toHaveCount(1);
  assert.equal(calls[3].smiles, 'CCBr.N>>CCN');
  assert.equal(calls[3].product, '');
  assert.equal(calls[3].search.formed_bond, 'C-N');
  assert.match(calls[3].question, /Recommend conditions/);
  assert.deepEqual(calls[3].history, []);
  await at('#edit').click();
  await at('#body textarea').fill('CCBr');
  await at('#body .primary').click();
  await expect(at('#molecule img')).toHaveAttribute('alt', 'CCBr');
  await expect(at('.message')).toHaveCount(0);
  await expect(at('#recent button')).toHaveCount(3);
  await at('#recent button').filter({ hasText: 'Reaction' }).click();
  await expect(at('#molecule img')).toHaveAttribute('alt', 'CCBr.N>>CCN');
  await expect(at('.message.assistant')).toHaveCount(1);
  await page.goto(base + '/#conditions');
  await expect(at('#body textarea')).toBeVisible();
  await expect(mode('conditions')).toHaveAttribute('aria-pressed', 'true');
  await page.keyboard.press('Escape');
  await input.fill('CCN\nKeep this draft.');
  await at('#attach').click();
  await expect(at('#body textarea')).toHaveValue('CCN');
  await at('#body textarea').fill('CCO');
  await at('#body .primary').click();
  await expect(input).toHaveValue('Keep this draft.');
  // Existing product and reaction investigations predate mode and structureStart.
  await page.evaluate(() => {
    const key = Object.keys(localStorage).find(k => k.startsWith('pl-session-v1-'));
    const state = JSON.parse(localStorage.getItem(key));
    for (const chat of state.saved) {
      delete chat.mode;
      delete chat.structureStart;
      for (const message of chat.messages) delete message.mode;
    }
    localStorage.setItem(key, JSON.stringify(state));
  });
  await page.reload();
  await expect(input).toHaveValue('Keep this draft.');
  await expect(mode('retro')).toHaveAttribute('aria-pressed', 'true');
  await at('#recent button').filter({ hasText: 'Reaction' }).click();
  await expect(mode('conditions')).toHaveAttribute('aria-pressed', 'true');
  await expect(at('.message.assistant')).toHaveCount(1);
  await page.goto(base + '/#chat');
  await expect(mode('general')).toHaveAttribute('aria-pressed', 'true');
  await expect(input).toHaveValue('');
  await expect(at('#welcome')).toBeVisible();
  await expect(at('#recent button')).toHaveCount(4);
  assert.equal(calls.length, 4);
  assert.deepEqual(errors, []);
  console.log('Passed general chat, mode changes, compound and reaction input, history and export.');
}

(async () => {
  const browser = await chromium.launch({ channel: process.env.PILOT_BROWSER || 'chrome' });
  try { await run(browser); } finally { await browser.close(); }
})().catch(err => { console.error(err); process.exitCode = 1; });
