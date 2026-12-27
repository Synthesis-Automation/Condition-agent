// Run against Precedent Lab, including --no-agent. Only the model is simulated.
const { chromium, expect } = require('../../web/reaction_recommender/node_modules/@playwright/test');
const assert = require('node:assert/strict');
const fs = require('node:fs/promises');

async function run(browser) {
  const desktop = { width: 1366, height: 840 };
  const page = await browser.newPage({ viewport: desktop, acceptDownloads: true });
  const base = 'http://127.0.0.1:' + (Number(process.env.PILOT_PORT) || 8017);
  const at = (sel) => page.locator(sel);
  async function openShortlist() {
    if (!(await at('#pins-view').isVisible())) await at('[data-view=pins]').click();
    await expect(at('#evidence-panel #pins-view')).toBeVisible();
  }
  const rows = at('#evidence .evidence-row[data-source]');
  const row = (ref) => at('#evidence .evidence-row[data-source="' + ref + '"]');
  const errors = [];
  page.on('pageerror', (err) => errors.push(err.message));

  // Keep the real snapshot, token, search, formatting and record lookup.
  await page.route('**/api/workspace', async (route) => {
    const response = await route.fetch();
    const config = await response.json();
    if (!config.agent) {
      config.agent = true;
      config.models = [{ id: 'offline', label: 'Offline', reasoning_efforts: [] }];
    }
    await route.fulfill({ response, json: config });
  });
  const calls = [];
  const replies = new Map();
  let release;
  const paused = new Promise((resolve) => (release = resolve));
  await page.route('**/api/turn**', async (route) => {
    const request = route.request();
    if (request.method() === 'POST') {
      calls.push(request.postDataJSON());
      await route.fulfill({ status: 202, json: { job: String(calls.length) } });
      return;
    }
    const n = Number(request.url().split('/').pop());
    if (n === 1) await paused;
    const reply = replies.get(n) || { answer: 'No further observations.', additions: [] };
    await route.fulfill({ json: { status: 'complete', ...reply } });
  });

  async function send(question) {
    const n = calls.length + 1;
    await at('#question').fill(question);
    await at('#send').click();
    await expect.poll(() => calls.length).toBe(n);
    if (n > 1) await expect(at('#active')).toBeHidden({ timeout: 15000 });
    return calls[n - 1];
  }
  async function exported() {
    const download = page.waitForEvent('download');
    await at('#export').click();
    const file = await download;
    return JSON.parse(await fs.readFile(await file.path(), 'utf8'));
  }

  const search = page.waitForResponse('**/api/search', { timeout: 75000 });
  await page.goto(base);
  await at('#all').click();
  await at('.example').filter({ hasText: 'C35' }).click();
  const pageData = await (await search).json();
  const [lead, extra, alternative, pin] = pageData.rows;
  await expect(at('#crumb')).toContainText('C35');
  const identity = ({ ref, id }) => ({ ref, id });
  const reason = 'Also covers the nearby ester.';
  const comparison = 'Check the reacting amine in both sources.';
  replies.set(1, { answer: 'Lead ' + lead.ref + '. Again ' + lead.ref + '. Stale r999999.0000000000.' });
  replies.set(2, {
    answer: 'Additional evidence ' + extra.ref,
    additions: [{ ...identity(extra), why: reason, complements: lead.ref }],
  });
  replies.set(3, {
    // A lead deliberately omitted from the final prose still reaches the next turn.
    answer: 'Saved a possible alternative for comparison.',
    additions: [{ ...identity(alternative), why: comparison, replaces: lead.ref }],
  });
  function checkEvidence({ evidence }, preferred) {
    assert.equal(evidence.length, 3);
    const links = (source) => {
      const saved = evidence.find((item) => item.ref === source.ref);
      assert.deepEqual(identity(saved), identity(source));
      return saved.links;
    };
    assert.deepEqual(links(lead), []);
    assert.equal(links(extra).length, 1);
    assert.equal(links(extra)[0].complements, lead.ref);
    assert.equal(links(extra)[0].why, reason);
    assert.equal(links(alternative).length, 1);
    const [proposal] = links(alternative);
    assert.equal(proposal.replaces, lead.ref);
    assert.equal(proposal.why, comparison);
    assert.equal(proposal.preferred ?? false, preferred);
  }
  const privateNote = 'Private pin note, kept out of model context.';
  await at('#results [data-ref="' + pin.ref + '"]').click();
  await openShortlist();
  await at('.note textarea').fill(privateNote);

  // Finish in the background while a different chat and its shortlist are visible.
  await send('Find the first precedent.');
  await expect(at('#active')).toBeVisible();
  await openShortlist();
  await at('#new').click();
  await openShortlist();
  release();
  await expect(at('#active')).toBeHidden({ timeout: 15000 });
  await expect(rows).toHaveCount(0);
  assert.deepEqual((await exported()).evidence, []);
  await at('#recent button').filter({ hasText: 'C35' }).click();
  await expect(at('#evidence-panel #pins-view')).toBeVisible();
  await expect(rows).toHaveCount(1);
  await expect(row(lead.ref)).toBeVisible();
  const followup = await send('What else supports it?');
  assert.deepEqual(followup.evidence.map(identity), [identity(lead)]);
  const third = await send('Is there a better source?');
  assert.deepEqual(third.evidence.map(identity), [identity(lead), identity(extra)]);
  await openShortlist();
  await expect(rows).toHaveCount(3);
  await expect(row(extra.ref)).toContainText('Complements');
  await expect(row(alternative.ref)).toContainText('Proposed replacement');
  await row(lead.ref).locator('.choose-source').click();
  await expect(at('#agent-view .message.assistant').last()).toBeVisible();
  await at('#panel-close').click();
  await expect(at('#evidence-panel')).toBeHidden();
  const cited = at('.citations').filter({ hasText: extra.ref });
  await cited.locator('summary').click();
  await cited.locator('.choose-source').click();
  await at('#compare-open').click();
  await expect(at('.source-panel .reference')).toHaveText([lead.ref, extra.ref]);
  await at('#close').click();
  await openShortlist();
  await expect(row(extra.ref).locator('.choose-source')).toHaveAttribute('aria-pressed', 'true');
  await expect(at('#pin-count')).toHaveText('1');
  checkEvidence(await exported(), false);
  const prefer = row(alternative.ref).locator('.prefer');
  await prefer.click();
  await expect(row(alternative.ref)).toContainText('Preferred');
  await page.reload();
  await expect(row(alternative.ref)).toContainText('Preferred', { timeout: 15000 });
  await expect(row(lead.ref)).toBeVisible();
  checkEvidence(await exported(), true);
  checkEvidence(await send('Check the preferred source.'), true);
  await openShortlist();
  await prefer.click();
  await expect(row(alternative.ref)).toContainText('Proposed replacement');

  // Six subsequent answers have no citations. By turn ten, all three cited answers
  // have fallen outside the 12-message history, yet their links must remain usable.
  for (let n = 5; n <= 10; n++) checkEvidence(await send('Follow-up ' + n), false);
  assert.equal(calls[9].history.length, 12);
  assert.ok(!JSON.stringify(calls[9].history).includes(lead.ref));
  assert.ok(!JSON.stringify(calls).includes(privateNote));
  for (const payload of calls) assert.deepEqual(payload.pins, [pin.ref]);
  await openShortlist();
  await expect(rows).toHaveCount(3);
  await expect(at('.note textarea')).toHaveValue(privateNote);
  const data = await exported();
  checkEvidence(data, false);
  assert.deepEqual(data.shortlist.map(identity), [identity(pin)]);
  assert.equal(data.shortlist[0].note, privateNote);
  // Older investigations stored only the answer text if the Agent tab was hidden.
  await page.evaluate(() => {
    const key = Object.keys(localStorage).find((name) => name.startsWith('pl-session-v1-'));
    const state = JSON.parse(localStorage.getItem(key));
    const item = state.saved.find((i) => i.id === state.active);
    const first = item.messages.find((m) => m.role === 'assistant');
    delete first.citations;
    delete first.unresolved;
    localStorage.setItem(key, JSON.stringify(state));
  });
  await page.reload();
  await expect(rows).toHaveCount(3, { timeout: 15000 });
  checkEvidence(await exported(), false);
  for (const width of [390, 320]) {
    await page.setViewportSize({ width, height: 820 });
    await row(alternative.ref).scrollIntoViewIfNeeded();
    for (const selector of ['#evidence', '#evidence-panel', '#feed', 'main']) {
      const excess = await at(selector).evaluate((el) => el.scrollWidth - el.clientWidth);
      assert.ok(excess <= 2, selector + ' overflows by ' + excess + ' at ' + width);
    }
  }
  await page.setViewportSize(desktop);
  await at('#manage').click();
  await at('#body button').filter({ hasText: 'Start a fresh run' }).click();
  await expect(at('#crumb')).toContainText('Run 2');
  await openShortlist();
  await expect(rows).toHaveCount(0);
  const fresh = await send('Start again.');
  assert.deepEqual(fresh.evidence, []);
  assert.deepEqual(fresh.pins, []);
  assert.deepEqual(fresh.history, []);
  // A stale tab must leave newer stored evidence alone.
  await page.evaluate(() => {
    const key = Object.keys(localStorage).find((name) => name.startsWith('pl-session-v1-'));
    const state = JSON.parse(localStorage.getItem(key));
    state.saved[0].draft = 'Newer draft in another tab';
    localStorage.setItem(key, JSON.stringify(state));
  });
  await at('#question').fill('Stale draft');
  await expect(at('#notice')).toContainText('Another tab');
  await page.reload();
  await expect(at('#question')).toHaveValue('Newer draft in another tab');
  assert.deepEqual(errors, []);
  console.log('Passed background citations, links, preference, undo, long history, export and isolation.');
}

(async () => {
  const browser = await chromium.launch({ channel: process.env.PILOT_BROWSER || 'chrome', headless: true });
  try {
    await run(browser);
  } finally {
    await browser.close();
  }
})().catch((err) => {
  console.error(err);
  process.exitCode = 1;
});
