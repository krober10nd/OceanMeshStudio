// Deleting a constraint set: Delete set asks when it has hand edits, step 4 goes back to its number, Generate mesh
// lists none, Undo delete brings it back; the cross on its row in the layer list deletes it too.
module.exports = async (page, h) => {
  await page.evaluate(() => { setStage(1); S.nests = []; ensureNest(); renderNests(); });
  await page.evaluate(async () => { await buildDomain(); }); await h.idle();
  await page.evaluate(async () => { await buildEdgefx(); }); await h.idle();
  await page.click('#hfprev'); await h.idle();
  await page.waitForFunction(() => S.hf && S.hf.sets && S.hf.sets.length === 1);
  h.ok(await page.evaluate(() => $('stc').classList.contains('done')), 'step 4 done');
  // one hand edit, so deleting asks
  await page.evaluate(async () => { const s = S.hf.sets[0]; const r = await post('/api/constraints/edit', { nest: 0, op: 'move', i: 1, x: s.xy[1][0] + 1e-6, y: s.xy[1][1] }); setHf(r); });
  await page.evaluate(() => { window.__asked = []; window.confirm = (m) => { window.__asked.push(m); return true; }; });
  await page.click('#csetlist .csdel');
  await page.waitForFunction(() => S.hf.sets.length === 0);
  h.ok(await page.evaluate(() => window.__asked[0] === 'Delete the set for nest 1 and its 1 hand edit?'), 'asked: ' + await page.evaluate(() => window.__asked[0]));
  h.ok(await page.evaluate(() => $('stc').textContent === '4' && !$('stc').classList.contains('done')), 'step 4 shows its number again');
  h.ok(/were deleted/.test(await page.$eval('#gensets', e => e.textContent)), 'Generate mesh lists no sets: ' + await page.$eval('#gensets', e => e.textContent));
  // undo
  await page.click('#csrestore');
  await page.waitForFunction(() => S.hf.sets.length === 1);
  h.ok(await page.evaluate(() => S.hf.sets[0].edited === 1 && $('gensets').querySelectorAll('input[data-nest]').length === 1), 'Undo delete brings the set back with its edit');
  // the cross on its row in the layer list
  await page.waitForSelector('.csrm', { timeout: 10000 });
  await page.click('.csrm');
  await page.waitForFunction(() => S.hf.sets.length === 0);
  h.ok(await page.evaluate(() => window.__asked.length === 2), 'the cross deletes it too, after asking');
};
