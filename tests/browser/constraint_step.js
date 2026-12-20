// Build step 4: constraint sets per nest, listed with their status; Generate mesh chooses them; a change to the
// sizes marks them out of date, and rebuilding an edited set asks first.
module.exports = async (page, h) => {
  await page.evaluate(() => { setStage(1); S.nests = []; ensureNest(); S.nests[0].window = 0; renderNests(); });
  await page.evaluate(async () => { await buildDomain(); }); await h.idle();
  await page.evaluate(async () => { await buildEdgefx(); }); await h.idle();
  h.ok(await page.evaluate(() => $('b-con').open), 'with a constraint layer, step 4 opens after the size function');
  h.ok(await page.evaluate(() => /4\s*Constraints/.test($('b-con').querySelector('summary').textContent.replace(/\s+/g, ' ')) || $('stc').textContent === '4'), 'step 4 is Constraints');
  h.ok(await page.evaluate(() => $('st4').textContent === '5' && $('st5').textContent === '6'), 'Generate is 5, Next steps 6');
  await page.click('#hfprev'); await h.idle();
  await page.waitForFunction(() => S.hf && S.hf.sets && S.hf.sets.length === 1);
  h.ok(await page.evaluate(() => $('stc').classList.contains('done')), 'step 4 done');
  h.ok(/constraints, nest 1/.test(await page.$eval('#csetlist', e => e.textContent)), 'set listed');
  h.ok(await page.evaluate(() => [...document.querySelectorAll('#gensets input')].map(c => c.checked).join()) === 'true', 'Generate mesh ticks the set');
  // a size change: out of date
  await page.evaluate(() => { S.nests[0].size.max_el = 5000; });
  await page.evaluate(async () => { await buildEdgefx(); }); await h.idle(); await page.waitForTimeout(300);
  h.ok(await page.evaluate(() => S.hf.sets[0].stale && $('stc').classList.contains('stale')), 'the set and step 4 are out of date after the size function changed');
  h.ok(/out of date/.test(await page.$eval('#csetlist', e => e.textContent)), 'row says out of date');
  h.ok(await page.evaluate(() => [...document.querySelectorAll('#gensets input')].every(c => !c.checked)), 'an out-of-date set is not ticked for generation');
  // an edit, then a rebuild asks before discarding it
  await page.evaluate(async () => { startCsEdit(0); const s = csSet(); await csEdit({ op: 'delete_edge', k: 0 }); });
  h.ok(await page.evaluate(() => S.hf.sets[0].edited === 1), 'edit counted');
  let asked = '';
  await page.evaluate(() => { window.__asked = ''; window.confirm = (m) => { window.__asked = m; return false; }; });
  await page.evaluate(async () => { await hfPreview(); });
  asked = await page.evaluate(() => window.__asked);
  h.ok(/^Discard 1 hand edit\?/.test(asked), 'rebuild asks: ' + asked);
  h.ok(await page.evaluate(() => S.hf.sets[0].edited === 1), 'declined: the edit stays');
  await page.evaluate(() => { window.confirm = () => true; });
  await page.evaluate(async () => { await hfPreview(); }); await h.idle();
  h.ok(await page.evaluate(() => S.hf.sets[0].edited === 0 && !S.hf.sets[0].stale), 'accepted: rebuilt and up to date');
};
