// Constraints kept and dropped: legend, per-layer table, original lines hidden, after generation the edge check.
module.exports = async (page, h) => {
  await page.evaluate(async () => { setStage(1); S.nests = []; ensureNest(); S.nests[0].window = 0; await buildDomain(); });
  await h.idle();
  await page.evaluate(async () => { await buildEdgefx(); }); await h.idle();
  await page.evaluate(() => openSection('b-con'));
  await page.click('#hfprev'); await h.idle();
  await page.waitForFunction(() => S.hf && S.hf.per_layer && S.hf.per_layer.length);
  const info = await page.$eval('#hfinfo', e => e.textContent);
  h.ok(/kept \(element edges\)/.test(info) && /near the boundary/.test(info), 'legend: ' + info.slice(0, 200));
  const width = await page.evaluate(() => { const p = $('hfbox').getBoundingClientRect(); return [...$('hfbox').querySelectorAll('*')].every(e => e.getBoundingClientRect().right <= p.right + 1); });
  h.ok(width, 'nothing runs past the panel');
  const table = await page.$eval('#hftable', e => e.textContent);
  h.ok(/roads/.test(table), 'per-layer table: ' + table.slice(0, 160));
  h.ok(await page.evaluate(() => S.hf.dropped.some(d => d.reason === 'near_boundary')), 'dropped pieces near the boundary are drawn');
  const L = await page.evaluate(() => { const L = [...S.layerGL.values()].find(x => x.role === 'constraint'); return hideConstraintLayer(L); });
  h.ok(L === true, 'the original constraint lines are hidden while previewing');
  await page.click('#hforig');
  h.ok(await page.evaluate(() => !hideConstraintLayer([...S.layerGL.values()].find(x => x.role === 'constraint'))), 'a tick shows them again');
  await page.evaluate(() => openSection('b-gen'));
  await page.fill('#gitmax', '15');
  await page.evaluate(() => { window.confirm = () => true; generateMesh(); });
  await page.waitForFunction(() => !S.build.running && S.meta.has_mesh, null, { timeout: 120000 });
  await page.waitForTimeout(500);
  h.ok(await page.evaluate(() => Array.isArray(S.hf.missing)), 'after generation the edge check is kept: ' + await page.evaluate(() => S.hf.missing.length) + ' segments not edges');
};
