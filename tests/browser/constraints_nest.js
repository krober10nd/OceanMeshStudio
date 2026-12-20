// A constraint layer assigned to nest 2 is enforced only there: the outer nest's part is left out and not drawn.
module.exports = async (page, h) => {
  const ids = await page.evaluate(() => Object.fromEntries([...S.layerGL.values()].map(L => [L.info.name, +L.info.id])));
  await page.evaluate((ids) => { setStage(1); S.nests = []; newNest(ids["domain"], "outer"); newNest(ids["nest outline"], "inner"); S.nests.forEach(n => n.window = 0); renderNests(); renderRoles(); }, ids);
  let c = await page.evaluate(() => S.nests.map(n => nestConstraints(n)));
  h.ok(JSON.stringify(c) === JSON.stringify([[], [ids.levee]]) , 'the levee (centre in nest 2) is nest 2\'s only: ' + JSON.stringify(c));
  h.ok(/enforced in nest 2/.test(await page.$eval('#roles', e => e.textContent)), 'Inputs row says where it is enforced');
  await page.evaluate(async () => { await buildDomain(); }); await h.idle();
  await page.evaluate(async () => { await buildEdgefx(); }); await h.idle();
  await page.evaluate(() => openSection('b-gen')); await page.click('#hfprev'); await h.idle();
  await page.waitForFunction(() => S.hf && S.hf.stats);
  const st = await page.evaluate(() => S.hf.stats);
  h.ok(st.outside_nest > 0, `points outside nest 2 left out: ${st.outside_nest}`);
  const inNest = await page.evaluate(() => { const a = llToMerc(-75.5, 38.7), b = llToMerc(-75.1, 38.3); return S.hf.points.every(p => p[0] >= a[0] - 1e-9 && p[0] <= b[0] + 1e-9 && p[1] >= a[1] - 1e-9 && p[1] <= b[1] + 1e-9); });
  h.ok(inNest, 'every kept point lies in nest 2');
  h.ok(await page.evaluate(() => !S.hf.dropped.some(d => d.reason === 'outside_nest')), 'the outer part is not drawn');
  h.ok(/levee/.test(await page.$eval('#hftable', e => e.textContent)) && /nest 2/.test(await page.$eval('#hftable', e => e.textContent)), 'table names the nest');
};
