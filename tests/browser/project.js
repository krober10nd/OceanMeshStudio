// Project round trip: stack order and exclusions, wind settings and the nest plan come back.
module.exports = async (page, h) => {
  await page.evaluate(() => { setStage(2); openSection('i-nest'); });
  await page.evaluate(async (p) => { await addNestMesh(p); }, process.env.NEST1);
  await page.evaluate(() => { const s = S.nestPlan[0].settings; s.gap = 5; s.lock_unit = 'metres'; s.lock_m = 7000; });
  await page.evaluate(() => { moveDem(demLayers()[1].info.id, 0); S.demOff.add(+demLayers()[0].info.id); afterDemOrder(); });
  const order = await page.evaluate(() => demLayers().map(L => L.info.name).join());
  await page.evaluate(() => { openSection('i-f15'); $('f15nws').value = '8'; $('f15ramp').value = '1.5'; $('f15storm').value = '7'; });
  await page.evaluate(async (p) => { const r = await post('/api/project/save', { path: p, overwrite: true, include_mesh: true, ...projectPayload() }); if (!r.ok) throw new Error(r.message); }, process.env.PROJ);
  await page.evaluate(async (p) => { window.confirm = () => true; await openProject(p); }, process.env.PROJ); await h.idle(); await page.waitForTimeout(500);
  h.ok(await page.evaluate(() => demLayers().map(L => L.info.name).join()) === order, 'stack order kept: ' + order);
  h.ok(await page.evaluate(() => S.demOff.size === 1), 'left-out model kept');
  h.ok(await page.evaluate(() => S.nestPlan.length === 1 && S.nestPlan[0].settings.gap === 5 && S.nestPlan[0].settings.lock_m === 7000), 'nest plan and settings kept');
  h.ok(await page.evaluate(() => $('f15nws').value === '8' && $('f15ramp').value === '1.5' && $('f15storm').value === '7'), 'wind settings kept');
};
