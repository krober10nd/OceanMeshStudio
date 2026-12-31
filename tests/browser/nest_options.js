// Nests: options that need an elevation model are disabled without one, the boundary spacing is explained in metres,
// and P and B draw a nest.
module.exports = async (page, h) => {
  await page.evaluate(() => { setStage(1); S.nests = []; ensureNest(); newNest('extent', 'inner'); S.nests[0].h0 = 30; S.nests[1].h0 = 30; S.nests[1].dems = []; S.curNest = 1; S.nests[1].size = { ...S.nests[1].size, use_wl: true, wl: '30', dt: '2', max_el: '500 0 10; 900 10 50' }; renderNests(); openSection('b-efx'); });
  const dis = (k) => page.evaluate((k) => document.querySelector(`#efxform [data-k="${k}"]`).disabled, k);
  for (const k of ['use_wl', 'wl', 'use_slp', 'slp', 'fl', 'use_ch', 'ch', 'dt', 'cr_max', 'bounds']) h.ok(await dis(k), k + ' is disabled in the nest without a model');
  h.ok(!(await dis('shore')) && !(await dis('g')) && !(await dis('max_el')), 'the others are not');
  h.ok(await page.evaluate(() => document.querySelectorAll('#efxform .needdem:not(.nodem)').length === 5 && /not used: needs an elevation model/.test(document.querySelector('[data-nodem="max_el"]').textContent)), 'each says why');
  h.ok(await page.evaluate(() => { const z = buildRequest().nests[1].size; return !z.use_wl && !z.dt && z.max_el === '' && S.nests[1].size.wl === '30' && S.nests[1].size.use_wl && S.nests[1].size.dt === '2'; }), 'what was typed is kept but not used');
  if (process.env.SHOT) { await page.waitForTimeout(400); await page.screenshot({ path: process.env.SHOT + '/nodem.png' }); }
  await page.evaluate(() => { S.curNest = 0; renderEfxNestSelect(); });
  h.ok(!(await dis('use_wl')) && !(await dis('dt')) && await page.evaluate(() => !document.querySelector('#efxform .needdem')), 'nest 1 has a model: all of them are available');
  await page.evaluate(() => { S.curNest = 1; S.nests[1].dems = [demLayers()[0].info.id]; renderNests(); });
  h.ok(!(await dis('use_wl')) && await page.evaluate(() => buildRequest().nests[1].size.use_wl === true && document.querySelector('#efxform [data-k="wl"]').value === '30'), 'given a model, they return with what was typed');

  const has = () => page.evaluate(() => !!document.querySelector('#efxform [data-k="cr_min"]')), size = () => page.evaluate(() => buildRequest().nests[1].size);
  h.ok(!(await has()), 'no smallest Courant number for ADCIRC'); await page.selectOption('#efxform [data-k="model"]', 'schism');
  h.ok(await has() && await dis('cr_max'), 'for SCHISM there is one, and no largest'); h.ok(await page.evaluate(() => { const f = $('efxform'); return f.scrollWidth <= f.clientWidth + 1; }), 'and the settings are no wider than their panel'); await page.fill('#efxform [data-k="cr_min"]', '0.3'); await page.press('#efxform [data-k="cr_min"]', 'Tab'); h.ok((await size()).cr_min === 0.3 && (await size()).model === 'schism', 'and it is used');
  await page.selectOption('#efxform [data-k="model"]', 'adcirc'); h.ok(!(await has()) && !(await size()).cr_min, 'back to ADCIRC, it is gone');
  await page.evaluate(() => { S.nests[1].size.cr_min = 0.1; renderEfxForm(); }); h.ok(await has() && (await size()).cr_min === 0.1, 'a project that has one for ADCIRC shows it'); await page.evaluate(() => { S.nests[1].size.cr_min = ''; renderEfxForm(); });

  await page.evaluate(() => openSection('b-nests'));
  const txt = () => page.evaluate(() => $('spacinginfo').textContent.replace(/\s+/g, ' '));
  h.ok(/h0: 15 m/.test(await txt()) && /under 11 m/.test(await txt()) && /over 23 m/.test(await txt()), 'spacing explained in metres: ' + await txt());
  await page.evaluate(() => { const i = document.querySelectorAll('#nestlist .h0')[1]; i.value = 400; i.dispatchEvent(new Event('change', { bubbles: true })); });
  h.ok(/nest 1 ?15 m ?11 m ?23 m ?nest 2 ?200 m ?150 m ?300 m/.test(await txt()), 'one row per h0: ' + await txt());
  if (process.env.SHOT) { await page.evaluate(() => $('spacinginfo').scrollIntoView({ block: 'end' })); await page.waitForTimeout(300); await page.screenshot({ path: process.env.SHOT + '/spacing.png' }); }

  await page.focus('#nestlist .nm'); await page.keyboard.type('pb');
  h.ok(await page.evaluate(() => /pb/.test(document.querySelector('#nestlist .nm').value) && !S.drawing), 'typing p and b in a name starts nothing');
  await page.evaluate(() => { document.activeElement.blur(); openSection('b-gen'); $('b-nests').open = false; }); await page.waitForTimeout(150);
  await page.keyboard.press('b'); h.ok(await page.evaluate(() => S.drawing && S.drawing.kind === 'box' && S.drawing.purpose === 'nest' && $('b-nests').open), 'B draws a nest box and opens its step'); await page.keyboard.press('b');
  await page.keyboard.press('p'); h.ok(await page.evaluate(() => S.drawing && S.drawing.kind === 'poly' && S.drawing.purpose === 'nest'), 'P a nest polygon'); await page.keyboard.press('Escape');
  // editing points of a line
  const id = await page.evaluate(() => [...S.layerGL.values()].find(L => L.role === 'constraint').info.id);
  await page.evaluate((id) => startVectorEdit(id), id); await page.waitForFunction(() => S.vedit, null, { timeout: 5000 });
  await page.keyboard.press('b'); h.ok(await page.evaluate(() => S.drawing && S.drawing.purpose === 'vedit-area' && S.drawing.kind === 'box'), 'while editing points, B draws the box of points to delete');
  await page.keyboard.press('b'); h.ok(await page.evaluate(() => !S.drawing && S.vedit), 'and again cancels');
  await page.evaluate(() => { stopVectorEdit(); S.nests.splice(1, 1); S.curNest = 0; S.nests[0].h0 = 1500; S.nests[0].window = 0; S.nests[0].dems = []; S.nests[0].size = { ...S.nests[0].size, use_wl: true, dt: 'auto', g: '0.2 -50 0; 0.3 0 10' }; renderNests(); });
  await page.evaluate(() => buildDomain()); await h.idle(); await page.evaluate(() => buildEdgefx()); await h.idle();
  h.ok(await page.evaluate(() => S.build.efx), 'the size function builds without an error');
};
