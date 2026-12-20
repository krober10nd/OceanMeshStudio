// Build steps: an opened step moves to the top of the panel, a finished step shows only its own layers,
// and each step's badge is a green check when up to date and a red cross when it must be run again.
module.exports = async (page, h) => {
  // distance of the step's top from the panel's top; 0 also when the panel is scrolled as far as it goes and the step is in view
  const atTop = (id) => page.evaluate((id) => { const R = $('right'), d = $(id).getBoundingClientRect().top - R.getBoundingClientRect().top;
    return R.scrollTop >= R.scrollHeight - R.clientHeight - 1 && d >= -1 ? 0 : Math.abs(d); }, id);
  const visibleRoles = () => page.evaluate(() => [...new Set([...S.layerGL.values()].filter(L => L.visible).map(L => L.role))].sort());
  const badge = (id) => page.evaluate((id) => { const b = $(id); return (b.classList.contains('done') ? 'done' : b.classList.contains('stale') ? 'stale' : 'todo') + ':' + b.textContent; }, id);

  await page.evaluate(() => { setStage(1); S.nests = []; ensureNest(); S.nests[0].window = 0; renderNests(); });
  h.ok((await badge('st2')).startsWith('todo:2'), 'before building, step 2 shows its number: ' + await badge('st2'));
  await page.setViewportSize({ width: 1280, height: 520 });      // a short window, so the panel has to scroll
  await page.evaluate(() => { $('right').scrollTop = 0; });
  await page.click('#b-gen > summary'); await page.waitForTimeout(200);
  h.ok(await atTop('b-gen') < 3 && await page.evaluate(() => $('right').scrollTop > 0), 'a step opened by clicking moves to the top: ' + await atTop('b-gen'));

  await page.evaluate(async () => { await buildDomain(); }); await h.idle(); await page.waitForTimeout(200);
  h.ok(JSON.stringify(await visibleRoles()) === JSON.stringify(['prepared', 'region']), 'after the domain only its boundary and region show: ' + await visibleRoles());
  h.ok(await page.evaluate(() => !$('showmesh').checked), 'the mesh is hidden while building');
  h.ok(await page.evaluate(() => getComputedStyle($('island')).display === 'none'), 'no empty mesh quality box before there is a mesh');
  h.ok(await atTop('b-efx') < 3, 'the size step opened at the top: ' + await atTop('b-efx'));
  h.ok((await badge('st2')) === 'done:\u2713', 'step 2 is a green check: ' + await badge('st2'));

  await page.evaluate(async () => { await buildEdgefx(); }); await h.idle(); await page.waitForTimeout(200);
  h.ok(JSON.stringify(await visibleRoles()) === JSON.stringify(['edgefx', 'prepared']), 'after the size function only it and the boundary show: ' + await visibleRoles());
  h.ok(await page.evaluate(() => $('b-gen').open), 'the generate step opens next');
  h.ok(await atTop('b-gen') < 3, 'and sits at the top: ' + await atTop('b-gen'));
  h.ok((await badge('st3')) === 'done:\u2713', 'step 3 is a green check');

  // a change in an earlier step marks the later ones to be run again
  await page.evaluate(() => { openSection('b-nests'); const i = document.querySelector('#nestlist .h0'); i.value = String(+i.value * 1.5); i.dispatchEvent(new Event('change')); });
  h.ok((await badge('st2')) === 'stale:\u2715' && (await badge('st3')) === 'stale:\u2715', 'changing h0 puts red crosses on steps 2 and 3: ' + await badge('st2') + ' ' + await badge('st3'));
  await page.evaluate(async () => { await buildDomain(); }); await h.idle();
  h.ok((await badge('st2')) === 'done:\u2713' && (await badge('st3')) === 'stale:\u2715', 'rebuilding the domain clears its cross, step 3 still to redo');
  await page.evaluate(async () => { await buildEdgefx(); }); await h.idle();

  await page.fill('#gitmax', '10');
  await page.evaluate(() => { window.confirm = () => true; generateMesh(); });
  await page.waitForFunction(() => !S.build.running && S.meta.has_mesh, null, { timeout: 120000 });
  await page.waitForTimeout(500);
  const vr = await visibleRoles();
  h.ok(vr.every(r => r === 'bc'), 'after generation only the mesh and its boundaries show: ' + vr);
  h.ok(await page.evaluate(() => $('showmesh').checked), 'the mesh is shown');
  h.ok(await page.evaluate(() => getComputedStyle($('island')).display !== 'none'), 'the mesh quality box appears with the mesh');
  h.ok((await badge('st4')) === 'done:\u2713', 'step 4 is a green check: ' + await badge('st4'));
  h.ok(await atTop('b-next') < 3, 'next steps at the top: ' + await atTop('b-next'));

  await page.evaluate(() => { openSection('b-nests'); const i = document.querySelector('#nestlist .h0'); i.value = String(+i.value * 2); i.dispatchEvent(new Event('change')); });
  h.ok((await badge('st4')) === 'stale:\u2715', 'a nest change after generation marks the mesh out of date: ' + await badge('st4'));
  // ticking a layer back on still works
  await page.evaluate(() => { const L = [...S.layerGL.values()].find(x => x.role === 'shoreline'); L.visible = true; renderLayerList(); redraw(); });
  h.ok((await visibleRoles()).includes('shoreline'), 'layers can be turned back on');
};
