// Out-of-date results: they leave the map and the Layers panel as soon as a setting they depend on changes, come back
// when it is put back (nothing rebuilt), and a mesh is hidden, never deleted.
module.exports = async (page, h) => {
  const roles = () => page.evaluate(() => [...new Set([...S.layerGL.values()].filter(L => L.info.generated && L.role !== 'bc').map(L => L.role))].sort().join());
  const badge = (id) => page.evaluate((id) => { const b = $(id); return b.classList.contains('done') ? 'done' : b.classList.contains('stale') ? 'stale' : 'todo'; }, id);
  const badges = async () => (await Promise.all(['st2', 'st3', 'st4'].map(badge))).join();
  const h0 = async (v) => { await page.evaluate((v) => { openSection('b-nests'); const i = document.querySelector('#nestlist .h0'); i.value = v; i.dispatchEvent(new Event('change', { bubbles: true })); }, v); await page.waitForTimeout(80); };
  const inputs = () => page.evaluate(() => [...S.layerGL.values()].filter(L => !L.info.generated).map(L => L.info.id + ':' + L.info.n_points).sort().join());
  let builds = 0; page.on('request', r => { if (/api\/build\/(domain|edgefx|constraints)$/.test(r.url())) builds++; });
  const sets = () => page.evaluate(() => S.hf.sets.map(s => (s.stale ? 'stale' : 'ok') + (csShown(s) ? '+shown' : '+off')).join());

  await page.evaluate(() => { setStage(1); S.nests = []; ensureNest(); S.nests[0].window = 0; renderNests(); });
  await page.evaluate(() => buildDomain()); await h.idle(); await page.evaluate(() => buildEdgefx()); await h.idle();
  await page.click('#hfprev'); await h.idle(); await page.waitForFunction(() => S.hf && S.hf.sets && S.hf.sets.length === 1);
  await page.evaluate(() => { openSection('b-gen'); $('gitmax').value = 15; window.confirm = () => true; generateMesh(); });
  await page.waitForFunction(() => !S.build.running && S.meta.has_mesh, null, { timeout: 120000 }); await h.idle(); await page.waitForTimeout(300);
  await page.evaluate(() => { setStage(1); if (!$('showmesh').checked) { $('showmesh').checked = true; $('showmesh').dispatchEvent(new Event('change')); } });
  h.ok(await roles() === 'edgefx,prepared,region' && await badges() === 'done,done,done' && await sets() === 'ok+shown', 'everything is built and up to date: ' + await roles() + ' ' + await badges() + ' ' + await sets());
  const inp = await inputs(), nodes = await page.evaluate(() => S.meta.nodes), v0 = await page.evaluate(() => document.querySelector('#nestlist .h0').value), b0 = builds;

  await h0(String(+v0 * 1.5));
  h.ok(await roles() === '' && await badges() === 'stale,stale,stale' && await sets() === 'stale+off', 'h0 changed: boundary, region, size function and set are off the map and the panel: ' + await roles() + ' ' + await badges() + ' ' + await sets());
  h.ok(await page.evaluate(() => !$('showmesh').checked && $('meshstale').style.display !== 'none' && S.meta.has_mesh && $('legend').style.display === 'none' && document.querySelector('.hfvis').disabled), 'the mesh is hidden and marked, not deleted; its colour bar goes too');
  h.ok(await page.evaluate(() => $('bgen').disabled && $('bdominfo').style.display === 'none'), 'Generate waits for a rebuild; the old counts are gone');
  h.ok(await inputs() === inp, 'the input layers are untouched');
  await page.evaluate(() => $('showmesh').scrollIntoView()); await page.click('#showmesh');
  await page.evaluate(() => afterLayersChanged()); h.ok(await page.evaluate(() => $('showmesh').checked), 'ticking the mesh shows it, and it stays shown');
  await h0(String(+v0 * 1.7)); h.ok(await page.evaluate(() => !$('showmesh').checked), 'the next change hides it again');
  await page.evaluate(() => setStage(2)); h.ok(await page.evaluate(() => $('showmesh').checked), 'the Improve stage shows it');
  await page.evaluate(() => setStage(1));

  await h0(v0);
  h.ok(await roles() === 'edgefx,prepared,region' && await badges() === 'done,done,done' && await sets() === 'ok+shown' && builds === b0, 'h0 put back: all of it returns, nothing rebuilt: ' + await roles() + ' ' + await badges() + ' ' + await sets());
  h.ok(await page.evaluate((n) => $('showmesh').checked && $('meshstale').style.display === 'none' && S.meta.nodes === n && !$('bgen').disabled, nodes), 'the mesh is back too');

  const size = async (v) => { await page.evaluate((v) => { S.nests[0].size.g = v; staleEfx(); }, v); await page.waitForTimeout(50); };
  const g0 = await page.evaluate(() => S.nests[0].size.g); await size('0.11');
  h.ok(await roles() === 'prepared,region' && await badge('st2') === 'done' && await badge('st3') === 'stale', 'gradation changed: only the size function and what follows leave');
  await size(g0); h.ok(await roles() === 'edgefx,prepared,region', 'and return');

  await page.evaluate(() => { S.nests[0].name = 'another name'; staleDomain(); }); h.ok(await badges() === 'done,done,done', 'a new name changes nothing');

  // the constraint line: an edit, then undo
  const lid = await page.evaluate(() => [...S.layerGL.values()].find(L => L.role === 'constraint').info.id);
  await page.evaluate(async (id) => { S.vedit = { id, parts: [] }; await vectorEdit({ op: 'delete', part: 0, index: 20 }); }, lid);
  h.ok(await badges() === 'done,done,stale' && await sets() === 'stale+off', 'a constraint line edited: only the set and the mesh: ' + await badges() + ' ' + await sets());
  await page.evaluate(async () => { await vectorEdit({ op: 'undo' }); S.vedit = null; });
  h.ok(await badges() === 'done,done,done' && await sets() === 'ok+shown', 'undo makes them current again: ' + await badges() + ' ' + await sets());

  // a set with hand edits keeps its row and count; ticked for Generate it shows
  await page.evaluate(async () => { const s = S.hf.sets[0]; setHf(await post('/api/constraints/edit', { nest: s.nest, op: 'delete_node', i: 3 })); });
  h.ok(await page.evaluate(() => S.hf.sets[0].edited === 1), 'the set has a hand edit');
  await h0(String(+v0 * 1.5));
  h.ok(await sets() === 'stale+off' && await page.evaluate(() => /1 hand edit kept/.test($('csetlist').textContent)), 'a set with hand edits is off the map, listed with its count');
  await page.evaluate(() => { const c = document.querySelector('#gensets input'); c.checked = true; c.dispatchEvent(new Event('change', { bubbles: true })); });
  h.ok(await sets() === 'stale+shown', 'ticked under Generate mesh, it is on the map');

  // rebuilt: new layers, no copies of the old ones, also when the first value returns
  await page.evaluate(() => buildDomain()); await h.idle();
  h.ok(await roles() === 'prepared,region' && await page.evaluate(() => [...S.layerGL.values()].filter(L => L.role === 'prepared').length === 1 && S.staleGL.size <= 1), 'the rebuilt domain shows once');
  await h0(v0); h.ok(await roles() === '', 'the first h0 is now the change');

  // reload: the last build comes back with its own settings, up to date
  await page.reload(); await page.waitForFunction(() => window.__ready === true, null, { timeout: 60000 }); await page.evaluate(() => setStage(1));
  h.ok(await page.evaluate((v) => S.nests.length === 1 && Math.abs(+S.nests[0].h0 - v * 1.5) < 1e-6, +v0) && await roles() === 'prepared,region' && await badge('st2') === 'done', 'after a reload the settings of the last build are back: ' + await roles() + ' ' + await badges());
  h.ok(await page.evaluate(() => !$('showmesh').checked && $('meshstale').style.display !== 'none'), 'the mesh, made with other settings, is still marked and hidden');
};
