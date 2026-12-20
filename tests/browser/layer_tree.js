// Layers grouped by mesh: the current build before generation, the mesh's branch in build order after it, an
// input's uses highlighted, and the earlier mesh kept when a new one is generated.
module.exports = async (page, h) => {
  const branches = () => page.evaluate(() => [...document.querySelectorAll('#layers-built .branch')].map(b => ({
    key: b.dataset.key, title: b.querySelector('.bh b').textContent, open: b.querySelector('.bb').style.display !== 'none',
    steps: [...b.querySelectorAll('.bstep')].map(s => s.querySelector('.bc').textContent.replace(/\s+/g, ' ').trim()),
    hl: [...b.querySelectorAll('.bstep')].map(s => s.classList.contains('hl')) })));
  await page.evaluate(() => { setStage(1); S.nests = []; ensureNest(); S.nests[0].window = 0; renderNests(); });
  await page.evaluate(async () => { await buildDomain(); }); await h.idle();
  await page.evaluate(async () => { await buildEdgefx(); }); await h.idle();
  await page.click('#hfprev'); await h.idle();
  let b = await branches();
  h.ok(b.length === 1 && b[0].key === 'current' && b[0].open, 'before generation: one branch, the current build: ' + JSON.stringify(b.map(x => x.title)));
  h.ok(/domain boundary/.test(b[0].steps[0]) && /meshing region/.test(b[0].steps[1]) && /mesh size/.test(b[0].steps[2]) && /constraints, nest 1/.test(b[0].steps[3]),
    'in build order: ' + b[0].steps.map(s => s.slice(0, 30)).join(' | '));
  h.ok(/from coarse, domain/.test(b[0].steps[0]) || /from domain, coarse/.test(b[0].steps[0]), 'each step names its inputs: ' + b[0].steps[0].slice(0, 120));
  // generate
  await page.evaluate(() => { openSection('b-gen'); $('gitmax').value = 12; window.confirm = () => true; generateMesh(); });
  await page.waitForFunction(() => !S.build.running && S.meta.has_mesh, null, { timeout: 120000 }); await page.waitForTimeout(600);
  await page.evaluate(() => renderLayerList());
  b = await branches();
  h.ok(b.length === 1 && b[0].key === 'mesh' && /^Mesh '/.test(b[0].title), 'after generation: the mesh\'s branch: ' + JSON.stringify(b.map(x => x.title)));
  h.ok(/domain boundary/.test(b[0].steps[0]) && /mesh size/.test(b[0].steps[2]) && /constraints, nest 1/.test(b[0].steps[3]) && /^generated: [\d,]+ nodes/.test(b[0].steps[4]),
    'mesh branch in order: ' + b[0].steps.map(s => s.slice(0, 30)).join(' | '));
  // highlight an input's uses
  await page.evaluate(() => { const L = [...S.layerGL.values()].find(x => x.info.name === 'coarse'); S.hlInput = +L.info.id; S.branchOpen.mesh = false; renderLayerList(); });
  b = await branches();
  h.ok(b[0].open && b[0].hl[0] && b[0].hl[4] && !b[0].hl[2], 'clicking the shoreline highlights the boundary and the generation, not the size function: ' + JSON.stringify(b[0].hl));
  await page.evaluate(() => { S.hlInput = null; renderLayerList(); });
  // a later step joins the branch
  await page.evaluate(async () => { await post('/api/bc', { method: 'depth', depth: 5 }); await reloadMesh(false); renderLayerList(); });
  b = await branches();
  h.ok(/boundaries made/.test(b[0].steps[b[0].steps.length - 1]), 'a later step is listed last: ' + b[0].steps[b[0].steps.length - 1]);
  // a second mesh: the first becomes an earlier mesh
  await page.evaluate(() => { S.nests[0].size.max_el = 6000; });
  await page.evaluate(async () => { await buildEdgefx(); }); await h.idle();
  b = await branches();
  h.ok(b.some(x => x.key === 'current') && b.find(x => x.key === 'mesh').steps.some(s => /replaced by a newer build/.test(s)),
    'a rebuilt size function: the new one is the current build and the mesh branch shows the old one replaced');
  await page.evaluate(() => { openSection('b-gen'); $('gitmax').value = 12; generateMesh(); });
  await page.waitForFunction(() => !S.build.running && S.meta.has_mesh && S.meta.earlier && S.meta.earlier.length === 1, null, { timeout: 120000 });
  await page.waitForTimeout(600); await page.evaluate(() => renderLayerList());
  b = await branches();
  const e = b.find(x => x.key === 'earlier0');
  h.ok(e && !e.open && b.find(x => x.key === 'mesh'), 'the first mesh is now an earlier mesh, folded');
  h.ok(new Set(await page.evaluate(() => [...document.querySelectorAll('#layers-built .lyr')].map(r => r.querySelector('.ln') && r.querySelector('.ln').textContent))).size ===
       await page.evaluate(() => document.querySelectorAll('#layers-built .lyr').length), 'no layer is listed twice');
};
