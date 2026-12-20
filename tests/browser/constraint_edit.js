// Editing a constraint set by hand on the map: move (drag), insert, delete, join, draw a line, undo; the mesh keeps
// the edited set as it is.
module.exports = async (page, h) => {
  await page.evaluate(() => { setStage(1); S.nests = []; ensureNest(); S.nests[0].window = 0; renderNests(); });
  await page.evaluate(async () => { await buildDomain(); }); await h.idle();
  await page.evaluate(async () => { await buildEdgefx(); }); await h.idle();
  await page.click('#hfprev'); await h.idle();
  await page.waitForFunction(() => S.hf && S.hf.sets && S.hf.sets.length === 1);
  await page.evaluate(() => { const s = S.hf.sets[0]; const a = s.xy[0], b = s.xy[s.xy.length - 1];
    fitTo([Math.min(a[0], b[0]), Math.min(a[1], b[1]), Math.max(a[0], b[0]), Math.max(a[1], b[1])]); });
  await page.waitForTimeout(300);
  await page.click('#csetlist .csed');
  h.ok(await page.evaluate(() => S.cedit && S.cedit.tool === 'move' && $('csedit').style.display === 'block'), 'edit tools shown, Move chosen');
  const scr = (p) => page.evaluate((p) => { const r = $('map').getBoundingClientRect(), s = toScreen(p[0], p[1]); return [r.left + s[0], r.top + s[1]]; }, p);
  const set = () => page.evaluate(() => JSON.parse(JSON.stringify(S.hf.sets[0])));
  let s0 = await set();
  // move: drag node 2 by 25 px
  const [x, y] = await scr(s0.xy[2]);
  await page.mouse.move(x, y); await page.mouse.down(); await page.mouse.move(x + 12, y + 20, { steps: 4 }); await page.mouse.move(x + 15, y + 25); await page.mouse.up();
  await page.waitForFunction(() => S.hf.sets[0].edited === 1, null, { timeout: 10000 });
  let s1 = await set();
  h.ok(s1.points === s0.points && Math.hypot(s1.xy[2][0] - s0.xy[2][0], s1.xy[2][1] - s0.xy[2][1]) > 0, 'node moved by dragging');
  // undo
  await page.click('#csundo'); await page.waitForFunction(() => S.hf.sets[0].edited === 0);
  h.ok(JSON.stringify((await set()).xy[2]) === JSON.stringify(s0.xy[2]), 'undo puts it back');
  // insert on edge 0 at its middle
  await page.click('#csedit [data-ct="insert"]');
  const m0 = s0.segs[0], mid = [(s0.xy[m0[0]][0] + s0.xy[m0[1]][0]) / 2, (s0.xy[m0[0]][1] + s0.xy[m0[1]][1]) / 2];
  let [mx, my] = await scr(mid); await page.mouse.click(mx, my);
  await page.waitForFunction((n) => S.hf.sets[0].points === n + 1, s0.points);
  h.ok(true, 'insert adds a node');
  // delete that node: back to the same count, bridged
  await page.click('#csedit [data-ct="delete"]');
  const s2 = await set(); const ni = s2.xy.length - 1;
  [mx, my] = await scr(s2.xy[ni]); await page.mouse.click(mx, my);
  await page.waitForFunction((n) => S.hf.sets[0].points === n, s0.points);
  h.ok((await set()).segments === s0.segments, 'delete a node: its neighbours are joined');
  // join the two ends of the chain
  await page.click('#csedit [data-ct="join"]');
  const s3 = await set(), ends = [0, s3.xy.length - 1];
  for (const i of ends) { const [jx, jy] = await scr(s3.xy[i]); await page.mouse.click(jx, jy); await page.waitForTimeout(100); }
  await page.waitForFunction((n) => S.hf.sets[0].segments === n + 1, s3.segments);
  h.ok(true, 'join adds an edge');
  // draw a line across open water
  await page.click('#csedit [data-ct="draw"]');
  const pa = await page.evaluate(() => llToMerc(-75.95, 38.2)), pb = await page.evaluate(() => llToMerc(-75.6, 38.25));
  await page.evaluate(([pa, pb]) => fitTo([pa[0], Math.min(pa[1], pb[1]) - 0.0005, pb[0], Math.max(pa[1], pb[1]) + 0.0005]), [pa, pb]); await page.waitForTimeout(300);
  const before = (await set()).points;
  const [ax, ay] = await scr(pa), [bx, by] = await scr(pb);
  await page.mouse.click(ax, ay); await page.mouse.click((ax + bx) / 2, (ay + by) / 2); await page.mouse.dblclick(bx, by);
  await page.waitForFunction((n) => S.hf.sets[0].points > n + 2, before, { timeout: 10000 });
  h.ok(true, 'a drawn line is resampled into nodes: ' + ((await set()).points - before));
  await page.keyboard.press('Escape');
  h.ok(await page.evaluate(() => !S.cedit), 'Esc stops editing');
  // generate with the edited set: every edge of the set is a mesh edge
  await page.evaluate(() => { openSection('b-gen'); $('gitmax').value = 15; window.confirm = () => true; generateMesh(); });
  await page.waitForFunction(() => !S.build.running && S.meta.has_mesh, null, { timeout: 120000 });
  await page.waitForTimeout(500);
  const log = await page.$eval('#genlog', e => e.textContent);
  const m = /constraint edges: ([\d,]+) of ([\d,]+) after generation/.exec(log);
  h.ok(m && m[1] === m[2], 'every edge of the edited set is a mesh edge: ' + (m ? m[0] : log.slice(0, 300)));
};
