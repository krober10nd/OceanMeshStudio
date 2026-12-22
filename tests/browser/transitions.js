// Between nests: one setting per finer nest, the preview on the map and as a plot, dragging its edge, the line, and the
// size function out of date.
module.exports = async (page, h) => {
  await page.evaluate(async (ids) => { setStage(1); S.nests = []; const o = [...S.layerGL.values()].filter(L => L.role === 'domain').sort((a, b) => a.info.id - b.info.id).map(L => L.info.id); newNest(o[0], 'outer'); newNest(o[1], 'inner');
    Object.assign(S.nests[0], { h0: 1000, window: 0 }); Object.assign(S.nests[1], { h0: 30, window: 0 }); S.nests[0].size = { ...S.nests[0].size, dis: 0.2, max_el: 1000 }; S.nests[1].size = { ...S.nests[1].size, dis: 0.1, max_el: 100 };
    renderNests(); openSection('b-nests'); await buildDomain(); await buildEdgefx(); }); await h.idle();
  h.ok(await page.evaluate(() => S.build.efx && document.querySelectorAll('.trrow').length === 1 && !$('nblend')), 'one row: around nest 2');
  await page.evaluate(() => openSection('b-nests')); await page.waitForTimeout(200);
  await page.click('.trv'); await page.waitForFunction(() => S.trans && S.trans.r && !S.trans.busy, null, { timeout: 30000 });
  h.ok(await page.evaluate(() => $('trplot') && S.trans.img && S.trans.r.levels.length > 2 && S.trans.r.edge.length && !S.trans.r.flag && S.build.efx), 'the region, the sizes and the plot are shown; nothing is out of date');
  // the plot agrees with the size function that is built
  const off = await page.evaluate(async () => { const L = S.trans.r.line, [a, b] = L.ends, n = L.s.length; let w = 0; for (const f of [0.3, 0.45, 0.6, 0.8]) { const i = Math.round(f * (n - 1)), r = await post('/api/build/size_at', { x: a[0] + f * (b[0] - a[0]), y: a[1] + f * (b[1] - a[1]) }); w = Math.max(w, Math.abs(r.h / L.h[i] - 1)); } return w; });
  h.ok(off < 0.1, 'and agree with the built size function: ' + off.toFixed(4));
  const set = async (sel, v) => { await page.evaluate(([sel, v]) => { const e = document.querySelector(sel); e.value = v; e.dispatchEvent(new Event('change', { bubbles: true })); }, [sel, v]); };
  const settled = () => page.waitForFunction(() => S.trans && !S.trans.busy && S.trans.sig === canon([{ ...buildRequest(), k: 1, at: S.trans.at }, [...S.layerGL.values()].filter(L => !L.info.generated).map(L => [L.info.id, L.info.geom || 0])]), null, { timeout: 10000 });
  await set('.trw', '2'); let t = Date.now(); await settled(); t = Date.now() - t;
  const a = await page.evaluate(() => ({ r: S.trans.r.rate, reach: S.trans.r.line.reach, efx: S.build.efx, dom: S.build.domain, flag: !!$('trflag'), shown: +document.querySelector('.trr').placeholder }));
  h.ok(!a.efx && a.dom && a.flag && t < 2000 && a.r > 0.3 && Math.abs(a.shown - 100 * a.r) < 1, `complete within 2 km: ${a.shown}% growth found in ${t} ms and flagged; the size function is out of date, the domain is not`);
  // the slider sets the growth and clears the distance
  await page.evaluate(() => { const e = document.querySelector('.trs'); e.value = trSlide(0.1); e.dispatchEvent(new Event('input', { bubbles: true })); e.dispatchEvent(new Event('change', { bubbles: true })); }); await settled();
  const q = await page.evaluate(() => ({ r: S.trans.r.rate, box: +document.querySelector('.trr').value, w: document.querySelector('.trw').value, reach: S.trans.r.line.reach, h: S.trans.r.line.h, s: S.trans.r.line.s }));
  const step = Math.max(...q.h.slice(1).map((v, i) => Math.abs(v - q.h[i]) / (q.s[i + 1] - q.s[i])));
  h.ok(Math.abs(q.r - 0.1) < 0.005 && Math.abs(q.box - 100 * q.r) < 0.5 && q.w === '' && q.reach > 3 * a.reach && step < 0.21, `the slider: ${q.box}% growth, reaching ${Math.round(q.reach)} m; no step on the line (${step.toFixed(3)})`);
  if (process.env.SHOT) { await page.waitForTimeout(500); await page.evaluate(() => $('trview').scrollIntoView({ block: 'end' })); await page.waitForTimeout(200); await page.screenshot({ path: process.env.SHOT + '/trans.png' }); }
  await set('.trw', '3'); await settled();
  // drag the edge of the region outwards
  const grab = await page.evaluate(() => { const o = S.trans.r.outline.flat(), xs = o.map(p => p[0]), ys = o.map(p => p[1]), c = [(Math.min(...xs) + Math.max(...xs)) / 2, (Math.min(...ys) + Math.max(...ys)) / 2];
    let b = null; for (const l of S.trans.r.edge) for (const p of l) { const s = toScreen(p[0], p[1]); if (s[0] > 30 && s[0] < S.W - 100 && s[1] > 30 && s[1] < S.H - 60 && p[0] > Math.max(...xs) && Math.abs(p[1] - c[1]) < 0.4 * (Math.max(...ys) - Math.min(...ys))) b = s; } return b; });
  h.ok(!!grab, 'the edge of the region is on the map'); const [x, y] = await h.mapXY(...grab);
  await page.mouse.move(x, y); h.ok(await page.evaluate(() => $('map').style.cursor === 'ew-resize'), 'the cursor shows that it can be dragged');
  const view = await page.evaluate(() => S.cx), r0 = await page.evaluate(() => S.trans.r.rate); await page.mouse.down(); await page.mouse.move(x + 60, y, { steps: 6 }); await page.mouse.up(); await settled();
  const b = await page.evaluate(() => ({ r: S.trans.r.rate, box: +document.querySelector('.trr').value, w: document.querySelector('.trw').value, reach: S.trans.r.line.reach, cx: S.cx }));
  h.ok(b.r < r0 && Math.abs(b.box - 100 * b.r) < 0.5 && b.w === '' && b.reach > a.reach && b.cx === view, `dragged: growth ${(100 * r0).toFixed(0)}% to ${b.box}%, the map stays`);
  // a click moves the line
  const e0 = await page.evaluate(() => S.trans.r.line.edge), c = await page.evaluate(() => { const o = S.trans.r.outline.flat(), ys = o.map(p => p[1]), xs = o.map(p => p[0]); return toScreen((Math.min(...xs) + Math.max(...xs)) / 2, Math.min(...ys)); });
  const [cx, cy] = await h.mapXY(c[0], c[1] - 6); await page.mouse.click(cx, cy); await settled();
  h.ok(await page.evaluate((e0) => Math.hypot(S.trans.r.line.edge[0] - e0[0], S.trans.r.line.edge[1] - e0[1]) > 1e-6, e0), 'a click near the edge moves the line there');
  // back to how it was built: the size function returns
  await set('.trr', ''); await settled(); h.ok(await page.evaluate(() => S.build.efx && !S.trans.r.flag), 'set back, the size function returns');
  await set('.trr', '12'); await settled(); h.ok(await page.evaluate(() => !S.build.efx && S.trans.r.rate === 0.12), 'a growth of its own');
  await page.keyboard.press('Escape'); h.ok(await page.evaluate(() => !S.trans && !$('trplot')), 'Esc closes the preview');
  // project, and one from before with a single setting for all
  await page.evaluate(async (p) => { const r = await post('/api/project/save', { path: p, overwrite: true, include_mesh: false, ...projectPayload() }); if (!r.ok) throw new Error(r.message); window.confirm = () => true; await openProject(p); }, process.env.PROJ); await h.idle();
  h.ok(await page.evaluate(() => +S.nests[1].trans.rate === 0.12 && document.querySelector('.trr').value === '12'), 'a project keeps it');
  h.ok(await page.evaluate(() => { const n = [{}, {}]; oldBlend(n, { nblend: 'blend', nbw: '4000', nbp: '2' }); return transPayload(n[1]).width === 4000; }), 'an older project\'s setting goes to every nest');
  await page.evaluate(() => { S.nests.splice(1, 1); renderNests(); }); h.ok(await page.evaluate(() => /with two or more nests/.test($('transbox').textContent)), 'with one nest it says what it is for');
};
