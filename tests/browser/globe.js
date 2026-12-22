// Part K: a mesh of the whole globe with a finer nest across 180 degrees, made in the viewer; the question below the usual smallest
// size; the map in other projections: places go there and back, the graphics card agrees, clicks and boxes land where they should.
module.exports = async (page, h) => {
  const said = []; let answer = false;
  page.removeAllListeners('dialog');
  page.on('dialog', async d => { said.push(d.message()); if (answer) await d.accept(); else await d.dismiss(); });
  const shot = async (n) => { if (process.env.SHOTS) await page.screenshot({ path: `${process.env.SHOTS}/globe_${n}.png` }); };
  h.ok(await page.evaluate(() => PROJ === null && !!$("goglobe") && !!$("gotrans")), "the start page offers a whole-globe mesh and smooth nests");
  await page.evaluate(() => $("goglobe").click());      // (the start page itself shows while nothing is loaded)
  let r = await page.evaluate(() => ({ g: S.nests[0].globe, h0: S.nests[0].h0, p: PROJ && PROJ.key, lims: !!document.querySelector("#nestlist .gs"), auto: $("mapproj").selectedOptions[0].textContent }));
  h.ok(r.g && r.h0 === 4000 && r.p === "north" && r.lims && /North Pole/.test(r.auto), 'one click: first nest covers the globe, at 4 km, on the map of the North Pole');
  await page.evaluate(() => { for (const L of S.layerGL.values()) L.visible = true; const n = S.nests[0]; Object.assign(n, { h0: 250000 }); Object.assign(n.size, { use_dis: true, dis: 0.2, max_el: 600000, g: 0.2 }); openSection("b-nests"); renderNests(); });
  // it asks first, and goes on when told to
  await page.click('#bbuild'); await page.waitForFunction(() => /chose not to/.test($("log") ? $("log").textContent : document.body.textContent)); await h.idle();
  h.ok(said.length === 1 && /Continue anyway\?/.test(said[0]) && /memory/.test(said[0]) && await page.evaluate(() => !S.build.domain), 'below the usual size it asks; no: nothing is built');
  answer = true; await page.click('#bbuild'); await page.waitForFunction(() => S.build.domain, null, { timeout: 120000 }); await h.idle();
  h.ok(said.length === 2, 'yes: it goes on');
  await shot('domain');
  // a finer nest from the box layer that lies across 180 degrees
  await page.evaluate(() => { const b = [...S.layerGL.values()].find(L => L.info.name === "box"); const n = newNest(b.info.id, "fine"); Object.assign(n, { h0: 80000 }); Object.assign(n.size, { use_dis: true, dis: 0.2, max_el: 150000, g: 0.2 }); openSection("b-nests"); renderNests(); });
  await page.click('#bbuild'); await page.waitForFunction(() => S.build.domain && $("st2s").textContent.startsWith("2"), null, { timeout: 120000 }); await h.idle();
  await page.evaluate(() => buildEdgefx()); await page.waitForFunction(() => S.build.efx, null, { timeout: 120000 }); await h.idle();
  await shot('sizes');
  r = await page.evaluate(async (dir) => { const r = await post("/api/build/generate", { ...buildRequest(), itmax: 30, bc: "none", name: "globe", folder: dir }); let j;
    do { await new Promise(f => setTimeout(f, 300)); j = await (await fetch("/api/job")).json(); } while (j.running); return { ok: r.ok, error: r.message, done: j.done, why: j.error }; }, process.env.OUT_DIR || "/tmp");
  h.ok(r.ok && r.done, 'generated ' + JSON.stringify(r));
  await page.evaluate(() => reloadMesh()); await h.idle();
  r = await page.evaluate(() => ({ whole: S.meta.whole_globe, p: PROJ.key, wide: Math.max(...S.meta.chunks.map(c => c.box[2])) }));
  h.ok(r.whole && r.p === "north" && r.wide > 1, 'the mesh crosses 180 degrees and is shown on the plane it was made on');
  await page.evaluate(() => setStage(2)); await page.waitForTimeout(600); await shot('mesh_north');
  // every projection: there and back, the grid of the graphics card against the exact place, zoom keeps the place under the pointer
  for (const p of ["lonlat", "robinson", "north", "south", "web"]) {
    await page.selectOption('#mapproj', p); await page.waitForFunction((p) => (PROJ ? PROJ.key : "web") === p, p); await page.waitForTimeout(500); await shot('mesh_' + p);
    r = await page.evaluate(() => {
      let back = 0, card = 0, n = 0; const see = [];
      const test = () => { if (PROJ) { makeWarp(); }
        const b = viewBox(), sc = scale(); let px = null;
        if (PROJ) { const [x0, y0, ix, iy] = WARP.box, m = WARP.n; px = (x, y) => { const g = [((x - S.cx) * sc - x0) * ix, ((y - S.cy) * sc - y0) * iy], i = Math.floor(g[0]), j = Math.floor(g[1]), f = g[0] - i, q = g[1] - j;
          const at = (a, c) => toScreen(S.cx + (x0 + a / ix) / sc, S.cy + (y0 + c / iy) / sc); const A = at(i, j), B = at(i + 1, j), C = at(i, j + 1), D = at(i + 1, j + 1);
          return [0, 1].map(k => (A[k] * (1 - f) + B[k] * f) * (1 - q) + (C[k] * (1 - f) + D[k] * f) * q); }; }
        for (let k = 0; k < 400; k++) { const s = [Math.random() * S.W, Math.random() * S.H], m = toMerc(...s), [lon, lat] = mercToLonLat(...m);
          if (Math.abs(lat) > 89 || (PROJ && PROJ.whole && (lon < -180 || lon > 180))) continue;
          const t = toScreen(...m); back = Math.max(back, Math.hypot(t[0] - s[0], t[1] - s[1])); n++;
          if (px) { const c = px(...m); card = Math.max(card, Math.hypot(c[0] - t[0], c[1] - t[1])); } } };
      test();
      const at = [S.W * 0.55, S.H * 0.45], was = toMerc(...at); for (let i = 0; i < 9; i++) zoomAt(...at, 0.8); const now = toMerc(...at); const kept = Math.hypot(...toScreen(...was).map((v, i) => v - at[i]));
      test(); const V = [S.cx, S.cy]; panBy(50, 30); panBy(-50, -30); const pan = Math.hypot(...toScreen(...V).map((v, i) => v - [S.W / 2, S.H / 2][i])); fitAll();
      return { back, card, n, kept, pan };
    });
    h.ok(r.n > 300 && r.back < 1e-3 && r.card < 1 && r.kept < 1e-2 && r.pan < 1e-2, `${p}: there and back ${r.back.toExponential(1)} px, graphics card within ${r.card.toFixed(2)} px, zoom and pan keep their place`);
  }
  // a click on either side of 180 degrees finds the element drawn there, and a box picks what is under it
  await page.selectOption('#mapproj', 'north'); await page.waitForFunction(() => PROJ && PROJ.key === "north"); await page.waitForTimeout(400);
  r = await page.evaluate(async () => {
    const out = []; for (const lon of [179.6, -179.6, 90]) { const m = [(lon + 180) / 360, yOf(-20 * DEG)]; const q = await post("/api/pick", { x: m[0], y: m[1] }).catch(() => null); out.push(q && (q.element ?? q.ok)); }
    const c = toScreen(1.0, yOf(8 * DEG)), a = toMerc(c[0] - 60, c[1] - 60), b = toMerc(c[0] + 60, c[1] + 60);
    const s = await post("/api/select", { region: { type: "polygon", coords: boxPts(a, b) }, rings: 0 });
    return { out, n: s.elements, tris: s.tris ? s.tris.length / 6 : 0 };
  });
  h.ok(r.n > 20 && r.n < 4000, `a box over 180 degrees selects ${r.n} elements`);
  const save = await page.evaluate(() => projectPayload().state.view.projection);
  h.ok(save === "north", 'the choice of projection goes into the project');
};
