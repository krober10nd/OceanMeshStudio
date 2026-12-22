// Ordinary domains anywhere: drawn on the web map or the sphere, large, across 180 degrees or round the pole; the boundary, the region
// and the sizes lie where the outline was drawn; no outline at all is said, with a way on; long shorelines are drawn in levels.
module.exports = async (page, h) => {
  const said = []; page.removeAllListeners('dialog'); page.on('dialog', async d => { said.push(d.message()); await d.accept(); });
  const shot = async (n) => { if (process.env.SHOTS) await page.screenshot({ path: `${process.env.SHOTS}/anywhere_${n}.png` }); };
  // a shoreline of the world and no outline: not a domain scattered over the map, but a question
  await page.evaluate(() => { setStage(1); S.nests = []; const n = newNest("extent"); n.h0 = 1e5; Object.assign(n.size, { use_dis: true, dis: 0.25, max_el: 4e5, g: 0.25 }); renderNests(); });
  let r = await page.evaluate(async () => { await buildDomain(); return { built: S.build.domain, globe: !!S.nests[0].globe }; });
  h.ok(said.length === 1 && /no outline of its own/.test(said[0]) && /whole globe/.test(said[0]) && !r.built && r.globe, 'no outline under a world shoreline: it says so and offers the whole globe');
  const cases = { web_large: ["web", [[-60, -45], [10, -50], [-5, 25], [-30, 40], [-60, 20]]], web_past180: ["web", [[150, -50], [230, -55], [260, 0], [220, 40], [160, 30]]],
    sphere_pacific: ["sphere", [[150, -50], [-130, -55], [-100, 0], [-140, 40], [160, 30]]], sphere_pole: ["sphere", [[-170, 68], [-100, 70], [-30, 66], [40, 72], [110, 69]]] };
  for (const [name, [proj, ring]] of Object.entries(cases)) {
    await page.selectOption('#mapproj', proj); await page.waitForFunction((p) => (PROJ ? PROJ.key : "web") === p, proj);
    r = await page.evaluate(async ([ring]) => {
      S.nests = []; for (const L of S.layerGL.values()) if (L.role === "domain") L.visible = false;
      startShapeEdit({ box: false, pts: ring.map(q => llToMerc(...q)) }); const drawn = !!S.shape; await applyShape();
      const n = S.nests[0]; if (!n) return { drawn, nest: false };
      n.h0 = 1e5; Object.assign(n.size, { use_dis: true, dis: 0.25, max_el: 4e5, g: 0.25 }); renderNests(); await buildDomain();
      const by = (k) => [...S.layerGL.values()].find(L => L.role === k), O = S.layerGL.get(+n.outline).info.merc_bbox, P = by("prepared").info.merc_bbox, G = by("region").info.merc_bbox;
      return { drawn, nest: true, built: S.build.domain, O, P, G };
    }, [ring]);
    h.ok(r.nest && r.built, `${name}: drawn and built`);
    const pole = name === 'sphere_pole', in_ = (a, b, e) => pole ? a[1] >= b[1] - 1 && a[3] <= b[3] + e : a[0] >= b[0] - e && a[2] <= b[2] + e && a[1] >= b[1] - e && a[3] <= b[3] + e;
    h.ok(in_(r.P, r.O, 0.005) && in_(r.G, r.O, 0.03) && (pole || (r.P[2] - r.P[0] > 0.5 * (r.O[2] - r.O[0]) && Math.abs(r.P[0] - r.G[0]) < 0.03 && Math.abs(r.P[2] - r.G[2]) < 0.03)), `${name}: the boundary and the region lie on the outline ` + JSON.stringify([r.O, r.P, r.G].map(b => b.map(v => +v.toFixed(3)))));
    await page.waitForTimeout(600); await shot(name + '_domain');
    if (pole) h.ok(await page.evaluate(() => { const p = toScreen(0.5, yOf(89.9 * DEG)); return p[0] > 0 && p[0] < S.W && p[1] > 0 && p[1] < S.H; }), 'the map turns to the pole');
    r = await page.evaluate(async () => { await buildEdgefx(); return S.build.efx; }); h.ok(r, `${name}: sizes`);
    r = await page.evaluate(async (dir) => { const r = await post("/api/build/generate", { ...buildRequest(), itmax: 15, bc: "none", name: "any", folder: dir }); let j;
      do { await new Promise(f => setTimeout(f, 200)); j = await (await fetch("/api/job")).json(); } while (j.running); await reloadMesh(); return { ok: r.ok, why: j.error, n: S.meta.nodes, wide: S.meta.chunks.map(c => c.box) }; }, process.env.OUT_DIR || "/tmp");
    h.ok(r.ok && !r.why && r.n > 100, `${name}: a mesh of ${r.n} nodes`); await page.waitForTimeout(600); await shot(name + '_mesh');
    await page.evaluate(() => setStage(1));
  }
  // lines in levels: the coarse copies are used far out, all points close in, and only what is in view is drawn
  r = await page.evaluate(async () => {
    const L = [...S.layerGL.values()].find(L => L.role === "shoreline"), k = 200000, a = new Float32Array(4 * k); let x = 0.2, y = 0.3;
    for (let i = 0; i < k; i++) { const t = 2 * Math.PI * i / k, u = 2 * Math.PI * (i + 1) / k; a.set([0.1 + 0.1 * Math.cos(t), 0.1 + 0.1 * Math.sin(t), 0.1 + 0.1 * Math.cos(u), 0.1 + 0.1 * Math.sin(u)], 4 * i); }
    const M = { ...L, vao: gl.createVertexArray(), buf: gl.createBuffer(), info: { ...L.info, origin: [0.4, 0.4], merc_bbox: [0.4, 0.4, 0.6, 0.6] } }; gl.bindVertexArray(M.vao); fillLines(M, a.buffer); gl.bindVertexArray(null);
    const far = Math.max(...M.levels.map(l => { const n = l.B.reduce((s, b) => s + b[1], 0); return n; }));
    const used = (z, cx, cy) => { S.cx = cx; S.cy = cy; S.zoom = z; VIEW = null; S.drawnLines = 0; gl.useProgram(SEG.p); gl.bindVertexArray(M.vao); S.settled = true; drawLines(M, scale(), 0); gl.bindVertexArray(null); return S.drawnLines; };
    PROJ = null; return { full: far, levels: M.levels.length, out: used(2, 0.5, 0.5), near: used(17, 0.6, 0.5), away: used(17, 0.5, 0.5) };
  });
  h.ok(r.full === 200000 && r.levels > 2 && r.out <= 30000 && r.out > 100 && r.near > 0 && r.near <= 3 * 4096 && r.away === 0, 'long lines in levels ' + JSON.stringify(r));
};
