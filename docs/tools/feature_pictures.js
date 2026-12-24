// The map alone of an open viewer, in given views: see feature_pictures.py.
const { chromium } = require(process.env.PLAYWRIGHT || 'playwright');
(async () => {
  const [url, dir, spec] = process.argv.slice(2), { views, size } = JSON.parse(spec);
  const browser = await chromium.launch({ executablePath: process.env.CHROME || '/usr/bin/google-chrome', args: ['--use-gl=angle', '--use-angle=swiftshader', '--enable-unsafe-swiftshader'] });
  const page = await browser.newPage({ viewport: { width: size[0], height: size[1] }, deviceScaleFactor: JSON.parse(spec).density || 1, reducedMotion: 'reduce' });
  await page.addInitScript(() => { try { localStorage.setItem('look', 'glass'); } catch (e) {} });     // (without a graphics processor the viewer starts solid)
  await page.goto(url); await page.waitForFunction(() => window.__ready === true, null, { timeout: 120000 });
  if (JSON.parse(spec).panel) {
    await page.evaluate(async () => {
      const id = (n) => [...S.layerGL.values()].find(L => L.info.name === n).info.id; $("showbase").checked = false; setStage(1); S.nests = []; newNest(id("outer"), "outer"); newNest(id("inner"), "New York");
      Object.assign(S.nests[0], { h0: 2000 }); Object.assign(S.nests[1], { h0: 500, trans: { rate: 0.12, width: "" } }); Object.assign(S.nests[0].size, { dis: 0.35, max_el: 25000, g: 0.35 }); Object.assign(S.nests[1].size, { dis: 0.2, max_el: 1000, g: 0.2 });
      renderNests(); openSection("b-nests"); openTrans(1); });
    await page.waitForFunction(() => S.trans && S.trans.r && !S.trans.busy, null, { timeout: 60000 });
    await page.evaluate(async () => { await estimateNodes(); renderTrans(); redraw(); }); await page.waitForTimeout(800);
    await page.evaluate(() => $("bestinfo").scrollIntoView({ block: "end" })); await page.waitForTimeout(400);
    await page.screenshot({ path: `${dir}/panel.png` }); await page.locator('#bestinfo').screenshot({ path: `${dir}/estimate.png` });
    await browser.close(); return;
  }
  await page.addStyleTag({ content: `#map { position:fixed !important; left:0 !important; top:0 !important; width:${size[0]}px !important; height:${size[1]}px !important; z-index:9999; }
    #map > *:not(canvas) { display:none !important; }` });
  await page.evaluate(() => { $("showbase").checked = false; $("showmarks").checked = false; $("labels").value = "off"; $("edgelen").checked = false; document.querySelector('#cmap').value = "viridis"; });
  for (const [i, v] of views.entries()) {
    await page.evaluate(async (v) => {
      S.projChoice = v.projection; await syncProj(false); resize();
      const f = $("field"); S.field = f.value = v.field || "size"; f.onchange && await f.onchange();
      $("cmap").value = v.field === "elevation" ? "topobathy" : v.cmap || "viridis"; $("alpha").value = v.alpha || 0.6; $("showgrat").checked = v.grid !== false;
      setColormap(); S.vmin = v.range[0]; S.vmax = v.range[1]; await loadAllChunks();
      if (v.box) { const a = llToMerc(v.box[0], v.box[1]), b = llToMerc(v.box[2], Math.min(v.box[3], 89.9)); fitTo([a[0], b[1], b[0], a[1]]); const w = view(); setView(w.C[0], w.C[1], w.Z / 0.9); } else if (v.at) { S.cx = (v.at[0] + 180) / 360; S.cy = yOf(v.at[1] * DEG); S.zoom = Math.log2(0.46 * (v.closer || 1) * Math.min(S.W, S.H) * stretchAt(S.cx, S.cy) / 256); }
      else fitTo([0, -0.3, 1, 1.3]);
      if (!v.box && !v.at) { const w = view(); setView(w.C[0], w.C[1], w.Z * 1.07); }
      S.labels = null; S.edgeLabels = null; redraw();
    }, v);
    await page.waitForTimeout(1500); await page.evaluate(() => { S.settled = true; redraw(); }); await page.waitForTimeout(600);
    await page.screenshot({ path: `${dir}/${i}.png` });
  }
  await browser.close();
})().catch(e => { console.error(e); process.exit(1); });
