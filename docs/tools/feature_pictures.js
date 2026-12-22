// The map alone of an open viewer, in given views: see feature_pictures.py.
const { chromium } = require(process.env.PLAYWRIGHT || 'playwright');
(async () => {
  const [url, dir, spec] = process.argv.slice(2), { views, size } = JSON.parse(spec);
  const browser = await chromium.launch({ executablePath: process.env.CHROME || '/usr/bin/google-chrome', args: ['--use-gl=angle', '--use-angle=swiftshader', '--enable-unsafe-swiftshader'] });
  const page = await browser.newPage({ viewport: { width: size[0], height: size[1] } });
  await page.goto(url); await page.waitForFunction(() => window.__ready === true, null, { timeout: 120000 });
  await page.addStyleTag({ content: `#map { position:fixed !important; left:0 !important; top:0 !important; width:${size[0]}px !important; height:${size[1]}px !important; z-index:9999; }
    #map > *:not(canvas) { display:none !important; }` });
  await page.evaluate(() => { $("showbase").checked = false; $("showmarks").checked = false; $("labels").value = "off"; $("edgelen").checked = false; document.querySelector('#cmap').value = "viridis"; });
  for (const [i, v] of views.entries()) {
    await page.evaluate(async (v) => {
      S.projChoice = v.projection; await syncProj(false); resize();
      S.field = "size"; const f = $("field"); if (f) { f.value = "size"; f.onchange && await f.onchange(); }
      setColormap(); S.vmin = v.range[0]; S.vmax = v.range[1]; await loadAllChunks();
      if (v.box) { const a = llToMerc(v.box[0], v.box[1]), b = llToMerc(v.box[2], Math.min(v.box[3], 89.9)); fitTo([a[0], b[1], b[0], a[1]]); const w = view(); setView(w.C[0], w.C[1], w.Z / 0.9); } else { if (v.at) { S.cx = (v.at[0] + 180) / 360; S.cy = yOf(v.at[1] * DEG); } fitTo(S.meta.bbox); }
      if (!v.box && !v.at) { const w = view(); setView(w.C[0], w.C[1], w.Z * 1.07); }
      S.labels = null; S.edgeLabels = null; redraw();
    }, v);
    await page.waitForTimeout(1500); await page.evaluate(() => { S.settled = true; redraw(); }); await page.waitForTimeout(600);
    await page.screenshot({ path: `${dir}/${i}.png` });
  }
  await browser.close();
})().catch(e => { console.error(e); process.exit(1); });
