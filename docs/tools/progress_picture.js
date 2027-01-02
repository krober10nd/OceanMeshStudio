// docs/progress_box.png: the progress box below the map, in the middle of a run on the sample harbor.  No data needed.
// node docs/tools/progress_picture.js http://127.0.0.1:8765/ docs/progress_box.png   (a viewer with an empty cache and home folder)
const { chromium } = require(process.env.PLAYWRIGHT || 'playwright');
(async () => {
  const [url, out] = process.argv.slice(2), browser = await chromium.launch({ executablePath: process.env.CHROME || '/usr/bin/google-chrome', args: ['--use-gl=angle', '--use-angle=swiftshader', '--enable-unsafe-swiftshader'] });
  const page = await browser.newPage({ viewport: { width: 1400, height: 800 }, deviceScaleFactor: 1.25, reducedMotion: 'reduce' }); page.on('dialog', d => d.accept());
  const until = (f) => page.waitForFunction(f, null, { timeout: 120000, polling: 50 });
  await page.goto(url); await until(() => window.__ready === true); await page.evaluate(() => { $("showbase").checked = false; });
  await page.click('#startsample'); await until(() => S.tour);
  await page.evaluate(async () => { endTour(); S.nests[0].h0 /= 5; S.nests[1].h0 /= 5; for (const n of S.nests) n.size.max_el /= 6; renderNests(); await buildDomain(); await buildEdgefx(); $("genwatch").checked = $("geven").checked = $("gclean").checked = true;
    for (const L of S.layerGL.values()) if (L.role === "edgefx") L.visible = false; renderLayerList(); S.sceneDirty = true; stripDock("map"); openSection("b-gen"); fitAll(); generateMesh(); });
  await until(() => S.build.job && (S.build.job.steps || []).some(s => s.key === "even" && s.part > 0.3)); await page.evaluate(() => { openSection("b-gen"); $("toast").style.display = "none"; }); await page.screenshot({ path: out }); console.log('made', out);
  await browser.close();
})();
