// docs/mesh_forming.png: a run on the sample harbor, held while the rows come in.  No data needed.
// node docs/tools/forming_picture.js http://127.0.0.1:8765/ docs/mesh_forming.png   (a viewer with an empty cache and home folder)
const { chromium } = require(process.env.PLAYWRIGHT || 'playwright');
(async () => {
  const [url, out] = process.argv.slice(2), browser = await chromium.launch({ executablePath: process.env.CHROME || '/usr/bin/google-chrome', args: ['--use-gl=angle', '--use-angle=swiftshader', '--enable-unsafe-swiftshader'] });
  const page = await browser.newPage({ viewport: { width: 1400, height: 800 }, deviceScaleFactor: 1.25, reducedMotion: 'reduce' }); page.on('dialog', d => d.accept());
  const until = (f) => page.waitForFunction(f, null, { timeout: 120000, polling: 30 });
  await page.goto(url); await until(() => window.__ready === true); await page.evaluate(() => { $("showbase").checked = false; });
  await page.click('#startsample'); await until(() => S.tour);
  await page.evaluate(async () => {
    endTour(); S.nests[0].h0 /= 2; S.nests[1].h0 /= 3; for (const n of S.nests) n.size.max_el /= 4; renderNests(); await buildDomain(); await buildEdgefx(); openSection("b-gen"); $("genwatch").checked = true;
    for (const L of S.layerGL.values()) if (L.role === "edgefx") L.visible = false; renderLayerList(); S.sceneDirty = true; fitTo([...llToMerc(-60.075, 35.085), ...llToMerc(-59.935, 34.985)]);
    const ask = post; post = (u, b) => u.endsWith("/forming") && S.form && S.form.laying && S.form.round >= 2 ? Promise.resolve({ ok: true, same: true }) : ask(u, b);       // this picture of the rows stays
    setTimeout(generateMesh, 500);
  });
  await until(() => S.form && S.form.laying && S.form.round >= 2);
  await page.evaluate(() => { pollJob = genStrip = strip = () => {}; openSection("b-gen"); $("toast").style.display = "none"; $("right").scrollTop = 0; }); await page.waitForTimeout(700);
  await page.screenshot({ path: out }); console.log(await page.evaluate(() => `round ${S.form && S.form.round}, ${S.form && S.form.points} points, ${S.form && S.form.tri.length / 3} triangles`));
  await browser.close();
})();
