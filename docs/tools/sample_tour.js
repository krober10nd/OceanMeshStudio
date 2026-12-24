// The guide's picture of the sample harbor: the tour's first step, and the mesh with its depths at the sixth.
//   python -m oceanmeshstudio gui --port 8799 --no-browser &   node docs/tools/sample_tour.js http://127.0.0.1:8799/ out_dir
const { chromium } = require(process.env.PLAYWRIGHT || '/opt/npm-tools/node_modules/playwright');
(async () => {
  const [url, dir] = process.argv.slice(2);
  const browser = await chromium.launch({ executablePath: process.env.CHROME || '/usr/bin/google-chrome', args: ['--use-gl=angle', '--use-angle=swiftshader', '--enable-unsafe-swiftshader'] });
  const page = await browser.newPage({ viewport: { width: 1400, height: 800 }, deviceScaleFactor: 1.25 });
  const until = (f) => page.waitForFunction(f, null, { timeout: 120000 }), wait = (ms) => page.waitForTimeout(ms);
  await page.goto(url); await until(() => window.__ready === true);
  await page.evaluate(() => { $("basemap").value = "none"; $("basemap").onchange(); });
  await page.click('#startsample'); await until(() => S.tour);
  await wait(6000); await page.evaluate(() => { $("bmnote").style.display = "none"; }); await page.mouse.move(700, 20);
  await page.screenshot({ path: `${dir}/sample_start.png` });
  for (const k of [2, 3, 4]) { await page.evaluate((k) => showTour(k), k); await page.click('#tourpress'); await page.waitForFunction((k) => S.tour.k > k || !!$("tournext"), k, { timeout: 60000 }); if (k === 4) await page.click('#tournext'); }
  for (const f of ["S.meta.has_mesh", "S.meta.real_depth"]) { await page.click('#tourpress'); await page.waitForFunction((f) => (0, eval)(f) && !!$("tournext"), f, { timeout: 120000 }); if (/mesh/.test(f)) await page.click('#tournext'); }
  await page.evaluate(() => TOUR_PRESS.walkbatch()); await until(() => S.tour.ran && !S.batch);      // no picture of a mesh that is not mended
  await page.evaluate(async () => { $("islandmin").click(); const f = $("field"); f.value = "elevation"; await f.onchange(); $("showmarks").checked = false;
    endTour(); $("tip").style.display = "none"; fitTo([...llToMerc(-60.052, 35.088), ...llToMerc(-59.945, 35.005)]);
    const L = [...S.layerGL.values()].find(l => l.info.name.startsWith("harbor_waterline")); L.visible = true; L.colour = "#c4161c"; L.width = 2; const W = [...S.layerGL.values()].find(l => l.info.name.startsWith("harbor_levee")); W.visible = true; W.width = 3; renderLayerList(); redraw(); });
  await wait(6000); await page.screenshot({ path: `${dir}/sample_mesh.png` });
  // the transect across the dredged channel
  await page.evaluate(async () => { endTour(); $("tip").style.display = "none"; fitTo([...llToMerc(-60.04, 35.035), ...llToMerc(-59.96, 34.985)]); const f = $("field"); f.value = "quality"; await f.onchange(); $("showmarks").checked = false;
    openSectionPlot([llToMerc(-60.016, 35.0205), llToMerc(-59.984, 35.0205)]); });
  await until(() => S.sec && S.sec.r); await wait(6000);
  const b = await page.$eval('#seccv', c => { const q = c.getBoundingClientRect(); return [q.left, q.top, q.width]; }); await page.mouse.move(b[0] + 0.53 * b[2], b[1] + 60); await wait(300);
  await page.evaluate(() => { $("toast").style.display = "none"; }); await page.screenshot({ path: `${dir}/transect.png` });
  // the channels, the worst in the list
  await page.evaluate(() => { closeSectionPlot(); setStage(2); for (const d of document.querySelectorAll("#pane2 > details.acc")) d.open = false; openSection("i-flow"); }); await page.click('#flowrun'); await until(() => S.flow);
  await page.evaluate(() => { fitTo([...llToMerc(-60.045, 35.088), ...llToMerc(-59.93, 35.012)]); $("tip").style.display = "none"; $("toast").style.display = "none"; }); await page.mouse.move(700, 20); await wait(4000);
  await page.screenshot({ path: `${dir}/channels.png` });
  // the report
  await page.evaluate(async (p) => { await post("/api/report/file", { path: p, overwrite: true, title: "Sample harbor", note: "A made-up place.", channels: true }); }, `${dir}/report.html`);
  const tab = await browser.newPage({ viewport: { width: 1100, height: 1240 }, deviceScaleFactor: 1.25 }); await tab.goto(url + 'report'); await wait(500); await tab.screenshot({ path: `${dir}/report.png` });
  await browser.close();
})().catch(e => { console.error(e); process.exit(1); });
