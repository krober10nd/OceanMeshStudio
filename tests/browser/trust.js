// Channels, time step and the quality report, on the sample harbor: lists, the map, the transect from a row, colours, mending, the report on disk.
const fs = require('fs');
module.exports = async (page, h) => {
  const shot = async (n) => { if (process.env.SHOTS) await page.screenshot({ path: `${process.env.SHOTS}/trust_${n}.png` }); };
  const until = (f, a) => page.waitForFunction(f, a, { timeout: 60000 });
  await page.evaluate(() => { runFlow(); }); h.ok(/no mesh yet/.test(await page.evaluate(() => $("toast").textContent)), 'says when there is no mesh');
  await page.click('#startsample'); await until(() => S.tour);
  await page.evaluate(async () => { endTour(); await buildDomain(); await buildEdgefx(); $("gitmax").value = 25; await generateMesh(); }); await until(() => S.meta.has_mesh && !S.build.running);
  await page.evaluate(async () => { setStage(2); openSection("i-step"); }); await until(() => /interpolate the depths first/.test($("stepout").textContent)); h.ok(true, 'the time step asks for depths');
  await page.evaluate(() => $("irun").click()); await until(() => S.meta.real_depth); await until(() => S.dtPlaces && S.dtPlaces.version === S.meta.version); h.ok(true, 'and comes by itself when they are there');
  // channels
  await page.evaluate(() => { $("i-step").open = false; $("islandmin").click(); openSection("i-flow"); }); await page.click('#flowrun'); await until(() => S.flow);
  const f = await page.evaluate(() => ({ n: S.flow.change.length, worst: S.flow.change[0], rows: document.querySelectorAll("#flowout .trow").length, text: $("flowout").textContent, state: $("flowstate").textContent }));
  h.ok(f.n > 15 && f.worst < -20 && f.rows === Math.min(f.n, 40) && /elements? across/.test(f.text) && /flagged/.test(f.state), `channels: ${f.n} sections, the worst ${f.worst}%`);
  await page.evaluate(() => { $("showmarks").checked = false; fitTo([...llToMerc(-60.06, 35.09), ...llToMerc(-59.93, 35.0)]); }); await page.waitForTimeout(900); await shot('flow');
  await page.click('#flowout .trow'); await until(() => S.sec && S.sec.r); h.ok(await page.evaluate(() => Math.abs(S.sec.r.change - S.flow.area[0]) < 6 && S.sec.r.length > S.flow.width[0]), 'a row goes there and draws the same section'); await page.waitForTimeout(900); await shot('section');
  await page.evaluate(() => closeSectionPlot());
  await page.selectOption('#flowwhere', 'view'); await page.evaluate(() => { fitTo([...llToMerc(-60.01, 35.09), ...llToMerc(-59.99, 35.063)]); }); await page.click('#flowrun'); await until((n) => S.flow.change.length < n, f.n); h.ok(await page.evaluate(() => S.flow.change.length > 2), 'only what is in view');
  await page.selectOption('#flowwhere', 'area'); await page.click('#flowrun'); h.ok(/Draw an area first/.test(await page.evaluate(() => $("toast").textContent)), 'asks for an area');
  await page.selectOption('#flowwhere', 'all'); await page.click('#flowsave'); await page.evaluate((p) => { $("fname").value = p; }, process.env.CSV); await page.click('#fok'); await until(() => /cross-sections written/.test($("toast").textContent)); h.ok(fs.readFileSync(process.env.CSV, 'utf8').startsWith('lon_a'), 'the table is written');
  await page.evaluate(async () => { await setStage(2); await post("/api/undo", {}); await refresh(null); }); await until(() => /has changed since/.test($("flowout").textContent)); h.ok(true, 'marked as old when the mesh changes');
  await page.evaluate(async () => { await post("/api/redo", {}); await refresh(null); }); await page.click('#flowclear'); h.ok(await page.evaluate(() => !S.flow && !$("flowout").textContent), 'cleared');
  // time step
  await page.evaluate(() => { $("i-flow").open = false; openSection("i-step"); fitAll(); }); await until(() => S.dtPlaces && document.querySelectorAll("#stepout .trow").length > 0);
  const d = await page.evaluate(() => ({ now: S.dtPlaces.now, target: S.dtPlaces.target, n: S.dtPlaces.n_places })); h.ok(d.now > 0.05 && d.target > d.now && d.n >= 1, `allows ${d.now.toFixed(2)} s; ${d.n} places in the way of ${d.target} s`);
  await page.click('#stepcolour'); await until(() => S.field === "timestep" && S.vmin === 0 && S.dtPlaces && Math.abs(S.vmax - 2 * S.dtPlaces.target) < 1e-9); h.ok(true, 'yellow is what is aimed for'); await page.waitForTimeout(700); await shot('step');
  await page.click('#stepout .trow'); await until(() => S.st && S.st.r); await page.waitForTimeout(700); h.ok(await page.evaluate(() => { const [x, y] = toScreen(...S.dtPlaces.places[0].merc), b = $("stpan").getBoundingClientRect(), m = $("map").getBoundingClientRect(); return x > 0 && x < S.W && y > 0 && y + m.top < b.top; }), 'a row goes to its place, above its panel'); await shot('place'); await page.click('#stclose');
  await page.click('#stepuse'); await until(() => S.meta.thresholds.dt > 0); h.ok(await page.evaluate((t) => Math.abs(S.meta.thresholds.dt - t) < 0.01 && S.meta.thresholds.max_courant === 0.5, d.target), 'used for the Courant check');
  await until(() => S.dtPlaces && S.dtPlaces.version === S.meta.version && $("stepmend")); await page.click('#stepmend'); await until((n) => S.dtPlaces && S.dtPlaces.version === S.meta.version && S.dtPlaces.now > n, d.now); h.ok(true, 'removing nodes raises it to ' + await page.evaluate(() => S.dtPlaces.now.toFixed(2)) + ' s');
  // report
  await page.evaluate(() => { fitAll(); reportDialog(); }); h.ok(await page.evaluate(() => $("qrtitle").value === "harbor" && !$("qrdraft").checked && $("qrflow").checked), 'the report dialog'); await page.fill('#qrby', 'Someone'); await page.fill('#qrnote', 'For the check.'); await shot('dialog');
  await page.click('#qrok'); await page.evaluate((p) => { $("fname").value = p; }, process.env.REPORT); await page.click('#fok'); await until(() => /Open it/.test($("qrdone").textContent));
  const html = fs.readFileSync(process.env.REPORT, 'utf8'); h.ok(/prepared by Someone/.test(html) && /The map as drawn in the viewer/.test(html) && /3 elements across a feature/.test(html) && /harbor_levee/.test(html) && /cross-sections/.test(html), 'the report holds the settings, the map and the channels');
  const [tab] = await Promise.all([page.context().waitForEvent('page'), page.click('#qrdone a')]); await tab.waitForLoadState(); h.ok(/mesh quality report/.test(await tab.title()) && await tab.evaluate(() => [...document.images].every(i => i.naturalWidth > 100) && document.documentElement.scrollWidth <= innerWidth), 'and opens, every picture in it');
  if (process.env.SHOTS) await tab.screenshot({ path: `${process.env.SHOTS}/trust_report.png`, fullPage: true }); await tab.close();
};
