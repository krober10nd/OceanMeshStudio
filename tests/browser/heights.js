// Crests and heights from points: a survey of the sample's levee looked at, set, undone, kept through a new generation, and seen in the transect; then nodes on the shoreline.
module.exports = async (page, h) => {
  const shot = async (n) => { if (process.env.SHOTS) await page.screenshot({ path: `${process.env.SHOTS}/heights_${n}.png` }); };
  const until = (f, a) => page.waitForFunction(f, a, { timeout: 90000 });
  const crest = () => page.evaluate(async () => { const r = await post("/api/bc/list", {}); const w = (r.strings || r.list || r.rows || []).find(b => b.crest); return w && w.crest; });
  await page.click('#startsample'); await until(() => S.tour);
  await page.evaluate(async () => { endTour(); await buildDomain(); await buildEdgefx(); $("gitmax").value = 20; await generateMesh(); }); await until(() => S.meta.has_mesh && !S.build.running);
  await page.evaluate(() => { setStage(2); $("irun").click(); }); await until(() => S.meta.real_depth);
  h.ok(JSON.stringify(await crest()) === '[4.5,4.5]', 'one crest for the whole levee to begin with');
  await page.evaluate(() => { window.confirm = () => true; openSection("i-xyz"); }); await page.click('#xyzlook'); h.ok(/Choose the file/.test(await page.evaluate(() => $("toast").textContent)), 'asks for the file');
  await page.click('#xyzpick'); await page.evaluate((p) => { $("fname").value = p; }, process.env.XYZ); await page.click('#fok'); await until(() => $("xyzpath").value.endsWith(".xyz"));
  await page.click('#xyzlook'); await until(() => S.xyz); const v = await page.evaluate(() => S.meta.version);
  h.ok(await page.evaluate(() => /^Would set: .*crest of \d+ node pairs on 1 weir/.test($("xyzout").textContent) && S.xyz.values.every(x => x === null || (x > 4 && x < 5.2)) && S.xyz.points.length > 100), 'looking first says what it would do'); await page.waitForTimeout(500); await shot('look');
  h.ok(JSON.stringify(await crest()) === '[4.5,4.5]', 'and changes nothing');
  await page.click('#xyzrun'); await until((v) => S.meta.version > v && (S.meta.heights_kept || []).length === 1, v); let c = await crest(); h.ok(c[0] < 4.6 && c[1] > 4.9, `crests set: ${c}`); h.ok(await page.evaluate(() => /Set again each time: weir crests from crest\.xyz/.test($("xyzkept").textContent)), 'kept');
  // the wall in the transect has the height of the survey there
  await page.evaluate(() => { S.xyz = null; openSectionPlot([llToMerc(-60.0245, 35.0585), llToMerc(-60.0245, 35.072)]); }); await until(() => S.sec && S.sec.r && S.sec.r.weirs.length === 1); c = await crest(); h.ok(await page.evaluate((c) => { const w = S.sec.r.weirs[0][2]; return w > c[0] && w < c[1] && w !== 4.5; }, c), 'the transect draws the surveyed crest'); await shot('section'); await page.evaluate(() => closeSectionPlot());
  await page.keyboard.press('Control+z'); await until((c) => S.meta.version, c); await page.waitForTimeout(600); h.ok(JSON.stringify(await crest()) === '[4.5,4.5]', 'undone in one step');
  // a new mesh takes the survey by itself
  const n = await page.evaluate(() => S.meta.version); await page.evaluate(async () => { setStage(1); $("gitmax").value = 12; await generateMesh(); }); await until((n) => S.meta.version > n && !S.build.running, n); c = await crest(); h.ok(c[1] > 4.9, `generated again: ${c}`);
  await page.evaluate(() => { setStage(2); openSection("i-xyz"); }); await page.click('#xyzkept button'); await until(() => !S.meta.heights_kept.length); h.ok(true, 'and forgotten when asked');
  // nodes: every node near the points
  await page.evaluate(() => { $("irun").click(); }); await until(() => S.meta.real_depth); await page.selectOption('#xyzto', 'lines'); h.ok(await page.evaluate(() => $("xyzclearrow").style.display === "none"), 'no crest option for nodes');
  await page.fill('#xyzwithin', '20'); await page.click('#xyzrun'); await until(() => /No nodes on kept lines lie within 20 m/.test($("xyzout").textContent)); h.ok(true, 'says when nothing is near');
  await page.selectOption('#xyzto', 'nodes'); await page.fill('#xyzwithin', '120'); await page.fill('#xyzadd', '1'); const u = await page.evaluate(() => S.meta.version); await page.click('#xyzrun'); await until((u) => S.meta.version > u, u);
  h.ok(await page.evaluate(() => /elevation of \d+ nodes near the points: 5\.\d+ to 6\.\d+ m/.test($("xyzout").textContent)), 'node elevations set, a metre higher for the datum'); await shot('nodes');
};
