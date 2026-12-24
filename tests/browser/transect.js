// The transect tool on the sample harbor: drawn with the mouse, the plot, the pointer on the map, water level, table, an edit of the mesh, closing.
module.exports = async (page, h) => {
  const shot = async (n) => { if (process.env.SHOTS) await page.screenshot({ path: `${process.env.SHOTS}/sec${n}.png` }); };
  await page.keyboard.press('t'); h.ok(await page.evaluate(() => !S.measure && /Add an elevation model/.test($("toast").textContent)), 'nothing to cut yet: it says what is missing');
  await page.click('#startsample'); await page.waitForFunction(() => S.tour, null, { timeout: 60000 });
  await page.evaluate(() => { endTour(); fitTo([...llToMerc(-60.045, 35.035), ...llToMerc(-59.955, 34.985)]); }); await page.waitForTimeout(300);
  const at = async (lo, la) => h.mapXY(...await page.evaluate(([lo, la]) => toScreen(...llToMerc(lo, la)), [lo, la]));
  const draw = async (...pts) => { for (const [i, p] of pts.entries()) { const [x, y] = await at(...p); await page.mouse.move(x, y); if (i < pts.length - 1) { await page.mouse.click(x, y); await page.waitForTimeout(320); } else await page.mouse.dblclick(x, y); } await page.waitForFunction(() => S.sec && S.sec.r, null, { timeout: 20000 }); };
  await page.keyboard.press('t'); h.ok(await page.evaluate(() => S.measure.section && $("tbsection").classList.contains("on") && !$("tbmeasure").classList.contains("on")), 'T starts it');
  await draw([-60.02, 35.012], [-59.98, 35.012]);
  let r = await page.evaluate(() => ({ ...S.sec.r, pts: S.sec.line.length }));
  h.ok(r.pts === 2 && !S0(r) && Math.abs(r.length - 3643) < 40 && Math.min(...r.model) < -10.5, 'before there is a mesh: the elevation model alone, with its dredged channel'); await page.waitForTimeout(200); await shot(1);
  await page.evaluate(async () => { await buildDomain(); await buildEdgefx(); $("gitmax").value = 25; await generateMesh(); });
  await page.waitForFunction(() => S.meta.has_mesh && !S.build.running && S.sec && S.sec.r.element.length > 3, null, { timeout: 240000 });
  h.ok(/no depths yet/.test(await page.evaluate(() => $("secsum").textContent)), 'the mesh joins by itself, with the depths its nodes would take');
  await page.evaluate(() => $("irun").click()); await page.waitForFunction(() => S.meta.real_depth && S.sec.r.source === "the mesh's depths", null, { timeout: 60000 });
  await page.evaluate(() => { fitTo([...llToMerc(-60.045, 35.035), ...llToMerc(-59.955, 34.985)]); setStage(2); }); await page.waitForTimeout(500);
  r = await page.evaluate(() => S.sec.r); const text = await page.evaluate(() => $("secsum").textContent);
  h.ok(Math.abs(r.change) < 15 && /flow area/.test(text) && /deepest: mesh -\d/.test(text) && r.size, 'flow area compared: ' + text);
  const b = await page.$eval('#seccv', c => { const q = c.getBoundingClientRect(); return [q.left, q.top, q.width, q.height]; });
  await page.mouse.move(b[0] + 0.52 * b[2], b[1] + 60); await page.waitForTimeout(200); await shot(2);
  h.ok(await page.evaluate(() => Math.abs(S.sec.hover / S.sec.r.length - 0.5) < 0.1 && secPlace(S.sec.hover)[0] > S.sec.line[0][0]), 'the pointer on the plot is a place on the map');
  const a0 = r.area_mesh; await page.fill('#seclevel', '2'); await page.dispatchEvent('#seclevel', 'change'); await page.waitForFunction((a) => S.sec.r.area_mesh > a, a0, { timeout: 10000 }); h.ok(true, 'a higher water level, a larger flow area');
  await page.click('#secsave'); await page.evaluate((p) => { $("fname").value = p; }, process.env.OUT); await page.click('#fok'); await page.waitForFunction(() => /Transect written/.test($("toast").textContent), null, { timeout: 10000 }); h.ok(true, 'saved as a table');
  await page.evaluate(() => { if ($("fdlg").style.display === "block") $("fclose").click(); });
  const v = await page.evaluate(() => S.sec.asked); await page.evaluate(async () => { await post("/api/undo", {}); await refresh(null); }); await page.waitForFunction((v) => S.sec.asked !== v, v, { timeout: 10000 }); h.ok(true, 'follows a change of the mesh');
  await page.click('#secagain'); await draw([-60.002, 35.012], [-59.985, 35.008], [-59.975, 35.0125]); h.ok(await page.evaluate(() => S.sec.r.corners.length === 3), 'a line with a bend'); await shot(3);
  await page.evaluate(() => { fitTo([...llToMerc(-60.045, 35.075), ...llToMerc(-60.0, 35.05)]); $("seclevel").value = 0; }); await page.waitForTimeout(400);
  await page.click('#secagain'); await draw([-60.022, 35.0585], [-60.022, 35.072]);
  r = await page.evaluate(() => S.sec.r); h.ok(r.weirs.length === 1 && r.weirs[0][2] === 4.5 && r.weirs[0][1] - r.weirs[0][0] > 20 && r.weirs[0][1] - r.weirs[0][0] < 32 && await page.evaluate(() => secScale().z1 > 4.5), 'across the levee: a weir with its crest at 4.5 m');
  { const q = await page.$eval('#seccv', c => { const q = c.getBoundingClientRect(); return [q.left, q.top]; }), x = await page.evaluate(() => { const w = S.sec.r.weirs[0]; return secScale().x((w[0] + w[1]) / 2); }); await page.mouse.move(q[0] + x, q[1] + 50); await page.waitForTimeout(250); await shot(4); }
  for (const w of [1500, 1400]) { await page.setViewportSize({ width: w, height: 900 }); await page.waitForTimeout(200);
  h.ok(await page.evaluate(() => $('adddata').getBoundingClientRect().right <= innerWidth && $('adddata').offsetLeft + $('adddata').offsetWidth <= $('adddata').offsetParent.clientWidth), 'the task bar has room for every button at ' + w); }
  await page.mouse.move(700, 200); await page.keyboard.press('Escape'); h.ok(await page.evaluate(() => !S.sec && $("secpan").style.display === "none"), 'Esc closes it');
  await page.keyboard.press('m'); h.ok(await page.evaluate(() => S.measure && !S.measure.section), 'measuring works as before');
};
const S0 = (r) => r.element.length > 0;
