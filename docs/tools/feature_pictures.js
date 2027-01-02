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
  if (JSON.parse(spec).shoreline) {                  // a shoreline checked for meshing: its panel, and the problems on the map
    await page.evaluate(() => { $("basemap").value = "none"; $("basemap").onchange(); });
    const id = await page.evaluate(async (p) => (await addLayerPath(p, null, "shoreline")).id, JSON.parse(spec).shoreline); await page.waitForTimeout(1500);
    await page.evaluate((id) => { const L = S.layerGL.get(id); L.open = true; L.vh0 = 35; L.vwhere = "all"; L.colour = "#1f5c8b"; L.width = 1.5; renderLayerList();
      fitTo([...llToMerc(-74.10, 40.885), ...llToMerc(-73.72, 40.570)]); }, id);
    await page.click(".vchk"); await page.waitForFunction(() => S.vmarks, null, { timeout: 60000 }); await page.waitForTimeout(1500);
    await page.evaluate(() => { document.activeElement.blur(); for (const i of ["tip", "toast", "island", "marklegend", "attrib"]) if ($(i)) $(i).style.display = "none";
      const row = document.querySelector(".vchk").closest(".lyr"); row.querySelector(".notes").style.display = "none"; row.scrollIntoView({ block: "start" }); redraw(); });
    await page.mouse.move(size[0] / 2, 20); await page.waitForTimeout(2500); await page.screenshot({ path: `${dir}/shoreline.png` });
    console.log(await page.evaluate((id) => JSON.stringify({ map: $("map").getBoundingClientRect(), found: S.layerGL.get(id).vres.replace(/<div.*/, "").replace(/<[^>]*>/g, "|") }), id)); await browser.close(); return;
  }
  if (JSON.parse(spec).constraints) {                // step 4: lines that meet share nodes
    await page.evaluate(async () => { $("basemap").value = "none"; $("basemap").onchange(); setStage(1); const L = [...S.layerGL.values()], id = (r) => L.filter(l => l.role === r).map(l => l.info.id); S.nests = [];
      const n = newNest(id("domain")[0], "bay"); n.h0 = 350; n.constraints = id("constraint"); Object.assign(n.size, { use_dis: true, dis: 0.1, max_el: 700 }); renderNests(); await buildDomain(); await buildEdgefx(); openSection("b-con"); await hfPreview();
      for (const l of S.layerGL.values()) if (l.role === "edgefx" || l.role === "region") l.visible = false; $("hforig").checked = false; renderLayerList(); fitTo([...llToMerc(-70.112, 40.044), ...llToMerc(-69.888, 39.956)]); $("tip").style.display = "none"; $("toast").style.display = "none"; });
    await page.mouse.move(size[0] / 2, 20); await page.waitForTimeout(2500); await page.evaluate(() => { $("toast").style.display = "none"; }); await page.screenshot({ path: `${dir}/constraints.png` }); await browser.close(); return;
  }
  if (JSON.parse(spec).sample) {                     // the sample harbor, built by its own tour, with the obvious ones fixed
    const until = (f, a) => page.waitForFunction(f, a, { timeout: 180000 });
    await page.evaluate(() => { $("basemap").value = "none"; $("basemap").onchange(); }); await page.click('#startsample'); await until(() => S.tour);
    for (const k of [2, 3, 4]) { await page.evaluate((k) => showTour(k), k); await page.click('#tourpress'); await until((k) => S.tour.k > k || !!$("tournext"), k); if (k === 4) await page.click('#tournext'); }
    for (const f of ["S.meta.has_mesh", "S.meta.real_depth"]) { await page.click('#tourpress'); await until((f) => (0, eval)(f) && !!$("tournext"), f); if (/mesh/.test(f)) await page.click('#tournext'); }
    await page.evaluate(() => TOUR_PRESS.walkbatch()); await until(() => S.tour.ran && !S.batch);
    const bad = await page.evaluate(() => Object.entries(S.meta.counts).filter(([k, v]) => v && S.meta.categories[k].severity === "error")); if (bad.length) throw new Error('errors in the mesh: ' + JSON.stringify(bad));
    const show = () => page.evaluate(() => { endTour(); strip(); $("tip").style.display = "none"; $("toast").style.display = "none"; $("showmarks").checked = false; S.flash = null; S.walkTris = null;
      for (const L of S.layerGL.values()) L.visible = false;
      for (const [n, c, w] of [["harbor_waterline", "#c4161c", 2], ["harbor_levee", "#c014c0", 4]]) { const L = [...S.layerGL.values()].find(l => l.info.name.startsWith(n)); L.visible = true; L.colour = c; L.width = w; }
      renderLayerList(); redraw(); });
    // the channels, with their list: the map and the panel beside it
    await page.evaluate(() => { setStage(2); for (const d of document.querySelectorAll("#pane2 > details.acc")) d.open = false; openSection("i-flow"); }); await page.click('#flowrun'); await until(() => S.flow); await show();
    await page.evaluate(async () => { const f = $("field"); f.value = "elevation"; await f.onchange(); for (const i of ["island", "marklegend"]) $(i).style.display = "none"; fitTo([...llToMerc(-60.047, 35.087), ...llToMerc(-59.937, 35.008)]); $("tip").style.display = "none"; $("toast").style.display = "none"; });
    await page.mouse.move(size[0] / 2, 20); await page.waitForTimeout(4000); await page.screenshot({ path: `${dir}/viewer.png` });
    console.log(await page.evaluate(() => JSON.stringify({ map: $("map").getBoundingClientRect(), pane: $("pane2").getBoundingClientRect(), nodes: S.meta.n_nodes, elements: S.meta.n_elems, counts: S.meta.counts })));
    // the channel where the elevation model seems wrong if there is one, else the worst, opened with its surroundings
    await page.evaluate(() => { openChannel(Math.max(0, S.flow.regions.findIndex(g => g.doubts.length))); $("edgelen").checked = false; $("labels").value = "off"; $("legend").style.visibility = "hidden"; redraw(); }); await until(() => S.ch && S.ch.r && !S.ch.busy);
    await page.evaluate(() => { document.activeElement.blur(); $("tip").style.display = "none"; }); await page.mouse.move(size[0] / 2, 20); await page.waitForTimeout(4000); await page.screenshot({ path: `${dir}/channel.png` });
    console.error(await page.evaluate(() => $("chres").textContent)); await page.evaluate(() => { $("legend").style.visibility = ""; closeChannel(true); $("flowclear").click(); }); await show();
    // a place that holds the time step down: what would change there
    await page.evaluate(() => { openSection("i-step"); }); await until(() => S.dtPlaces); await page.evaluate(async () => { await loadSteps(+(S.dtPlaces.now * 1.45).toPrecision(3)); const P = S.dtPlaces.places, k = P.findIndex(p => p.nodes > 5 && p.nodes < 40 && p.depth > 2); openStepFix(Math.max(k, 0)); $("edgelen").checked = false; $("labels").value = "off"; $("legend").style.visibility = "hidden"; redraw(); }); await until(() => S.st && S.st.r && !S.st.busy);
    await page.evaluate(() => { document.activeElement.blur(); $("tip").style.display = "none"; }); await page.mouse.move(size[0] / 2, 20); await page.waitForTimeout(4000); await page.screenshot({ path: `${dir}/step.png` });
    console.error(await page.evaluate(() => $("stres").textContent)); await page.evaluate(() => { $("legend").style.visibility = ""; closeStepFix(true); S.dtPlaces = null; }); await show();
  }
  if (JSON.parse(spec).done) {                     // a mesh that was fixed on the command line: a place that was changed, and the signs of the others
    await page.evaluate(() => { $("basemap").value = "none"; $("basemap").onchange(); });
    const until = (f) => page.waitForFunction(f, null, { timeout: 60000 }); await until(() => S.dn && S.dn.r); await page.waitForTimeout(500);
    await page.evaluate(() => { $("toast").style.display = "none"; setStage(2); $("showmarks").checked = false; $("showmarks").dispatchEvent(new Event("change")); $("islandmin").click(); $("labels").value = "off"; $("edgelen").checked = false; $("legend").style.visibility = "hidden"; });
    const k = await page.evaluate(() => { const R = S.dn.r.places.filter(p => p.kind === "timestep" && p.state === "done"), near = (p) => S.dn.r.places.filter(q => stNear(q.at, p.at) < 1.6e-5).length; return R.sort((a, b) => near(b) - near(a))[0].i; });
    await page.evaluate((i) => openDone(i), k); await until(() => S.dn.sel); await page.evaluate(() => { S.zoom -= 0.35; redraw(); $("tip").style.display = "none"; }); await page.mouse.move(size[0] / 2, 20); await page.waitForTimeout(2500); await page.screenshot({ path: `${dir}/done.png` });
    console.log(JSON.stringify(await page.evaluate(() => { const b = $("map").getBoundingClientRect(); return { left: b.left, top: b.top, right: b.right, bottom: b.bottom }; }))); await browser.close(); return;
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
