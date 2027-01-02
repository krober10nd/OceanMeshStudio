// Over land: the card's choice, the bathtub from the open water, a seed on the map, a drawn floodplain, the limit over land; and the trust tools together.
module.exports = async (page, h) => {
  const shot = async (n) => { if (process.env.SHOTS) await page.screenshot({ path: `${process.env.SHOTS}/land_${n}.png` }); };
  const until = (f, a) => page.waitForFunction(f, a, { timeout: 90000 });
  const nodesIn = (lo, la, r) => page.evaluate(async ([lo, la, r]) => { const a = llToMerc(lo - r, la - r), b = llToMerc(lo + r, la + r); const q = await post("/api/select", { region: { type: "bbox", coords: [a, b].flat() } }); return q.nodes ?? q.elements ?? q.n ?? q.count; }, [lo, la, r]);
  await page.click('#startsample'); await until(() => S.tour); await page.evaluate(() => { endTour(); openSection("b-nests"); });
  h.ok(await page.evaluate(() => S.nests.every(n => overLand(n) === "z" && +n.size.max_el_land === 150) && S.nests[0].h0 === 150 && document.querySelectorAll("#nestlist .ov").length === 2 && $("seedrow").style.display !== "none"), 'the sample is meshed up to an elevation, at most 150 m over land'); await shot('card');
  await page.evaluate(async () => { await buildDomain(); }); const a0 = await page.evaluate(() => S.build.domain && (S.build.area_km2 || S.build.domain.area_km2 || 0));
  // a seed in the hollow: it is part of the domain then
  await page.evaluate(() => { const c = llToMerc(-59.9715, 35.0746); fitTo([c[0] - 6e-5, c[1] - 6e-5, c[0] + 6e-5, c[1] + 6e-5]); }); await page.waitForTimeout(300);
  await page.evaluate(() => openSection('b-nests')); await page.click('#seedpick'); const [mx, my] = await h.mapXY(...await page.evaluate(() => toScreen(...llToMerc(-59.9715, 35.0746)))); await page.mouse.click(mx, my); h.ok(await page.evaluate(() => S.seeds.length === 1 && /1 seed besides/.test($("seedinfo").textContent)), 'a click on the map adds a seed'); await page.keyboard.press('Escape'); h.ok(await page.evaluate(() => !S.seedPick), 'Esc stops');
  await page.evaluate(async () => { await buildDomain(); }); await page.waitForTimeout(400); await shot('seed'); const log = await page.evaluate(() => buildRequest().seeds.length); h.ok(log === 1, 'the seed goes with the build');
  await page.evaluate(() => openSection('b-nests')); await page.click('#seedclear'); h.ok(await page.evaluate(() => !S.seeds.length && $("seedclear").style.display === "none"), 'and is removed again');
  // a floodplain drawn already
  const id = await page.evaluate(async () => { const p = [[-60.1, 34.99], [-59.9, 34.99], [-59.9, 35.03], [-60.1, 35.03]].map(q => llToMerc(...q)); const i = await nestFromPolygon(p, { smooth: false, name: "my floodplain" }); S.nests.pop(); S.layerGL.get(i).role = "ignore"; renderNests(); return i; });
  await page.evaluate((id) => { const s = document.querySelectorAll("#nestlist .ov")[0]; s.value = String(id); s.onchange({ target: s }); }, id);
  h.ok(await page.evaluate((id) => S.nests[0].flood === +id && S.nests[0].floodplain === "" && S.layerGL.get(+id).role === "floodplain" && buildRequest().nests[0].flood === +id && buildRequest().nests[1].flood === null, id), 'the mesh can end at a floodplain drawn already');
  await page.evaluate(() => { S.nests.pop(); renderNests(); }); await page.evaluate(async () => { for (const L of [...S.layerGL.values()]) if (L.role === "weir") L.role = "ignore"; await buildDomain(); await buildEdgefx(); window.confirm = () => true; $("gitmax").value = 15; await generateMesh(); }); await until(() => S.meta.has_mesh && !S.build.running); await page.evaluate(() => fitAll()); await page.waitForTimeout(700); await shot('drawn');
  const along = (lo, a, b) => page.evaluate(async ([lo, a, b]) => { const r = await post("/api/transect", { line: [llToMerc(lo, a), llToMerc(lo, b)] }); return r.ok ? r.element.length : -1; }, [lo, a, b]);
  h.ok(await along(-60.08, 35.022, 35.028) > 2 && await along(-60.08, 35.032, 35.04) < 1, 'and does: elements on land inside it, none beyond');
  // removing the layer takes the choice off
  await page.evaluate((id) => removeLayer(+id, false), id); await until(() => !S.nests[0] || !S.nests[0].flood); h.ok(true, 'removing the layer removes the choice');
  // the time step and the channels stand together, and the transect button is a line
  await page.evaluate(() => { setStage(2); document.querySelectorAll("#pane2 details").forEach(d => { d.open = false; }); $("i-step").scrollIntoView({ block: "center" }); });
  h.ok(await page.evaluate(() => { const n = $("i-step"); return n.previousElementSibling.textContent === "Time step and channels" && n.nextElementSibling.id === "i-flow" && $("i-report") && !!$("tbsection").querySelector("svg path"); }), 'time step and channels under one heading'); await shot('trust');
  await page.evaluate(() => { openSection("i-report"); $("qropen").click(); }); h.ok(await page.evaluate(() => $("qrdlg").style.display === "block"), 'the report opens from there'); await page.click('#qrcancel');
};
