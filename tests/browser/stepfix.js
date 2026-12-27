// What holds the time step down, mended on the sample harbor: one place with its surroundings, adjusting it, applying, the next, skipping, the bed, undo, all at once.
module.exports = async (page, h) => {
 const shot = async (n) => { if (process.env.SHOTS) { await page.waitForTimeout(700); await page.evaluate(() => { $("toast").style.display = "none"; }); await page.screenshot({ path: `${process.env.SHOTS}/step_${n}.png` }); } };
 const until = (f, a) => page.waitForFunction(f, a, { timeout: 60000 }), ready = () => until(() => S.st && S.st.r && !S.st.busy && !S.st.more), again = async (act) => { await page.evaluate(() => { S.st.r.seen = true; }); await act(); await until(() => S.st && S.st.r && !S.st.r.seen && !S.st.busy && !S.st.more); };
 const get = (f) => page.evaluate(f), aim = async (t) => { await page.fill('#stepaim', String(t)); await page.press('#stepaim', 'Tab'); await until((t) => S.dtPlaces && !S.dtPlaces.suggested && Math.abs(S.dtPlaces.target - t) < 1e-9, t); };
 await page.click('#startsample'); await until(() => S.tour);
 await page.evaluate(async () => { endTour(); await buildDomain(); await buildEdgefx(); $("gitmax").value = 25; await generateMesh(); }); await until(() => S.meta.has_mesh && !S.build.running);
 await page.evaluate(async () => { setStage(2); $("irun").click(); }); await until(() => S.meta.real_depth);
 await page.evaluate(() => { $("islandmin").click(); $("showmarks").checked = false; $("labels").value = "off"; $("labels").dispatchEvent(new Event("change")); openSection("i-step"); }); await until(() => S.dtPlaces && S.dtPlaces.version === S.meta.version);
 const now = await get(() => S.dtPlaces.now); await aim(+(now * 1.25).toPrecision(3)); const n0 = await get(() => S.dtPlaces.n_places); h.ok(n0 >= 2, `${n0} places in the way of ${await get(() => S.dtPlaces.target)} s, ${now.toFixed(2)} s now`); await shot('list');
 // a place: what would change; nothing has yet
 await page.click('#stepout .trow[data-i="0"]'); await ready(); await shot('place');
 const a = await get(() => ({ r: S.st.r, title: $("sttitle").textContent, text: $("stres").textContent, table: $("stwhat").textContent, v: S.st.version === S.meta.version }));
 h.ok(a.v && a.r.changed > 0 && a.r.limit[1] > a.r.limit[0] && a.r.outline.length > 4 && /Place 1 of/.test(a.title) && /aimed for/.test(a.text) && /Largest time step here/.test(a.table) && /channel/i.test(a.table), `${a.r.limit[0].toFixed(2)} s to ${a.r.limit[1].toFixed(2)} s: ${a.r.moved} moved, ${a.r.turned} flipped, ${a.r.removed} removed`);
 await page.keyboard.down('v'); h.ok(await get(() => S.st.was), 'V shows the mesh as it is'); await shot('was'); await page.keyboard.up('v'); h.ok(await get(() => !S.st.was), 'and lets go');
 // only the bed, within its limit
 await again(() => page.uncheck('#stmove')); await again(() => page.uncheck('#stflip')); await page.uncheck('#stremove'); await until(() => S.st.r.changed === 0 && !S.st.busy); h.ok(await get(() => $("stapply").disabled && $("stcoast").disabled && /Not reached/.test($("stres").textContent)), 'nothing allowed, nothing to apply, and it says so');
 await page.check('#stbed'); await until(() => S.st.r && !S.st.busy); const deep = await get(() => S.dtPlaces.places.findIndex(p => p.depth > 1.8)); await page.evaluate((k) => openStepFix(k), deep); await ready(); const b = await get(() => S.st.r); h.ok(b.shallower > 3 && b.limit[1] > b.limit[0] && b.moved === 0 && b.removed === 0 && b.share <= 20.01, `the bed: ${b.shallower} nodes, at most ${b.share}% shallower`); await shot('bed');
 await again(() => page.fill('#stmost', '5').then(() => page.press('#stmost', 'Tab'))); h.ok(await get(() => S.st.r.share <= 5.01), 'the limit holds');
 // the region: a corner dragged, reach, start over
 const c = await get(() => { const P = S.st.shape.map(p => toScreen(...p)), k = P.reduce((q, p, i) => p[0] > P[q][0] ? i : q, 0), m = $("map").getBoundingClientRect(); return [P[k][0] + m.left, P[k][1] + m.top, P.length]; });
 await again(async () => { await page.mouse.move(c[0], c[1]); await page.mouse.down(); await page.mouse.move(c[0] + 40, c[1], { steps: 4 }); await page.mouse.up(); }); h.ok(await page.evaluate((n) => S.st.outline && S.st.outline.length === n, c[2]), 'the outline follows the mouse');
 const t1 = await get(() => S.st.r.before.tri.length); await again(() => page.fill('#streach', '6').then(() => page.press('#streach', 'Tab'))); h.ok(await page.evaluate((t) => !S.st.outline && S.st.r.before.tri.length > t, t1), 'reaches farther');
 await page.evaluate(() => openStepFix(0)); await ready(); await page.click('#streset'); await ready(); h.ok(await page.evaluate((m) => $("stmove").checked && !$("stbed").checked && S.st.r.moved === m, a.r.moved), 'and as it was proposed');
 // applied, and on to the next one; skipped; undo
 const w = await get(() => S.st.r.whole[1]), k0 = await get(() => S.dtPlaces.n_nodes); await page.click('#stapply'); await until((k) => S.st && S.dtPlaces.version === S.meta.version && S.dtPlaces.n_nodes < k && S.st.version === S.meta.version, k0); await ready();
 h.ok(await page.evaluate((w) => Math.abs(S.dtPlaces.now - w) < 1e-6 * w, w), `applied: the mesh allows ${w.toFixed(2)} s, as was said, and on to the next`); await shot('next');
 if (await get(() => S.dtPlaces.n_places > 1)) { const m = await get(() => S.st.at.node); await page.click('#stskip'); await until((m) => S.st && S.st.at.node !== m, m); await ready(); h.ok(true, 'skipped'); }
 await get(() => document.activeElement.blur()); await page.keyboard.press('Escape'); h.ok(await get(() => !S.st && $("stpan").style.display === "none"), 'Escape closes it');
 await page.evaluate(async () => { await post("/api/undo", {}); await refresh(null); }); await until(() => S.dtPlaces && S.dtPlaces.version === S.meta.version); h.ok(await page.evaluate((t) => Math.abs(S.dtPlaces.now - t) < 1e-9, now), 'one undo step');
 // everything at once
 await page.click('#stepall'); await until(() => S.stepFix && S.dtPlaces.version === S.meta.version); const f = await get(() => ({ n: S.dtPlaces.n_places, now: S.dtPlaces.now, text: $("stepdone").textContent })); h.ok(f.n < n0 && f.now > now && /allows/.test(f.text), f.text); await shot('all');
 // from the walkthrough of the issues, with the check's own time step and limit
 await page.evaluate(async () => { await post("/api/undo", {}); await refresh(null); }); await until(() => S.dtPlaces && S.dtPlaces.version === S.meta.version && S.dtPlaces.n_places > 1); await aim(+(now * 1.25).toPrecision(3)); await page.click('#stepuse'); await until(() => S.meta.thresholds.dt > 0 && S.meta.counts.courant > 0);
 await page.evaluate(async () => { $("i-step").open = false; for (const k of Object.keys(S.meta.categories)) setCatOn(k, k === "courant"); openSection("i-walk"); await loadClusters(); }); await until(() => S.walk && S.walk.clusters.length && $("walkstep")); await page.click('#walkstep'); await ready();
 h.ok(await get(() => S.dtPlaces.cr === S.meta.thresholds.max_courant && S.st.r.changed > 0), 'opened from the walkthrough'); await page.click('#stclose');
};
