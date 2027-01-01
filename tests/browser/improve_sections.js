// Improve mesh: plain sections in working order, and the time step with the largest Courant number set in one place.
module.exports = async (page, h) => {
  const until = (f, a) => page.waitForFunction(f, a, { timeout: 60000 }), get = (f, a) => page.evaluate(f, a);
  await get(() => setStage(2));
  const L = await get(() => { const o = []; for (const e of $("pane2").children) if (e.className === "sechead") o.push([e.textContent]); else o[o.length - 1].push(e.id); return o; });
  h.ok(JSON.stringify(L) === JSON.stringify([["Mesh quality", "i-walk", "i-select", "i-hand", "i-auto"], ["Depths and heights", "i-bathy", "i-xyz"], ["Time step and channels", "i-step", "i-flow"],
    ["Model input", "i-bc", "i-f13", "i-river", "i-f15"], ["Remesh and merge", "i-ops", "i-nest"], ["Checks and reports", "i-checks", "i-stats", "i-report"]]), 'six sections: ' + L.map(q => q[0]).join(', '));
  h.ok(await get(() => ![...document.querySelectorAll("#pane2 .sechead, #pane2 > details > summary")].some(e => e.textContent.includes("?"))), 'no title is a question');
  h.ok(await get(() => [...document.querySelectorAll("#pane2 input")].filter(e => /courant/i.test((e.previousElementSibling || {}).textContent || "")).length === 1), 'one field for the largest Courant number');
  await page.click('#startsample'); await until(() => S.tour);
  await get(async () => { endTour(); await buildDomain(); await buildEdgefx(); $("gitmax").value = 25; await generateMesh(); }); await until(() => S.meta.has_mesh && !S.build.running); await get(() => setStage(2));
  await until(() => $("walkready").textContent);
  h.ok(await get(() => /no depths yet/.test($("dtsays").textContent) && $("stepstate").textContent === "needs depths" && /no depths yet/.test($("walkready").textContent) && /Add depths/.test($("walkdt").textContent)), 'without depths it says that it needs them');
  // x
  await page.click('#walkdt'); h.ok(await get(() => $("i-bathy").open), 'the button of the issues opens the depths'); await page.click('#i-step > summary'); await page.click('#dtsays a'); h.ok(await get(() => $("i-bathy").open), 'and so does the link under Time step');
  await get(() => $("irun").click()); await until(() => S.meta.real_depth && !/no depths/.test($("walkready").textContent)); await h.idle(); await get(() => openSection("i-walk"));
  h.ok(await get(() => /no time step is set/.test($("walkready").textContent) && $("stepstate").textContent === "not set"), 'with depths the issues say that no time step is set');
  await page.click('#walkdt'); await until(() => S.dtPlaces && S.dtPlaces.version === S.meta.version); h.ok(await get(() => $("i-step").open && document.activeElement.id === "dt" && +$("cfl").value === 0.5), 'the button opens it, ready to type');
  const now = await get(() => S.dtPlaces.now), check = async (dt) => { await page.fill('#dt', String(dt)); await page.click('#applydt'); await until((t) => S.meta.thresholds.dt === t, dt); await h.idle(); };
  const small = +(now * 0.8).toFixed(3); await check(small); h.ok(await get(() => /No node is above 0.5/.test($("dtsays").textContent) && /passed/.test($("stepstate").textContent) && !$("walkdt") && S.meta.thresholds.max_courant === 0.5), `${small} s passes`);
  const big = +(now * 1.5).toFixed(3); await check(big); h.ok(await get(() => S.meta.counts.courant > 0 && $("dtsays").textContent.startsWith(S.meta.counts.courant.toLocaleString() + " node") && /above/.test($("stepstate").textContent)), `${big} s does not`);
  await until((t) => S.dtPlaces && S.dtPlaces.version === S.meta.version && Math.abs(S.dtPlaces.target - t) < 1e-6 && S.dtPlaces.n_places > 0, big); h.ok(true, 'and the places in its way are listed');
  const n = await get(() => S.meta.counts.courant); await page.fill('#cfl', '5'); await page.press('#cfl', 'Tab'); await until(() => S.meta.thresholds.max_courant === 5); await h.idle(); h.ok(await get((n) => (S.meta.counts.courant || 0) < n, n), 'another limit is checked at once');
  await page.fill('#cfl', '0.5'); await page.press('#cfl', 'Tab'); await until(() => S.meta.thresholds.max_courant === 0.5); await h.idle();
  const nodes = await get(() => S.meta.nodes); await get(() => { $("crrun").closest("details").open = true; }); await page.click('#crrun'); await until((k) => S.meta.nodes < k, nodes); h.ok(true, 'removing nodes uses the same time step');
  await page.fill('#dt', ''); await page.press('#dt', 'Enter'); await until(() => !S.meta.thresholds.dt); await h.idle(); h.ok(await get(() => $("stepstate").textContent === "not set" && !!$("walkdt")), 'an empty time step turns the check off');
};
