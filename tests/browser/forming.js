// The mesh as it forms: off unless asked for, rows and then iterations on the map, triangles close up, switched during a run, gone when the mesh is there.
module.exports = async (page, h) => {
  const until = (f, a) => page.waitForFunction(f, a, { timeout: 90000, polling: 30 }), get = (f, a) => page.evaluate(f, a);
  let asked = 0; page.on('request', (r) => { if (r.url().endsWith('/api/build/forming')) asked++; });
  await page.click('#startsample'); await until(() => S.tour);
  await get(async () => { endTour(); S.nests[0].h0 /= 3; S.nests[1].h0 /= 2; for (const n of S.nests) n.size.max_el /= 3; renderNests(); await buildDomain(); await buildEdgefx(); $("geven").checked = false; $("gclean").checked = false; openSection("b-gen"); fitAll(); });
  h.ok(await get(() => !$("genwatch").checked && $("genwatch").offsetParent !== null), 'a box in Generate mesh, off');
  await get(() => generateMesh()); await until(() => S.build.running); await until(() => S.meta.has_mesh && !S.build.running && $("b-next").open); await h.idle(); h.ok(asked === 0, 'nothing is asked for while it is off'); const n = await get(() => S.meta.nodes);
  // on: what comes, as it comes
  await get(() => { window.confirm = () => true; window.seen = []; const d = drawForm; drawForm = () => { d(); const f = S.form; if (f && !window.seen.some(q => q.k === f.round && q.t === f.tri.length)) window.seen.push({ k: f.round, laying: f.laying, n: f.new.length, fresh: f.new.reduce((a, b) => a + b, 0), t: f.tri.length, p: f.points }); }; });
  await get(() => openSection("b-gen")); await page.click('#genwatch'); await get(() => generateMesh()); await until(() => window.seen.length > 0); h.ok(asked > 0, 'pictures come while it runs'); if (process.env.SHOTS) await page.screenshot({ path: `${process.env.SHOTS}/forming.png` });
  await until(() => window.seen.some(q => !q.laying) || !S.build.running); await until(() => S.meta.has_mesh && !S.build.running && $("b-next").open); await h.idle();
  const s = await get(() => window.seen); h.ok(s.some(q => q.laying && q.fresh > 0) && s.some(q => !q.laying && !q.fresh) && s.every(q => q.n <= 40000 && q.n > 0), `rows, then iterations: ${s.length} pictures`);
  h.ok(await get((n) => !S.form && S.meta.nodes === n, n), 'then the mesh itself, the same as without');
  // close up, off and on again during a run
  await get(() => { window.seen = []; fitTo([...llToMerc(-60.02, 35.05), ...llToMerc(-59.985, 35.03)]); }); await page.waitForTimeout(400); await get(() => { openSection("b-gen"); return generateMesh(); }); await until(() => S.form && S.form.tri.length > 300); h.ok(true, 'close up, the triangles'); if (process.env.SHOTS) await page.screenshot({ path: `${process.env.SHOTS}/forming_close.png` });
  await page.click('#genwatch'); await until(() => !S.form); await page.waitForTimeout(250); const k = asked; await page.waitForTimeout(500); h.ok(asked === k, 'off during a run: no more of them'); const runs = await get(() => S.build.running);
  if (runs) { await page.click('#genwatch'); await until(() => S.form || !S.build.running); h.ok(true, 'and on again'); }
  await until(() => !S.build.running); await h.idle(); h.ok(await get(() => !S.form && projectPayload().state.forms.display.genwatch !== undefined), 'kept with the project');
};
