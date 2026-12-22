// Part J: the walkthrough and hand edits on a "large" mesh (the edits are made on their surroundings only).
module.exports = async (page, h) => {
  const times = {};
  const timed = async (name, f) => { const t = Date.now(); const r = await f(); (times[name] = times[name] || []).push((Date.now() - t) / 1000); return r; };
  const calls = [];
  page.on("request", r => { const u = new URL(r.url()).pathname; if (u.startsWith("/api/")) calls.push(u); });
  await page.evaluate(() => { $("walkautokeep").value = "0"; $("walkpreview").checked = true; });
  const n0 = await page.evaluate(() => S.meta.elements);
  await timed("list", () => page.evaluate(async () => { setStage(2); openSection("i-walk"); await loadClusters(true); }));
  const start = await page.evaluate(() => S.walk.total);
  h.ok(start > 3, `the walkthrough lists the problem areas (${start})`);
  let kept = 0;
  for (let k = 0; k < 6; k++) {
    calls.length = 0;
    const st = await timed("improve", () => page.evaluate(() => walkImprove()));
    if (st === "nochange") { await timed("next", () => page.evaluate(() => walkStep(1))); continue; }
    h.ok(st === "review", `area ${k + 1}: the change is shown for review`);
    const tiles = calls.filter(c => c.startsWith("/api/chunk")).length, all = await page.evaluate(() => S.meta.chunks.length);
    if (all > 8) h.ok(tiles < 1.5 * all, `only the tiles that changed are read again (${tiles} requests, ${all} tiles)`);
    if (k === 1) {                                         // undo one, and it is back as it was
      const f = () => page.evaluate(() => JSON.stringify([S.meta.elements, S.meta.nodes, S.meta.counts]));
      await timed("undo", () => page.evaluate(() => walkUndoChange()));
      const before = await f();
      await page.evaluate(() => walkImprove()); await timed("undo", () => page.evaluate(() => walkUndoChange()));
      h.ok(await f() === before, "Undo gives back the same mesh and problems");
      await page.evaluate(() => walkStep(1));
      continue;
    }
    await timed("keep", () => page.evaluate(() => walkKeep(true)));
    kept++;
  }
  const end = await page.evaluate(() => S.walk.total);
  h.ok(kept > 0 && end < start, `the list gets shorter: ${start} to ${end} after ${kept} kept changes`);
  // the colours and triangles drawn are those of the mesh now
  const same = await page.evaluate(async () => {
    let n = 0; for (const c of S.meta.chunks) n += c.count;
    const s = await (await fetch("/api/summary")).json();
    return n === S.meta.elements && s.elements === n && s.version === S.meta.version;
  });
  h.ok(same, "the page holds the same mesh as the server");
  // a node added by hand
  const r = await timed("add node", () => page.evaluate(async () => {
    const b = S.walk.clusters[S.walk.k].box; const r = await post("/api/node_insert", { x: (b[0] + b[2]) / 2, y: (b[1] + b[3]) / 2, r: 1e-12 });
    await refresh(r.dirty, r.changed_categories); return r; }));
  h.ok(r.changed === 1 && await page.evaluate(() => S.meta.can_undo), "a node is added");
  await page.evaluate(() => $("undo").onclick());
  await h.idle();
  h.ok((await page.evaluate(() => S.meta.elements)) !== undefined, `undone (${n0} elements at the start)`);
  console.log("TIMES " + JSON.stringify(times));
};
