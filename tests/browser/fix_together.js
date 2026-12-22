// Fix the obvious ones: rounds of areas that do not touch, on several cores; what needs review is listed, or shown.
module.exports = async (page, h) => {
  // the page and the server judge a change by the same rules
  const cases = JSON.parse(require('fs').readFileSync(process.env.REVIEWS));
  const mine = await page.evaluate((C) => C.map(([a, b, f, kind]) => { const r = reviewNeed({ sb: a, sa: b, bndChanged: f.bnd_changed, minRing: f.on_boundary ? 0 : f.min_ring, fixTouched: f.fix_touched, areaChange: f.area_change, newTris: f.added }, kind); return [+r.p.toFixed(9), r.level, r.reasons]; }), cases.map(c => c.slice(0, 4)));
  const off = mine.findIndex((r, i) => JSON.stringify(r) !== JSON.stringify(cases[i][4]));
  h.ok(cases.length > 100 && off < 0, `the same review rules in the page and on the server (${cases.length} cases)` + (off < 0 ? "" : JSON.stringify([mine[off], cases[off]])));
  const calls = []; page.on("request", r => { const u = new URL(r.url()).pathname; if (u.startsWith("/api/")) calls.push(u); });
  await page.evaluate(async () => { setStage(2); openSection("i-walk"); await loadClusters(true); $("walkautokeep").value = "0.3"; $("walkbatchskip").checked = true; });
  const start = await page.evaluate(() => ({ t: S.walk.total, flagged: Object.values(S.meta.counts).reduce((a, b) => a + b, 0) }));
  await page.click("#walkbatch"); await page.waitForFunction(() => /Run ended/.test($("walkbatchinfo").innerText), null, { timeout: 120000 }); await h.idle();
  const r = await page.evaluate(() => ({ text: $("walkbatchinfo").innerText, flagged: Object.values(S.meta.counts).reduce((a, b) => a + b, 0), undo: S.meta.can_undo, off: [...document.querySelectorAll("#right button")].filter(b => b.dataset.was !== undefined).length }));
  const kept = +(r.text.match(/(\d+) changes? kept/) || [0, 0])[1];
  h.ok(kept > 10 && r.flagged < 0.6 * start.flagged && r.undo && r.off === 0, `${kept} of ${start.t} areas fixed: ${start.flagged} flagged before, ${r.flagged} now`);
  const rounds = calls.filter(c => c === "/api/walk/batch").length;
  h.ok(rounds < start.t / 2 && !calls.includes("/api/run"), `in ${rounds} requests, not one for each area`);
  h.ok(/steps? of Undo/.test(r.text), 'it says how many steps Undo takes');
  // take it all back, then run again without setting aside: the run stops with a change shown for review
  for (let i = 0; i < 12 && await page.evaluate(() => S.meta.can_undo); i++) { await page.click("#undo"); await h.idle(); await page.waitForTimeout(100); }
  h.ok(await page.evaluate((n) => Object.values(S.meta.counts).reduce((a, b) => a + b, 0) === n, start.flagged), 'Undo gives the mesh back');
  await page.evaluate(() => { $("walkautokeep").value = "0.12"; $("walkbatchskip").checked = false; $("walkbatchinfo").innerHTML = ""; });
  await page.click("#walkbatch"); await page.waitForFunction(() => /Run ended/.test($("walkbatchinfo").innerText), null, { timeout: 120000 }); await h.idle();
  const q = await page.evaluate(() => ({ text: $("walkbatchinfo").innerText, shown: !!S.walkPreview, p: S.walkPreview && S.walkPreview.review.p }));
  h.ok(/needs your review/.test(q.text) && q.shown && q.p > 0.12, `it stops at the first that needs a look (${Math.round(100 * q.p)}%)`);
};
