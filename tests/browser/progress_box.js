// The progress box: steps, times and quality of a run, docked above the side panel or below the map, or floating; by dragging and without; remembered.
module.exports = async (page, h) => {
  const until = (f, a) => page.waitForFunction(f, a, { timeout: 90000, polling: 40 }), get = (f, a) => page.evaluate(f, a), box = (q) => get((q) => { const r = document.querySelector(q).getBoundingClientRect(); return { l: r.left, t: r.top, r: r.right, b: r.bottom, w: r.width, h: r.height }; }, q);
  const shot = async (n) => { if (process.env.SHOTS) await page.screenshot({ path: `${process.env.SHOTS}/progress_${n}.png` }); };
  await page.click('#startsample'); await until(() => S.tour);
  await get(async () => { endTour(); window.confirm = () => true; S.nests[0].h0 /= 3; S.nests[1].h0 /= 3; for (const n of S.nests) n.size.max_el /= 4; renderNests(); await buildDomain(); await buildEdgefx(); $("geven").checked = true; $("gclean").checked = true; fitAll();
    window.seen = []; const g = genStrip; genStrip = (j) => { g(j); if (j.steps) window.seen.push({ share: j.share, left: j.left, on: (j.steps.find(s => s.state === "now") || {}).key, n: j.steps.length }); }; });
  const go = async () => { await get(() => { window.seen = []; generateMesh(); }); await until(() => S.build.running && window.seen.some(q => q.on)); };
  await go();
  h.ok(await get(() => document.body.dataset.dock === "side" && $("strip").classList.contains("open") && $("strip").querySelectorAll(".ssteps li").length === 7), 'above the side panel, with the seven steps');
  let s = await box('#strip'), r = await box('#right'); h.ok(Math.abs(s.b - r.t) < 2 && Math.abs(s.l - r.l) < 3, 'the side panel starts below it');
  // dragged off: it floats, and the places to dock show; let go below the map it docks there, and the map keeps its place
  const grab = async () => { const q = await box('#strip .stxt'); await page.mouse.move(q.l + 20, (q.t + q.b) / 2); await page.mouse.down(); return [q.l + 20, (q.t + q.b) / 2]; };
  const where = () => get(() => toScreen(...llToMerc(-60, 35.03)));
  const before = await where(), full = (await box('#map')).h; let [x, y] = await grab(); await page.mouse.move(x - 200, y + 100, { steps: 4 });
  h.ok(await get(() => document.body.classList.contains("docking") && document.body.dataset.dock === "float" && [...document.querySelectorAll(".dockzone")].every(z => getComputedStyle(z).display === "flex")), 'dragged: it floats and the two places to dock show'); await shot('drag');
  const m = await box('#map'); await page.mouse.move((m.l + m.r) / 2, m.b - 30, { steps: 5 }); h.ok(await get(() => document.querySelector('.dockzone[data-dock="map"]').classList.contains("on")), 'the place under it lights up'); await page.mouse.up(); await page.waitForTimeout(250);
  s = await box('#strip'); let q = await box('#map'); const now = await where();
  h.ok(Math.abs(q.b - s.t) < 2 && q.h < full - 40 && Math.abs(now[0] - before[0]) < 1.5 && Math.abs(now[1] - before[1]) < 1.5 && await get(() => Math.abs(S.H - $("map").clientHeight) < 1), 'docked below the map, which ends above it and shows the same place'); await shot('map');
  // the run: every step in order, a share that never goes back, the quality
  await until(() => S.meta.has_mesh && !S.build.running && $("b-next").open); await h.idle();
  const seen = await get(() => window.seen), keys = [...new Set(seen.map(v => v.on).filter(Boolean))];
  h.ok(['rows', 'forces', 'triangles', 'even', 'worst', 'clean', 'save'].filter(k => keys.includes(k)).join() === keys.join() && keys.length >= 4 && seen.every((v, i) => !i || v.share >= seen[i - 1].share) && seen.some(v => v.left > 0), 'steps seen: ' + keys.join(', '));
  h.ok(await get(() => { const t = $("strip").textContent; return $("strip").className.includes("done") && /Mesh generated/.test(t) && t.includes(S.meta.nodes.toLocaleString()) && /Quality after iteration/.test(t) && [...$("strip").querySelectorAll(".ssteps li")].every(l => l.className === "done" && /\d s$/.test(l.textContent)); }), 'at the end: what each step took, and the finished mesh'); await shot('done');
  await page.click('#strip .shut'); await page.waitForTimeout(200); h.ok(Math.abs((await box('#map')).h - full) < 1.5 && await get(() => getComputedStyle($("strip")).display === "none"), 'closed, the map has all its room again');
  // the same place next time, also after the page is opened anew; then floating, and kept on the screen
  await go(); h.ok(await get(() => document.body.dataset.dock === "map"), 'the next run shows there');
  await page.click('#strip .splace'); await page.keyboard.press('ArrowDown'); await page.keyboard.press('ArrowDown'); await page.keyboard.press('Enter'); h.ok(await get(() => document.body.dataset.dock === "float" && $("stripmenu").style.display === "none"), 'floating from its menu, by keyboard');
  [x, y] = await grab(); await page.mouse.move(m.l + 120, 300, { steps: 5 }); await page.mouse.up(); s = await box('#strip'); h.ok(s.l < m.l + 120 && s.r > m.l + 120 && s.t < 300 && s.b > 300, 'put anywhere'); await shot('float');
  const f = await box('#strip'); await grab(); await page.mouse.move(700, 500, { steps: 4 }); await page.keyboard.press('Escape'); await page.mouse.up(); s = await box('#strip'); h.ok(Math.abs(s.l - f.l) < 2 && Math.abs(s.t - f.t) < 2 && await get(() => S.build.running ? !S.build.stopping : true), 'Esc while dragging puts it back, and does not stop the run');
  const tall = s.h; await page.click('#strip .sdet'); h.ok((await box('#strip')).h < tall - 40, 'the details fold away');
  const kept = await get(() => localStorage.getItem("progressBox")); h.ok(/"dock":"float"/.test(kept) && /"open":false/.test(kept), 'remembered: ' + kept);
  await page.setViewportSize({ width: 700, height: 500 }); await page.waitForTimeout(200); s = await box('#strip'); h.ok(s.l >= 0 && s.r <= 701 && s.b <= 501, 'a smaller window keeps it in view'); await page.setViewportSize({ width: 1500, height: 900 });
  const t = await box('#strip .stxt'); if (await get(() => document.body.classList.contains("striped"))) { await page.mouse.dblclick(t.l + 20, (t.t + t.b) / 2); h.ok(await get(() => document.body.dataset.dock === "side"), 'a double-click puts it back above the side panel'); }
  await until(() => !S.build.running); await h.idle(); await get(() => strip(null));
  // another action: no steps known, and it says so by its bar
  await get(() => strip({ text: "Reading", sub: "0:03 elapsed", frac: null })); h.ok(await get(() => $("strip").querySelector(".sbar .unknown") && !$("strip").classList.contains("open") && $("strip").querySelector(".sdet").style.display === "none" && $("strip").querySelector(".spct").textContent === ""), 'an action of unknown length'); await get(() => strip(null));
};
