// Part K: a mesh in a coordinate system of its own is shown in that system: its north is up and its distances are true on the map.
module.exports = async (page, h) => {
  let r = await page.evaluate(async () => { await syncProj(true); const g = await (await fetch("/api/map_plane")).json();
    return { key: PROJ && PROJ.key, auto: $("mapproj").selectedOptions[0].textContent, note: $("projnote").textContent, label: g.label }; });
  h.ok(r.key && r.key.startsWith("mesh:") && r.auto.includes(r.label) && r.note === r.label, 'shown in the system of the mesh: ' + r.label);
  const at = (p) => page.evaluate((p) => p.map(m => toScreen(...m)), p);
  const pts = JSON.parse(process.env.PTS);                     // a square kilometre grid of the system, in map coordinates
  await page.evaluate((p) => fitTo([Math.min(...p.map(q => q[0])), Math.min(...p.map(q => q[1])), Math.max(...p.map(q => q[0])), Math.max(...p.map(q => q[1]))]), pts);
  let s = await at(pts);                                       // rows of 3: south to north, west to east
  const k = (s[2][0] - s[0][0]) / 2; let off = 0;
  for (let j = 0; j < 3; j++) for (let i = 0; i < 3; i++) off = Math.max(off, Math.abs(s[3 * j + i][0] - s[0][0] - i * k), Math.abs(s[3 * j + i][1] - s[0][1] + j * k));
  h.ok(k > 50 && off < 0.05, `its grid is square on the map to ${off.toFixed(3)} px`);
  await page.selectOption('#mapproj', 'web'); await page.waitForFunction(() => !PROJ); await page.waitForTimeout(300);
  await page.evaluate((p) => fitTo([Math.min(...p.map(q => q[0])), Math.min(...p.map(q => q[1])), Math.max(...p.map(q => q[0])), Math.max(...p.map(q => q[1]))]), pts);
  s = await at(pts); h.ok(Math.abs(s[2][1] - s[0][1]) > 1, 'on the web map the same grid is turned');
  await page.selectOption('#mapproj', 'auto'); await page.waitForFunction(() => PROJ && PROJ.key.startsWith("mesh:")); await page.evaluate(() => fitAll()); await page.waitForTimeout(500);
  if (process.env.SHOTS) await page.screenshot({ path: process.env.SHOTS + '/own.png' });
  // a click finds the element under it, far zoomed in as well
  r = await page.evaluate(async () => { const c = S.meta.chunks[0], m = [(c.box[0] + c.box[2]) / 2, (c.box[1] + c.box[3]) / 2]; S.cx = m[0]; S.cy = m[1]; S.zoom = 22; const q = toMerc(S.W / 2 + 100, S.H / 2 - 50), t = toScreen(...q); return [t[0] - S.W / 2, t[1] - S.H / 2]; });
  h.ok(Math.hypot(r[0] - 100, r[1] + 50) < 0.01, 'exact when zoomed far in');
};
