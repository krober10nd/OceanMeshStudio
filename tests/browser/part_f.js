// Part F: nest meshes: plan, blend zone and lock line drawn and adjusted (card and drag), preview, merge all, undo.
module.exports = async (page, h) => {
  await page.evaluate(() => { setStage(2); openSection('i-nest'); });
  const n0 = await page.evaluate(() => S.meta.nodes);
  await page.evaluate(async (p) => { await addNestMesh(p); }, process.env.NEST1);
  await page.evaluate(async (p) => { await addNestMesh(p); }, process.env.NEST2);
  h.ok(await page.evaluate(() => S.nestPlan.length === 2 && $('nestplan').querySelectorAll('.npcard').length === 2), 'two nests in the plan');
  await page.waitForFunction(() => S.nestZone && S.nestZone.zone.length && S.nestZone.lock.length, null, { timeout: 30000 });
  h.ok(true, 'zone and lock line for the active nest: ' + await page.$eval('.npcard.on .npzinfo', e => e.textContent));
  // the first nest: wider zone from its card removes more parent elements
  await page.evaluate(() => { const c = document.querySelectorAll('.npcard')[0]; c.querySelector('.npon').click(); });
  await page.waitForFunction(() => S.nestZone && S.nestZone.step === S.nestPlan[0].step);
  const r3 = await page.evaluate(() => S.nestZone.removed);
  await page.evaluate(() => { const i = document.querySelector('.npcard.on .npg'); i.value = '6'; i.dispatchEvent(new Event('change')); });
  await page.waitForFunction((r) => S.nestZone.removed > r, r3, { timeout: 20000 });
  h.ok(true, `zone 3 -> 6 parent elements: ${r3} -> ${await page.evaluate(() => S.nestZone.removed)} removed`);
  // lock distance from the card moves the dashed line
  const lock0 = await page.evaluate(() => S.nestZone.lock_m);
  await page.evaluate(() => { const i = document.querySelector('.npcard.on .npl'); i.value = '4'; i.dispatchEvent(new Event('change')); });
  await page.waitForFunction((l) => Math.abs(S.nestZone.lock_m - 2 * l) < 1, lock0, { timeout: 20000 });
  h.ok(true, `lock 2 -> 4 x the nest's largest edge: ${Math.round(lock0)} -> ${Math.round(await page.evaluate(() => S.nestZone.lock_m))} m`);
  // drag the zone's outer edge on the map
  await page.evaluate(() => { const b = S.nestZone.zone.flat(); const xs = b.map(p => p[0]), ys = b.map(p => p[1]); fitTo([Math.min(...xs), Math.min(...ys), Math.max(...xs), Math.max(...ys)]); });
  await page.waitForTimeout(300);
  const handle = await page.evaluate(() => { const l = S.nestZone.zone[0]; let best = null;
    for (const p of l) { const s = toScreen(p[0], p[1]); if (s[0] > 20 && s[1] > 20 && s[0] < S.W - 20 && s[1] < S.H - 20 && nestHit(s[0], s[1])) { best = s; break; } } return best; });
  h.ok(!!handle, 'a point on the zone edge can be grabbed');
  const [hx, hy] = await h.mapXY(handle[0], handle[1]);
  const w0 = await page.evaluate(() => S.nestZone.removed);
  await page.mouse.move(hx, hy); await page.mouse.down(); await page.mouse.move(hx + 40, hy + 25, { steps: 6 }); await page.mouse.up();
  const s = await page.evaluate(() => S.nestPlan[0].settings);
  h.ok(s.width_unit === 'metres' && s.width_m > 0, 'dragging sets the zone width in metres: ' + s.width_m);
  h.ok(await page.$eval('.npcard.on .npgu', e => e.value) === 'metres', 'the card follows the drag');
  await page.waitForFunction((w) => S.nestZone && S.nestZone.removed !== w, w0, { timeout: 20000 }).catch(() => {});
  // reset, preview
  await page.evaluate(() => document.querySelector('.npcard.on .npreset').click());
  await page.evaluate(() => document.querySelector('.npcard.on .nppreview').click());
  await page.waitForFunction(() => S.nestPreview && S.nestPreview.triangles && S.nestPreview.triangles.length > 0, null, { timeout: 60000 });
  h.ok(/quality in the zone/.test(await page.$eval('.npcard.on .nppv', e => e.textContent)), 'preview report: ' + (await page.$eval('.npcard.on .nppv', e => e.textContent)).slice(0, 140));
  await page.evaluate(() => { const i = document.querySelector('.npcard.on .npsm'); i.value = '2'; i.dispatchEvent(new Event('change')); });
  h.ok(/settings changed/.test(await page.$eval('.npcard.on .nppv', e => e.textContent)), 'a change marks the preview stale');
  // merge all, then undo
  await page.evaluate(() => $('npmerge').click()); await h.idle();
  await page.waitForFunction((n) => S.meta.nodes !== n, n0, { timeout: 60000 });
  h.ok(/2\. /.test(await page.$eval('#npreport', e => e.textContent)), 'merged both, report per step');
  await page.evaluate(() => $('undo').click()); await page.waitForFunction((n) => S.meta.nodes === n, n0, { timeout: 30000 });
  h.ok(true, 'one undo returns the parent');
};
