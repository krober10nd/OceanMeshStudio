// The Patch tool in Edit by hand: draw a box over a hole, preview (new elements by quality), Accept, Undo; a
// remesh of poor elements; Discard.
module.exports = async (page, h) => {
  const box = JSON.parse(process.env.BOX);
  await page.evaluate(() => { setStage(2); openSection("i-hand"); });
  await page.click('#patchmode');
  h.ok(await page.evaluate(() => S.patchMode && $('opt-patch').style.display === 'block'), 'Patch tool shown');
  await page.check('input[name="pmode"][value="fill"]');
  await page.selectOption('#psize', 'neighbours');
  const n0 = await page.evaluate(() => S.meta.elements);
  // draw the box by dragging on the map
  await page.click('#pbox');
  const pts = await page.evaluate((b) => { fitTo([b[0][0] - (b[2][0] - b[0][0]), b[0][1] - (b[2][1] - b[0][1]), b[2][0] + (b[2][0] - b[0][0]), b[2][1] + (b[2][1] - b[0][1])]);
    const r = $('map').getBoundingClientRect(); return [b[0], b[2]].map(m => { const s = toScreen(m[0], m[1]); return [r.left + s[0], r.top + s[1]]; }); }, box);
  await page.mouse.move(pts[0][0], pts[0][1]); await page.mouse.down(); await page.mouse.move(pts[1][0], pts[1][1], { steps: 6 }); await page.mouse.up();
  await page.waitForFunction(() => S.patchPrev && S.patchPrev.added > 0, null, { timeout: 60000 });
  const pv = await page.evaluate(() => ({ added: S.patchPrev.added, q: Math.min(...S.patchPrev.q), info: $('pinfo').innerText }));
  h.ok(pv.added > 10 && pv.q > 0.3 && /new elements/.test(pv.info), `preview: ${pv.added} new elements, smallest quality ${pv.q.toFixed(2)}`);
  if (process.env.PATCH_SHOT) await page.screenshot({ path: process.env.PATCH_SHOT });
  h.ok(await page.evaluate((n) => S.meta.elements === n, n0), 'the mesh is unchanged until Accept');
  await page.click('#pok');
  await page.waitForFunction((n) => S.meta.elements > n, n0, { timeout: 60000 });
  const n1 = await page.evaluate(() => S.meta.elements);
  h.ok(n1 === n0 + pv.added, `accepted: ${n0} -> ${n1} elements`);
  await page.click('#undo');
  await page.waitForFunction((n) => S.meta.elements === n, n0, { timeout: 30000 });
  h.ok(true, 'one Undo removes the patch');
  // remesh with a typed size, then discard
  await page.check('input[name="pmode"][value="remesh"]');
  await page.selectOption('#psize', 'typed');
  h.ok(await page.evaluate(() => $('ph').style.display !== 'none'), 'typed size field shown');
  await page.evaluate(async (o) => { S.patchArea = o; $('ph').value = ''; await patchPreview(false); }, JSON.parse(process.env.OUTER));
  await page.waitForFunction(() => S.patchPrev && S.patchPrev.n_removed > 0, null, { timeout: 60000 });
  h.ok(await page.evaluate(() => /replaced/.test($('pinfo').innerText)), 'remesh preview lists the replaced elements');
  await page.click('#pno');
  h.ok(await page.evaluate((n) => !S.patchPrev && S.meta.elements === n && $('pok').disabled, n0), 'Discard leaves the mesh as it was');
  h.ok(await page.evaluate(() => { const was = $('pno').disabled; $('pno').disabled = false; busy(true); busy(true); busy(false); const a = $('pno').disabled; $('pno').disabled = false; busy(false); const b = $('pno').disabled; $('pno').disabled = was; return !a && !b; }), 'buttons come back when two jobs overlap');
};
