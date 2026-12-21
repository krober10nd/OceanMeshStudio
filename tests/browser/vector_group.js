// Edit points: a box selects points on two lines, dragging one moves them all; arrows, Undo, Delete, Add points, extend.
module.exports = async (page, h) => {
  const id = await page.evaluate(() => { const [id, L] = [...S.layerGL].find(([, L]) => L.info.name === 'coast'); fitTo(L.info.merc_bbox); L.open = true; renderLayerList(); startVectorEdit(id); return id; });
  await page.waitForFunction(() => S.vedit && S.vedit.parts.length === 2 && document.querySelector('.vsel.on'), null, { timeout: 10000 });
  const pts = () => page.evaluate(() => S.vedit.parts.map(P => P.xy.slice()));
  const scr = async (k, i) => { const p = await page.evaluate(([k, i]) => { const x = S.vedit.parts[k].xy; return toScreen(x[2 * i], x[2 * i + 1]); }, [k, i]); return h.mapXY(p[0], p[1]); };
  const dragTo = async (a, b) => { await page.mouse.move(...a); await page.mouse.down(); await page.mouse.move((a[0] + b[0]) / 2, (a[1] + b[1]) / 2); await page.mouse.move(...b, { steps: 4 }); await page.mouse.up(); };
  const before = await pts(), view = await page.evaluate(() => [S.cx, S.cy]);
  const a = await scr(0, 8), b = await scr(1, 13), top = Math.min(a[1], b[1]) - 25, bot = Math.max(a[1], b[1]) + 25;
  await dragTo([a[0] - 6, top], [b[0] + 6, bot]);
  await page.waitForFunction(() => S.vedit.nsel === 12, null, { timeout: 5000 });
  h.ok(await page.evaluate(v => S.cx === v[0] && S.cy === v[1], view), 'a drag on empty map selects 12 points on two lines and does not pan');
  const g = await scr(0, 10); await dragTo(g, [g[0] + 9, g[1] + 6]);
  await page.waitForFunction((x) => Math.abs(S.vedit.parts[0].xy[20] - x) > 1e-9 && !S.vdrag, before[0][20], { timeout: 5000 });
  let now = await pts(); const dx = now[0][20] - before[0][20], dy = now[0][21] - before[0][21];
  const same = (k, i, m) => Math.abs(now[k][2 * i] - before[k][2 * i] - (m ? dx : 0)) < 1e-10 && Math.abs(now[k][2 * i + 1] - before[k][2 * i + 1] - (m ? dy : 0)) < 1e-10;
  h.ok([0, 1].every(k => [...Array(21).keys()].every(i => same(k, i, i >= 8 && i <= 13))), 'dragging one moves all 12 by the same shift, the others stay');
  await page.keyboard.press('ArrowRight'); await page.keyboard.press('ArrowRight'); await page.waitForTimeout(900);
  h.ok(Math.abs((await pts())[0][20] - now[0][20] - 2 / await page.evaluate(() => scale())) < 1e-9, 'two arrow presses nudge by two pixels');
  await page.keyboard.press('Control+z'); await page.waitForTimeout(400); await page.keyboard.press('Control+z');
  await page.waitForFunction((x) => S.vedit.parts[0] && Math.abs(S.vedit.parts[0].xy[20] - x) < 1e-11, before[0][20], { timeout: 5000 });
  h.ok(true, 'two undos restore the points (the nudges were one step)');
  await dragTo([a[0] - 6, top], [b[0] + 6, bot]); await page.waitForFunction(() => S.vedit.nsel === 12);
  await page.keyboard.press('Delete'); await page.waitForFunction(() => S.vedit.parts[0].n === 15 && S.vedit.parts[1].n === 15, null, { timeout: 5000 });
  h.ok(true, 'Delete removes them and joins the neighbours');
  await page.keyboard.press('Control+z'); await page.waitForFunction(() => S.vedit.parts[0].n === 21, null, { timeout: 5000 });
  // holding Space pans
  await page.keyboard.down('Space'); await dragTo([a[0], top - 40], [a[0] + 30, top - 40]); await page.keyboard.up('Space');
  h.ok(await page.evaluate(v => S.cx !== v[0] && !S.vedit.nsel, view), 'Space and drag pans');
  await page.waitForTimeout(500);
  // add points: on a line, then beyond its end
  await page.click('.vadd'); let p = await scr(0, 4), q = await scr(0, 5);
  await page.mouse.click((p[0] + q[0]) / 2, (p[1] + q[1]) / 2); await page.waitForFunction(() => S.vedit.parts[0].n === 22, null, { timeout: 5000 });
  h.ok(true, 'one click on a line adds a point');
  p = await scr(0, 0); await page.mouse.click(...p); await page.waitForFunction(() => S.vedit.first && S.vedit.first.end === 'first');
  await page.mouse.click(p[0] - 12, p[1] + 12); await page.waitForFunction(() => S.vedit.parts[0].n === 23, null, { timeout: 5000 });
  await page.mouse.click(p[0] - 12, p[1] + 30); await page.waitForFunction(() => S.vedit.parts[0].n === 24, null, { timeout: 5000 });
  h.ok(true, 'clicks beyond the end extend the line');
  for (let i = 0; i < 3; i++) await page.keyboard.press('Escape');
  h.ok(await page.evaluate(() => !S.vedit), 'Esc ends the extension, the tool, then editing');
};
