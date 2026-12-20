// Editing an imported shoreline: Delete a section (two clicks), Delete in an area (a box), Ctrl+Z, Save next to the
// original (the row then names the saved file and is no longer marked edited).
module.exports = async (page, h) => {
  const id = await page.evaluate(async (p) => (await addLayerPath(p, null, 'shoreline')).id, process.env.COAST);
  await h.idle();
  await page.evaluate((id) => { const L = S.layerGL.get(id); fitTo(L.info.merc_bbox); L.open = true; renderLayerList(); startVectorEdit(id); }, id);
  await page.waitForFunction(() => S.vedit && S.vedit.parts.length > 0, null, { timeout: 10000 });
  const row = `.lyr[data-id="${id}"]`;
  h.ok(await page.evaluate((id) => !!document.querySelector('.vrange') && document.querySelector('.vsavego').disabled, id), 'tools shown while editing; Save disabled before any edit');
  const scr = (P, k) => page.evaluate(([P, k]) => { const r = $('map').getBoundingClientRect(), s = toScreen(P.xy[2 * k], P.xy[2 * k + 1]); return [r.left + s[0], r.top + s[1]]; }, [P, k]);
  const part = await page.evaluate(() => JSON.parse(JSON.stringify(S.vedit.parts[0])));
  const n0 = part.xy.length / 2;
  // Delete a section: points 5 and 15
  await page.click('.vrange');
  let [x, y] = await scr(part, 5); await page.mouse.click(x, y);
  h.ok(await page.evaluate(() => !!S.vedit.first), 'first point picked');
  [x, y] = await scr(part, 15); await page.mouse.click(x, y);
  await page.waitForFunction((id) => S.layerGL.get(id).info.parts === 2, id, { timeout: 10000 });
  h.ok(await page.evaluate((id) => S.layerGL.get(id).info.vertices, id) === n0 - 9, 'nine points deleted and the line split in two');
  await page.waitForFunction(() => !document.querySelector('.vsavego').disabled, null, { timeout: 10000 });
  h.ok(await page.evaluate(() => [...document.querySelectorAll('.lmore')].some(e => /Edited, not saved/.test(e.innerText))), 'Save enabled; the row says edited, not saved');
  // Ctrl+Z
  await page.keyboard.press('Control+z');
  await page.waitForFunction((id) => S.layerGL.get(id).info.parts === 1, id, { timeout: 10000 });
  h.ok(true, 'Ctrl+Z joins it again');
  // Delete in an area: a box over points 30..40
  await page.click('.vbox');
  const [ax, ay] = await scr(part, 30), [bx, by] = await scr(part, 40);
  await page.mouse.move(Math.min(ax, bx) - 4, Math.min(ay, by) - 20); await page.mouse.down();
  await page.mouse.move(Math.max(ax, bx) + 4, Math.max(ay, by) + 20, { steps: 5 }); await page.mouse.up();
  await page.waitForFunction(([id, n]) => S.layerGL.get(id).info.vertices < n, [id, n0], { timeout: 10000 });
  const v = await page.evaluate((id) => S.layerGL.get(id).info.vertices, id);
  h.ok(v <= n0 - 11 && v >= n0 - 13, `the box deleted the points in it (${n0 - v})`);
  // Save next to the original
  await page.evaluate(() => setVTool(null));
  await page.click('.vsavego');
  await page.waitForFunction((id) => /_edited\.geojson$/.test(S.layerGL.get(id).info.path || ''), id, { timeout: 10000 });
  h.ok(await page.evaluate((id) => !S.layerGL.get(id).info.edited && !/\(edited\)/.test(S.layerGL.get(id).info.name), id), 'saved: the layer reads from coast_edited.geojson and is no longer marked edited');
};
