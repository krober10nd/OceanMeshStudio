// Labelled boundaries: the list, a row's cross, clicking one on the map, Delete all, Undo, and the river's colour.
module.exports = async (page, h) => {
  await page.evaluate(async () => { setStage(2); await loadBcLayers(); openSection('i-bc'); });
  await page.waitForFunction(() => S.bcRows && document.querySelectorAll('#bclist .br').length === 7, null, { timeout: 10000 });
  h.ok(await page.evaluate(() => [...S.layerGL.values()].some(L => L.info.name === 'river boundaries' && L.colour === '#2f6fd6')), 'the river has its own blue layer');
  const n = () => page.evaluate(() => document.querySelectorAll('#bclist .br').length);
  await page.click('#bclist .br');
  await page.waitForFunction(() => S.bcSel && document.querySelector('#bclist .br.on'), null, { timeout: 5000 });
  h.ok(true, 'a row is highlighted');
  await page.evaluate(() => document.querySelector('#bclist .br.on button').click());
  await page.waitForFunction(() => document.querySelectorAll('#bclist .br').length === 6, null, { timeout: 10000 });
  h.ok(true, 'its cross deletes it');
  await page.evaluate(() => $('undo').click()); await h.idle();
  await page.waitForFunction(() => document.querySelectorAll('#bclist .br').length === 7, null, { timeout: 10000 });
  h.ok(true, 'Undo brings it back');
  // on the map: the middle of the river
  await page.evaluate(() => fitAll()); await page.click('#bcdelpick');
  const p = await page.evaluate(async () => { const r = S.bcRows.rows.find(x => x.type === 'river'); const l = (await post('/api/bc/list', { index: r.index, version: S.bcRows.version })).lines[0]; const m = l[2]; return toScreen(m[0], m[1]); });
  const [x, y] = await h.mapXY(p[0], p[1]);
  await page.mouse.move(x, y); await page.waitForFunction(() => S.bcDel && S.bcDel.hover && S.bcDel.hover.type === 'river', null, { timeout: 5000 });
  await page.mouse.click(x, y);
  await page.waitForFunction(() => S.bcRows && !S.bcRows.counts.river, null, { timeout: 10000 });
  h.ok(await n() === 6, 'a click on the map deletes the river');
  await page.keyboard.press('Escape'); h.ok(await page.evaluate(() => !S.bcDel), 'Esc stops the tool');
  await page.evaluate(() => { window.confirm = () => true; $('bcdelall').click(); });
  await page.waitForFunction(() => $('bclist').textContent === 'None.' && ![...S.layerGL.values()].some(L => L.role === 'bc'), null, { timeout: 10000 });
  await page.evaluate(() => $('undo').click()); await h.idle();
  await page.waitForFunction(() => document.querySelectorAll('#bclist .br').length === 6 && [...S.layerGL.values()].some(L => L.role === 'bc'), null, { timeout: 10000 });
  h.ok(true, 'Delete all empties the list and the map; Undo restores both');
};
