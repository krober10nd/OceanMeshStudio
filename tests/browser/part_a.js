// Part A: version under the logo, tab icons, element box closes, Space pans in a drawing tool, L toggles labels.
module.exports = async (page, h) => {
  const ver = await page.$eval('#buildtxt', e => e.textContent);
  h.ok(/^\d+\.\d+\.\d+ · /.test(ver), 'version and commit under the name: ' + ver);
  const icons = await page.$$eval('link[rel~="icon"], link[rel="apple-touch-icon"]', ls => ls.map(l => l.getAttribute('href')));
  h.ok(icons.includes('/favicon.ico') && icons.includes('/apple-touch-icon.png'), 'tab icons ' + icons.join(' '));
  const ico = await page.evaluate(async () => { const r = await fetch('/favicon.ico'); return [r.status, (await r.arrayBuffer()).byteLength]; });
  h.ok(ico[0] === 200 && ico[1] > 1000, 'favicon.ico served (' + ico[1] + ' bytes)');
  // element box: pick an element by clicking the mesh centre, then close it
  await page.evaluate(() => setStage(2));
  const c = await page.evaluate(() => [S.W / 2, S.H / 2]);
  const [x, y] = await h.mapXY(c[0], c[1]);
  await page.mouse.click(x, y); await page.waitForFunction(() => $("info").style.display === "block");
  h.ok(true, 'element box opens on a click');
  await page.click('#infomin');
  h.ok(await page.$eval('#info', e => e.classList.contains('min')), 'element box minimizes');
  await page.click('#infomin');
  await page.click('#infoclose'); await page.waitForTimeout(400);
  h.ok(await page.$eval('#info', e => e.style.display) === 'none', 'element box stays closed after close');
  h.ok(await page.evaluate(() => S.picked === null), 'selection cleared');
  await page.mouse.click(x, y); await page.waitForFunction(() => $("info").style.display === "block");
  await page.keyboard.press('Escape'); await page.waitForTimeout(200);
  h.ok(await page.$eval('#info', e => e.style.display) === 'none', 'Esc closes the element box');
  // Space pans while drawing a polygon; no point is added
  await page.evaluate(() => { setStage(1); openSection('b-nests'); $('nestpoly').click(); });
  await page.waitForFunction(() => S.drawing && S.drawing.kind === 'poly');
  const cx0 = await page.evaluate(() => S.cx);
  await page.keyboard.down('Space');
  await page.mouse.move(x, y); await page.mouse.down(); await page.mouse.move(x + 150, y + 40, { steps: 6 }); await page.mouse.up();
  await page.keyboard.up('Space');
  const after = await page.evaluate(() => [S.cx, S.drawing && S.drawing.pts.length, S.spacePan]);
  h.ok(after[0] !== cx0, 'map panned with Space held');
  h.ok(after[1] === 0, 'no polygon point added by the pan');
  h.ok(after[2] === false, 'Space released ends panning');
  await page.mouse.click(x, y);
  h.ok(await page.evaluate(() => S.drawing.pts.length) === 1, 'drawing continues after Space');
  await page.keyboard.press('Escape'); await page.keyboard.press('Escape');
  // L toggles the values inside elements
  const l0 = await page.$eval('#labels', e => e.value);
  await page.keyboard.press('l'); const l1 = await page.$eval('#labels', e => e.value);
  await page.keyboard.press('l'); const l2 = await page.$eval('#labels', e => e.value);
  h.ok(l0 === 'quality' && l1 === 'off' && l2 === 'quality', `L toggles labels ${l0} > ${l1} > ${l2}`);
  // Space in a text field types a space
  await page.evaluate(() => { openSection('b-gen'); });
  await page.focus('#gitmax'); await page.keyboard.press('Space');
  h.ok(await page.evaluate(() => !S.spacePan), 'Space in a field does not start panning');
};
