// Part C: the land-cover lookup table on view and editable; attribute default; inspect mode (X).
module.exports = async (page, h) => {
  await page.evaluate(() => { setStage(2); openSection('i-f13'); });
  await page.waitForFunction(() => S.f13 && S.f13.length);
  await page.selectOption('#f13name', 'mannings_n_at_sea_floor');
  await page.selectOption('#f13mode', 'landcover');
  await page.waitForFunction(() => S.lc && S.lc.rows.length > 10);
  const forest = await page.$eval('#lctab', t => { const tr = [...t.rows].find(r => r.cells[0].textContent === '41'); return [tr.cells[1].textContent, tr.cells[2].querySelector('input').value]; });
  h.ok(forest[0] === 'Deciduous forest' && +forest[1] === 0.1, 'NLCD mapping shown: 41 ' + forest.join(' '));
  const def = await page.$eval('#lctab', t => t.rows[1].cells[2].querySelector('input').value);
  h.ok(+def === 0.02, 'default row shown: ' + def);
  await page.evaluate(() => { const tr = [...$('lctab').rows].find(r => r.cells[0].textContent === '90'); const i = tr.cells[2].querySelector('input'); i.value = '0.12'; i.dispatchEvent(new Event('change')); });
  h.ok(await page.$eval('#lctabstate', e => /edited/.test(e.textContent)), 'edited table is marked');
  h.ok(await page.evaluate(() => S.lc.rows.find(r => r.class === 90).mannings === 0.12), 'edit kept');
  await page.click('#lctabreset');
  h.ok(await page.evaluate(() => S.lc.rows.find(r => r.class === 90).mannings === 0.1 && !S.lc.edited), 'reset restores the table');
  await page.selectOption('#f13tab', 'ccap'); await page.waitForFunction(() => S.lc && S.lc.key === 'ccap');
  h.ok(true, 'C-CAP table loads: ' + await page.$eval('#lctabstate', e => e.textContent));
  // attribute default
  await page.fill('#f13def', '0.025'); await page.click('#f13defset');
  await page.waitForFunction(() => S.f13.find(a => a.name === 'mannings_n_at_sea_floor').default[0] === 0.025);
  h.ok(true, 'attribute default set to 0.025');
  await page.click('#f13defreset');
  await page.waitForFunction(() => S.f13.find(a => a.name === 'mannings_n_at_sea_floor').default[0] === 0.02);
  h.ok(true, 'attribute default reset');
  // inspect mode on topobathymetry
  await page.click('#fillz'); await page.waitForFunction(() => S.field === 'elevation');
  await page.keyboard.press('x');
  h.ok(await page.evaluate(() => S.inspect), 'X turns inspect on');
  const c = await page.evaluate(() => [S.W / 2, S.H / 2]); const [x, y] = await h.mapXY(c[0], c[1]);
  await page.mouse.move(x - 5, y - 5); await page.mouse.move(x, y, { steps: 3 });
  await page.waitForFunction(() => S.inspectHit && $('tip').style.display === 'block', null, { timeout: 5000 });
  const tip = await page.$eval('#tip', e => e.innerText);
  h.ok(/Elevation/.test(tip) && /nearest node/.test(tip), 'read-out: ' + tip.replace(/\n/g, ' | '));
  await page.mouse.click(x, y); await page.waitForFunction(() => $('info').style.display === 'block');
  h.ok(/Inspect: element/.test(await page.$eval('#info', e => e.innerText)), 'click pins the read-out');
  await page.click('#fillq'); await page.waitForTimeout(100);
  await page.mouse.move(x + 3, y + 3, { steps: 2 }); await page.waitForTimeout(400);
  const tq = await page.$eval('#tip', e => e.innerText);
  h.ok(/quality/i.test(tq) && /element/.test(tq), 'element quantity: ' + tq.replace(/\n/g, ' | '));
  await page.keyboard.press('Escape'); await page.keyboard.press('Escape');
  h.ok(await page.evaluate(() => !S.inspect && $('info').style.display === 'none'), 'Esc closes the box, then leaves inspect');
};
