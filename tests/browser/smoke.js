// Every new panel opens without page errors on an empty viewer; keys do nothing harmful without a mesh.
module.exports = async (page, h) => {
  h.ok(/^\d+\.\d+\.\d+ · /.test(await page.$eval('#buildtxt', e => e.textContent)), 'version shown with no mesh');
  for (const k of ['x', 'l', 'w', 'e']) await page.keyboard.press(k);
  await page.keyboard.down('Space'); await page.keyboard.up('Space');
  await page.evaluate(() => { setStage(2); for (const id of ['i-f13', 'i-f15', 'i-nest', 'i-bathy', 'i-ops']) openSection(id); toggleDemWin(true); toggleDemWin(false); });
  for (const v of ['12', '20', '8', '0']) await page.evaluate((v) => { $('f15nws').value = v; $('f15nws').dispatchEvent(new Event('change')); }, v);
  await page.evaluate(() => { $('npadd').click(); renderNestPlan(); renderDemWin(); }); await page.waitForTimeout(300);
  h.ok(true, 'panels open with no mesh');
};
