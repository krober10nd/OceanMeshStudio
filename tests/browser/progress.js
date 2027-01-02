// Adding a slow raster shows the progress box (stage, bar, elapsed time); Stop ends it and adds nothing.
module.exports = async (page, h) => {
  const path = process.env.SLOW_TIF;
  await page.evaluate((p) => { window.__add = addLayerPath(p); }, path);
  await page.waitForFunction(() => $("busyprog").style.display === "block" && /elapsed/.test($("busytime").textContent), null, { timeout: 30000 });
  await page.waitForFunction(() => parseFloat($("busybar").style.width) > 0 && /blocks/.test($("busytxt").textContent), null, { timeout: 30000 });
  const t = await page.evaluate(() => ({ stage: $("busytxt").textContent, time: $("busytime").textContent, w: $("busybar").style.width }));
  h.ok(/Reading slow\.tif: \d[\d,]* blocks/.test(t.stage), 'stage names the file and its blocks: ' + t.stage);
  h.ok(/^\d+:\d\d elapsed/.test(t.time), 'elapsed time shown: ' + t.time);
  await page.evaluate(() => window.__add);
  await h.idle();
  const n1 = await page.evaluate(() => S.layerGL.size);
  h.ok(n1 === 1, 'layer added');
  h.ok(await page.evaluate(() => $("busyprog").style.display === "none"), 'progress box hidden when done');
  // Stop part-way: nothing is added
  await page.evaluate((p) => { window.__add2 = addLayerPath(p); }, path);
  await page.waitForFunction(() => $("busyprog").style.display === "block" && parseFloat($("busybar").style.width) > 0, null, { timeout: 30000 });
  await page.click(await page.evaluate(() => document.body.classList.contains('striped')) ? '#strip .now' : '#busystop');
  await page.evaluate(() => window.__add2);
  await h.idle();
  h.ok(await page.evaluate(() => S.layerGL.size) === 1, 'stopped: no second layer');
  h.ok(/Stopped/.test(await page.$eval('#toast', e => e.textContent)), 'stop reported');
};
