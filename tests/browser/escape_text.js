// Text that comes from files (a layer's name, path and coordinate-system label) is shown as text, never run as HTML.
module.exports = async (page, h) => {
  const id = await page.evaluate(async (p) => (await addLayerPath(p, null, 'shoreline')).id, process.env.LAYER);
  await h.idle();
  await page.evaluate((id) => { const L = S.layerGL.get(id); L.open = true; renderLayerList(); }, id);
  await page.waitForTimeout(300);
  const r = await page.evaluate(() => ({ x1: window.__xss1, x2: window.__xss2, imgs: document.querySelectorAll('#layers-in img, .lyr img').length,
                                          text: document.body.innerText }));
  h.ok(r.x1 === undefined && r.x2 === undefined && r.imgs === 0, 'no markup from the file ran or was inserted ' + JSON.stringify([r.x1, r.x2, r.imgs]));
  h.ok(/onerror=window.__xss1=1/.test(r.text) && /onerror=window.__xss2=1/.test(r.text), 'the coordinate system label and the name are shown as text');
};
