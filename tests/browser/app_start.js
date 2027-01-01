// Started as an app with a file: the page opens it, and is counted for as long as it is open.
module.exports = async (page, h) => {
  const url = page.url().split('?')[0];
  h.ok(await page.evaluate(() => S.meta.app && !!S.here), 'it knows that it is an app');
  for (const f of [process.env.PROJ, process.env.MESH]) {
    const q = await page.context().browser().newPage(); q.on('dialog', d => d.accept()); await q.goto(url + '?open=' + encodeURIComponent(f));
    await q.waitForFunction(() => window.__ready === true && S.meta.has_mesh && $("busy").style.display === "none", null, { timeout: 60000 });
    h.ok(await q.evaluate(() => location.search === ""), 'opened: ' + f.split('/').pop()); h.ok(await q.evaluate((m) => m ? /a mesh & more/.test(S.meta.path) : S.nests.length === 1, f.endsWith('.14')), 'what was asked for'); await q.close();
  }
};
