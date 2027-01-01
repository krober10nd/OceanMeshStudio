// How many processor cores are used: from the File menu and from the Generate step; compared on this computer; kept.
module.exports = async (page, h) => {
  const shot = async (n) => { if (process.env.SHOTS) await page.screenshot({ path: `${process.env.SHOTS}/cores_${n}.png` }); };
  await page.click('#tbsettings'); await page.click('#pjcores'); await page.waitForFunction(() => $("coredlg").style.display === "block");
  let r = await page.evaluate(() => ({ n: +$("corenum").value, of: $("coreof").textContent }));
  h.ok(r.n >= 1 && /of \d+ on this computer/.test(r.of), 'the dialog shows how many are used ' + JSON.stringify(r));
  await page.click('#corecmp'); await page.waitForFunction(() => $("coreres").querySelectorAll("tr").length > 1, null, { timeout: 120000 }); await h.idle(); await shot('compared');
  r = await page.evaluate(() => ({ rows: $("coreres").querySelectorAll("tr").length, no: /NO/.test($("coreres").textContent), says: /enough for this mesh/.test($("coreres").textContent) }));
  h.ok(r.rows >= 2 && !r.no && r.says, 'compared: the same mesh each time, and how many are enough');
  h.ok(await page.evaluate(() => $("corebig").style.display === "none" || /the larger test shows/.test($("coreres").textContent)), 'the larger test is offered only where it suits');
  await page.click('#corelarge'); await page.waitForFunction(() => $("busy").style.display === "none" && !/the larger test shows/.test($("coreres").textContent) && $("coreres").querySelectorAll("tr").length > 1, null, { timeout: 120000 }); await shot('larger');
  h.ok(await page.evaluate(() => /about 800,000 nodes, for 8 cores and 32 GB of memory; takes about \d+ minutes?/.test($("corebigsay").textContent)), 'it says how large and how long');
  await page.fill('#corenum', '1'); await page.click('#coreok'); await page.waitForFunction(() => $("coredlg").style.display === "none");
  r = await page.evaluate(async () => (await post("/api/cores", {}))); h.ok(r.cores === 1 && !r.all, 'one core from now on');
  await page.evaluate(() => { setStage(1); openSection("b-gen"); return genTime(true); });
  h.ok(await page.evaluate(() => /Uses 1 processor core\./.test($("gtime").textContent)), 'the Generate step says so');
  await page.click('#gcores'); await page.waitForFunction(() => $("coredlg").style.display === "block"); await page.click('#coreall'); await page.click('#coreok'); await page.waitForFunction(() => $("coredlg").style.display === "none");
  r = await page.evaluate(async () => (await post("/api/cores", {}))); h.ok(r.all && r.cores === r.available, 'all of them again');
};
