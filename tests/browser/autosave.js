// Autosave in the page: work of a viewer that ended is offered once and restored; the copy follows edits and goes when the work is saved.
module.exports = async (page, h) => {
  await page.evaluate(() => { window.confirm = () => true; });
  await page.waitForFunction(() => $("recdlg").style.display === "block", null, { timeout: 20000 });
  const text = await page.evaluate(() => $("reclist").textContent);
  h.ok(/before the crash/.test(text) && /1 nest/.test(text) && await page.locator('.recgo').count() === 2, 'the kept work is offered: ' + text.replace(/\s+/g, ' ').slice(0, 120));
  if (process.env.SHOTS) await page.screenshot({ path: process.env.SHOTS + '/restore.png' });
  await page.locator('.recno').nth(1).click(); await page.waitForFunction(() => document.querySelectorAll('.recgo').length === 1);
  h.ok(true, 'one is discarded');
  await page.click('.recgo'); await page.waitForFunction(() => S.meta.has_mesh && S.recovered && S.auto.at, null, { timeout: 60000 }); await h.idle();
  h.ok(await page.evaluate(() => S.meta.title === "before the crash" && S.nests.length === 1 && S.nests[0].h0 === 123 && S.stage === 2), 'the mesh and the nest are back');
  h.ok(await page.evaluate(() => $("unsaved").classList.contains("on") && !S.project), 'and marked as not saved');
  h.ok(await page.evaluate(async () => (await post("/api/recovery", {})).work.length === 0), 'the old copy has given way to a new one');
  // an edit, and the timer
  const at = await page.evaluate(() => S.auto.at);
  await page.evaluate(async () => { await post("/api/mesh/title", { title: "after" }); await refresh(null); autosaveTick(); });
  h.ok(await page.evaluate((at) => S.auto.at === at, at), 'not before the interval has passed');
  await page.evaluate(() => { S.auto.tried = -1e9; autosaveTick(); }); await page.waitForFunction((at) => S.auto.at > at, at, { timeout: 20000 });
  h.ok(await page.evaluate(() => /^last /.test($("autoat").textContent)), 'the menu says when: ' + await page.evaluate(() => $("autoat").textContent));
  await page.click('#tbsettings'); await page.waitForTimeout(300); if (process.env.SHOTS) await page.screenshot({ path: process.env.SHOTS + '/filemenu.png' });
  h.ok(await page.evaluate(() => $('setmenu').getBoundingClientRect().right <= innerWidth), 'the menu fits the window');
  await page.selectOption('#autoevery', '0'); await page.waitForFunction(() => !S.auto.at); h.ok(await page.evaluate(() => $("setmenu").classList.contains("open")), 'switched off in the menu, the copy goes');
  await page.selectOption('#autoevery', '1'); await page.evaluate(() => closeMenus());
  await page.evaluate(() => { S.auto.tried = -1e9; autosaveTick(); }); await page.waitForFunction(() => S.auto.at, null, { timeout: 20000 });
  await page.evaluate(async (p) => { const r = await saveProjectTo(p, true); if (!r.ok) throw new Error(r.message); }, process.env.PROJ);
  h.ok(await page.evaluate(() => !S.auto.at), 'saving the project removes it');
  await page.evaluate(async () => { await post("/api/mesh/title", { title: "again" }); await refresh(null); await autosave(); });
  h.ok(await page.evaluate(() => !!S.auto.at), 'more work, another copy');
  await page.evaluate(() => { S.savedVersion = S.meta.version; markUnsaved(); });      // no question about leaving the page
  await page.reload(); await page.waitForFunction(() => window.__ready === true, null, { timeout: 60000 }); await page.waitForTimeout(500);
  h.ok(await page.evaluate(() => $("recdlg").style.display !== "block" && S.auto.every === 1), 'reloading the page offers nothing and keeps the interval');
  await page.evaluate(() => { window.confirm = () => true; }); await page.click('#tbproject'); await page.click('#pjrecover'); await page.waitForTimeout(300);
  h.ok(await page.evaluate(() => /no unsaved work/.test($("toast").textContent)), 'nothing is left to restore');
};
