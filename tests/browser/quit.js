// File, Quit: says what is not saved, saves it if asked, and ends the program; the two menus hold everything.
module.exports = async (page, h) => {
  const get = (f, a) => page.evaluate(f, a), until = (f, a) => page.waitForFunction(f, a, { timeout: 60000 }), ask = async () => { await page.click('#tbproject'); await page.click('#pjquit'); await until(() => $("quitdlg").style.display === "block"); };
  const heads = (id) => get((i) => [...$(i).querySelectorAll(".mhead")].map(e => e.textContent).join(), id);
  h.ok(await heads("projmenu") === "Project,Mesh,Export" && await heads("setmenu") === "Settings,Examples,Help", 'two menus, in groups');
  for (const [b, m] of [["tbproject", "projmenu"], ["tbsettings", "setmenu"]]) { await page.click('#' + b); await page.waitForTimeout(250); if (process.env.SHOTS) await page.screenshot({ path: `${process.env.SHOTS}/menu_${m}.png` });
    h.ok(await get((m) => { const r = $(m).getBoundingClientRect(); return document.querySelectorAll(".menu.open").length === 1 && r.width > 200 && r.right <= innerWidth && r.bottom <= innerHeight; }, m), m + ' opens alone and fits the window'); }
  h.ok(await get(() => ["projmenu", "setmenu"].every(m => { const px = (q) => parseFloat(getComputedStyle($(m).querySelector(q)).fontSize); return px(".mhead") >= px("button"); })), 'the headings are not smaller than what they head');
  await page.click('#pjkeys'); h.ok(await get(() => $("keys").style.display === "block"), 'the shortcuts are there'); await page.keyboard.press('Escape');
  // an edited mesh, nothing else: the mesh is what is saved
  await get(async () => { await post("/api/mesh/title", { title: "bay" }); await refresh(null); markUnsaved(); }); await ask();
  const t = await get(() => $("quitsay").textContent); h.ok(/the mesh bay/.test(t) && !/nests/.test(t) && /asks where to save the mesh/.test(t), 'it says what is not saved: ' + t); if (process.env.SHOTS) await page.screenshot({ path: process.env.SHOTS + '/quit.png' });
  await page.keyboard.press('Escape'); h.ok(await get(async () => $("quitdlg").style.display === "none" && (await (await fetch("/api/meta")).json()).has_mesh), 'Escape: nothing happens');
  // with a nest it is the project; a dialog that is given up ends nothing
  await get(() => { S.nests.push(newNest("extent", "n")); renderNests(); }); await ask(); h.ok(await get(() => /nests, sizes/.test($("quitsay").textContent) && /project file, with the mesh/.test($("quitsay").textContent)), 'with a nest, a project is offered');
  await page.click('#quitsave'); await until(() => $("fdlg").style.display === "block"); await get(() => $("fclose").click()); await page.waitForTimeout(300); h.ok(await get(async () => (await fetch("/api/meta")).ok && !S.quitting), 'giving up the file dialog ends nothing');
  // narrower windows: the buttons stay within reach
  for (const w of [1280, 1100, 900]) { await page.setViewportSize({ width: w, height: 800 }); await page.waitForTimeout(250); const q = await get(() => ["tbproject", "tbsettings", "adddata"].map(i => { const r = $(i).getBoundingClientRect(); return [Math.round(r.left), Math.round(r.right), Math.round(r.bottom)]; })); if (process.env.SHOTS) await page.screenshot({ path: `${process.env.SHOTS}/w${w}.png`, clip: { x: 0, y: 0, width: w, height: 90 } }); h.ok(q.every(r => r[1] <= w && r[0] >= 0), `all in a window of ${w}: ${JSON.stringify(q)}`); }
  await page.setViewportSize({ width: 1500, height: 900 });
  // the tick for the mesh is read
  await get(async (p) => { saveProjectAs(); await new Promise(r => setTimeout(r, 300)); $("pjwithmesh").checked = false; const r = await saveProjectTo(p, true); if (!r.ok) throw new Error(r.message); $("fclose").click(); }, process.env.PROJ); h.ok(!require('fs').existsSync(process.env.PROJ.replace('.om2c', '_mesh.14')), 'a project without its mesh, when that is unticked');
  await get(() => { $("fextra") && ($("fextra").innerHTML = ""); S.nests[0].h0 = 60; }); await ask(); h.ok(await get(() => /saves the project p\.om2c/.test($("quitsay").textContent)), 'then it goes to the same project');
  await Promise.all([page.waitForURL('**/ended'), page.click('#quitsave')]); h.ok(/has ended/.test(await page.textContent('body')), 'saved, and ended'); if (process.env.SHOTS) await page.screenshot({ path: process.env.SHOTS + '/ended.png' });
  h.ok(require('fs').existsSync(process.env.PROJ.replace('.om2c', '_mesh.14')) && /"h0": ?60/.test(require('fs').readFileSync(process.env.PROJ, 'utf8')), 'with the mesh and the last change');
};
