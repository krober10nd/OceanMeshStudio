// Recent files, dropped files, the map as a picture and saved views.
const fs = require('fs');
module.exports = async (page, h) => {
  const E = process.env, shot = async (n) => { if (E.SHOTS) await page.screenshot({ path: `${E.SHOTS}/${n}.png` }); };
  await page.evaluate(() => { window.confirm = () => true; });
  await page.waitForFunction(() => S.recent, null, { timeout: 20000 });
  h.ok(await page.evaluate(() => $("startrecent").style.display === "block" && $("startrecent").querySelectorAll("a").length === 1 && /old\.14/.test($("startrecent").textContent)), 'the start dialog lists a recent mesh'); await shot('recent');
  const drop = (files) => page.evaluate(async (files) => { const d = new DataTransfer(); for (const f of files) d.items.add(new File([Uint8Array.from(atob(f.b64), c => c.charCodeAt(0))], f.name, { lastModified: f.modified }));
    window.dispatchEvent(new DragEvent("dragenter", { dataTransfer: d, bubbles: true })); const seen = $("dropbox").style.display; window.dispatchEvent(new DragEvent("drop", { dataTransfer: d, bubbles: true, cancelable: true })); return seen; }, files);
  const real = (p) => ({ name: p.split(/[\\/]/).pop(), b64: fs.readFileSync(p).toString('base64'), modified: fs.statSync(p).mtimeMs });
  // on the computer, in the folder used last: used where it is
  await page.evaluate((d) => rememberDir("data", d), E.DIR);
  h.ok(await drop([real(E.SHORE)]) === 'flex', 'files held over the window are welcomed');
  await page.waitForFunction(() => S.layerGL.size === 1, null, { timeout: 20000 }); await h.idle();
  h.ok(await page.evaluate((p) => [...S.layerGL.values()][0].info.path === p && $("dropbox").style.display === "none", E.SHORE), 'a file that is found is used where it is');
  // not on the computer: copied
  await drop([{ name: 'elsewhere.geojson', b64: real(E.SHORE).b64, modified: 5000 }, { name: 'notes.docx', b64: 'YQ==', modified: 1 }]); await page.waitForFunction(() => S.layerGL.size === 2, null, { timeout: 20000 }); await page.waitForTimeout(300);
  h.ok(await page.evaluate(() => [...S.layerGL.values()][0].info.path.includes("OceanMeshStudio files") && /Copied to/.test($("log").textContent) && /notes\.docx/.test($("toast").textContent)), 'one that is not is copied, and it says where; another kind is named');
  await drop([real(E.MESH)]); await page.waitForFunction(() => S.meta.has_mesh, null, { timeout: 30000 }); await h.idle(); await page.waitForTimeout(400);
  h.ok(await page.evaluate(() => S.stage === 2 && S.meta.path.endsWith("mesh.14")), 'a mesh is opened');
  // saved views
  await page.evaluate(() => { const b = S.meta.bbox, w = b[2] - b[0]; fitTo([b[0] + 0.45 * w, b[1] + 0.45 * w, b[0] + 0.55 * w, b[1] + 0.55 * w]); });
  const at = await page.evaluate(() => [S.cx, S.cy, S.zoom]);
  await page.click('#tbviews'); await page.keyboard.type('the inlet'); await page.keyboard.press('Enter');
  await page.evaluate(() => fitAll()); await page.click('#tbviews'); await page.waitForTimeout(100); await shot('views');
  await page.click('#viewmenu [data-k="0"]'); await page.waitForTimeout(200);
  h.ok(await page.evaluate((a) => S.views[0].name === "the inlet" && Math.abs(S.cx - a[0]) < 1e-12 && S.zoom === a[2], at), 'a saved view is returned to');
  await page.evaluate(async (p) => { const r = await saveProjectTo(p, true); if (!r.ok) throw new Error(r.message); S.views = []; fitAll(); await openProject(p); }, E.PROJ); await h.idle();
  h.ok(await page.evaluate((a) => S.views.length === 1 && Math.abs(S.views[0].cx - a[0]) < 1e-12, at), 'and kept in the project');
  await page.click('#tbproject'); await page.waitForFunction(() => $("pjrecent").children.length > 0); await shot('filerecent');
  h.ok(await page.evaluate(() => !/p\.om2c/.test($("pjrecent").textContent) && /mesh\.14/.test($("pjrecent").textContent) && /old\.14/.test($("pjrecent").textContent)), 'File lists the recent files but the open project');
  await page.evaluate(() => closeMenus());
  // the map as a picture
  await page.evaluate(() => fitAll()); await page.waitForTimeout(600);
  const before = await page.evaluate(() => [S.dpr, $("gl").width, $("ov").height, S.cx, S.zoom]);
  await page.click('#tbproject'); await page.click('#pjpicture'); await page.fill('#pictitle', 'Bay: a test'); await shot('picdialog');
  const [d] = await Promise.all([page.waitForEvent('download'), page.click('#picok')]); await d.saveAs(E.PIC);
  h.ok(d.suggestedFilename() === 'Bay a test.png', 'named after its title: ' + d.suggestedFilename());
  h.ok(JSON.stringify(await page.evaluate(() => [S.dpr, $("gl").width, $("ov").height, S.cx, S.zoom])) === JSON.stringify(before), 'the view is as it was');
  h.ok(await page.evaluate(() => { const a = pictureCanvas(1, {}), b = pictureCanvas(1, { bar: true, scalebar: true }), p = (c, x, y) => [...c.getContext("2d").getImageData(x, y, 1, 1).data].join(); return p(a, S.W - 30, S.H - 58) !== p(b, S.W - 30, S.H - 58) && p(a, 13, S.H - 27) !== p(b, 13, S.H - 27); }), 'the colour bar and the scale bar are left out when not ticked');
};
