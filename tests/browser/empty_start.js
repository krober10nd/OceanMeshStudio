// An empty viewer has nothing ticked; a first input ticks its own row and group; a mesh ticks the mesh rows.
module.exports = async (page, h) => {
  const st = () => page.evaluate(() => ({
    gm: document.querySelector('#g-mesh .gvis').checked, gi: document.querySelector('#g-in .gvis').checked,
    gb: document.querySelector('#g-built .gvis').checked, go: document.querySelector('#g-oth .gvis').checked,
    mesh: $("showmesh").checked, meshDis: $("showmesh").disabled, marks: $("showmarks").checked,
    marksBox: $("marksbox").style.display, step3: $("b-efx").querySelector("summary").textContent }));
  let s = await st();
  h.ok(!s.gm && !s.gi && !s.gb && !s.go, 'no group ticked while empty');
  h.ok(!s.mesh && !s.marks && s.meshDis, 'mesh and issue-marker rows unticked and disabled');
  h.ok(s.marksBox === 'none', 'issue-marker explanation folded');
  h.ok(/^3\s*Mesh size\s*$/.test(s.step3.trim()) && !/edgefx/.test(s.step3), 'step 3 is "Mesh size": ' + s.step3.trim());
  h.ok(await page.evaluate(() => !!$("goglobe").offsetParent && !!$("gotrans").offsetParent && !PROJ), 'the start page offers a whole-globe mesh and smooth nests');
  if (process.env.SHOTS) await page.screenshot({ path: process.env.SHOTS + '/start.png' });
  await page.evaluate((p) => addLayerPath(p, null, "shoreline"), process.env.SHORE);
  await h.idle();
  s = await st();
  const row = await page.evaluate(() => [...S.layerGL.values()][0].visible);
  h.ok(s.gi && row, 'first input: its row and group ticked');
  h.ok(!s.mesh && !s.gm, 'mesh row still unticked');
  await page.evaluate(async (p) => { await post("/api/open", { path: p }); await reloadMesh(true); renderLayerList(); }, process.env.MESH);
  await page.waitForTimeout(500);
  s = await st();
  h.ok(s.mesh && s.marks && !s.meshDis && s.gm, 'a mesh ticks the mesh rows and group');
  h.ok(s.marksBox === 'block', 'issue-marker list shown once there is a mesh');
};
