// The small pictures in the layer list: lines for vectors, dots for points, cells for grids and triangles for the mesh, in the colours of the map.
module.exports = async (page, h) => {
  const until = (f, a) => page.waitForFunction(f, a, { timeout: 90000 }), get = (f, a) => page.evaluate(f, a);
  const icon = (name) => get((name) => { const r = [...document.querySelectorAll("#left .lyr .ln")].find(e => e.textContent.startsWith(name)).closest(".lrow"), s = r.querySelector(".licon"); return { kind: s.dataset.kind, title: s.querySelector("title").textContent, fills: [...s.querySelectorAll("g rect")].map(e => e.getAttribute("fill")), stroke: [...s.querySelectorAll("path")].map(e => [e.getAttribute("stroke"), +e.getAttribute("stroke-width")]).pop() }; }, name);
  const mesh = () => get(() => { const s = $("ly-mesh").querySelector(".licon"); return { kind: s.dataset.kind, title: s.querySelector("title").textContent, fills: [...s.querySelectorAll("path")].map(e => e.getAttribute("fill")) }; });
  await page.click('#startsample'); await until(() => S.tour); await get(async () => { endTour(); await buildDomain(); await buildEdgefx(); });
  // vectors
  let a = await icon("harbor_shoreline"); h.ok(a.kind === "line" && a.stroke[0] === "rgb(255,217,0)", 'a shoreline is a line in its colour: ' + a.stroke);
  await get(() => { const L = [...S.layerGL.values()].find(l => l.info.name.startsWith("harbor_shoreline")); L.open = true; renderLayerList(); const d = [...document.querySelectorAll("#left .lyr .ln")].find(e => e.textContent.startsWith("harbor_shoreline")).closest(".lyr"), c = d.querySelector(".lc"), w = d.querySelector(".lw"); c.value = "#aa2200"; c.oninput({ target: c }); w.value = 4; w.oninput({ target: w }); });
  const b = await icon("harbor_shoreline"); h.ok(b.stroke[0] === "rgb(170,34,0)" && b.stroke[1] > a.stroke[1], 'it follows the colour and the width chosen: ' + b.stroke);
  h.ok((await icon("harbor_levee")).kind === "line" && (await icon("domain boundary")).kind === "line", 'a weir and the meshing boundary too');
  await get(() => { const L = [...S.layerGL.values()].find(l => l.info.name === "harbor outline"); L.info = { ...L.info, points_merc: [] }; renderLayerList(); }); h.ok((await icon("harbor outline")).kind === "points", 'points are dots');
  // grids
  a = await icon("harbor_elevation"); h.ok(a.kind === "grid" && a.fills.length === 24 && new Set(a.fills).size > 12, 'an elevation model is a grid of coloured cells');
  const topo = JSON.parse(process.env.TOPO), mine = await get(() => [0, 0.25, 0.75, 1].map(t => elevationColour(t).match(/\d+/g).map(Number))); h.ok(topo.every((c, i) => c.every((v, k) => Math.abs(v - mine[i][k]) <= 1)), 'in the colours the map gives it: ' + JSON.stringify(mine));
  const size = await icon("mesh size"), legend = await get(() => [...S.layerGL.values()].find(l => l.role === "edgefx").info.legend.colors); h.ok(size.kind === "grid" && size.fills.every(c => legend.includes(c)) && size.fills[18] === legend[0] && size.fills[5] === legend[legend.length - 1], 'the size function in the colours of its legend');
  const region = await icon("meshing region"); h.ok(region.kind === "grid" && new Set(region.fills).size === 2, 'the meshing region in a colour for each nest: ' + [...new Set(region.fills)]);
  // the mesh, in the colour map it has
  await get(async () => { $("gitmax").value = 12; window.confirm = () => true; await generateMesh(); }); await until(() => S.meta.has_mesh && !S.build.running && $("b-next").open); await h.idle();
  await get(() => setFill("quality")); const q = await mesh(); await get(() => setFill("size")); const s = await mesh(); h.ok(q.kind === "mesh" && q.fills.length === 8 && q.fills.join() !== s.fills.join() && q.title !== s.title, `${q.title}; ${s.title}`);
  await get(() => { $("cmap").value = "turbo"; $("cmap").dispatchEvent(new Event("change")); }); const t = await mesh(); await get(() => { $("rev").checked = true; $("rev").dispatchEvent(new Event("change")); }); const v = await mesh(); h.ok(t.fills.join() !== s.fills.join() && v.fills.join() !== t.fills.join(), 'another colour map, and reversed');
  await get(() => setFill("off")); const o = await mesh(); h.ok(o.fills.every(c => c === "#fff") && /edges only/.test(o.title), 'white when only the edges show');
  h.ok(await get(() => [...document.querySelectorAll("#left .licon")].every(e => e.getAttribute("aria-label") && e.getBoundingClientRect().width < 21)), 'every one has a name and the same size');
};
