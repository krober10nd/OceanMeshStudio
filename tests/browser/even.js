// Evening out the connections after generation, and water too narrow for an element: set in the viewer, used and kept.
module.exports = async (page, h) => {
  await page.evaluate(() => { setStage(1); const L = [...S.layerGL.values()]; S.nests = []; const n = newNest(L.find(l => l.role === "domain").info.id, "a"); n.h0 = 12000; Object.assign(n.size, { use_dis: true, dis: 0.15, max_el: 40000, g: 0.15 }); renderNests(); openSection("b-nests"); });
  let r = await page.evaluate(() => { const q = document.querySelector("#nestlist .nw"); const was = q.value; q.value = "1.5"; q.onchange({ target: q }); return { was, req: buildRequest().nests[0].narrow, even: $("geven").checked, tip: q.previousElementSibling.textContent }; });
  h.ok(r.was === "0" && r.req === 1.5 && r.even && /narrower/.test(r.tip), 'narrow water: off at first, set per nest; evening out is on');
  await page.evaluate(async () => { await buildDomain(true); await buildEdgefx(); }); await h.idle();
  h.ok(await page.evaluate(() => S.build.efx && /narrower than/.test($("bdominfo").textContent)), 'the domain says what was left out');
  const make = (even) => page.evaluate(async ([even, dir]) => { $("geven").checked = even; const r = await post("/api/build/generate", { nests: buildRequest().nests, itmax: 40, clean: true, even: $("geven").checked, bc: "none", name: "even", folder: dir }); let j;
    do { await new Promise(f => setTimeout(f, 200)); j = await (await fetch("/api/job")).json(); } while (j.running); await reloadMesh(); return { ok: r.ok, why: j.error, said: j.messages.map(m => m.text).join(" | "), n: S.meta.nodes }; }, [even, process.env.OUT_DIR || "/tmp"]);
  r = await make(true); h.ok(r.ok && !r.why && /six neighbours: \d+% before, [89]\d% now/.test(r.said), 'generated and evened out: ' + (r.said.match(/interior nodes[^|]*/) || [r.said])[0]);
  r = await make(false); h.ok(r.ok && !r.why && !/six neighbours/.test(r.said), 'not when it is off');
  await page.evaluate(() => { setStage(2); const o = $("op") || [...document.querySelectorAll("select")].find(s => [...s.options].some(o => o.value === "regularize")); o.value = "regularize"; o.dispatchEvent(new Event("change")); });
  await page.evaluate(() => { $("target").value = "all"; $("runop").click(); }); await page.waitForFunction(() => S.meta.can_undo, null, { timeout: 60000 }).catch(() => {}); await h.idle();
  h.ok(await page.evaluate(() => S.meta.can_undo), 'and as an operator on the open mesh, with undo');
};
