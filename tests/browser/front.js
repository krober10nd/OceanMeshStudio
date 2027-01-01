// Generating by front: the settings in the page, the points counted as they are laid, lines that meet, the 50% limit, what is left, an older project.
module.exports = async (page, h) => {
  await page.evaluate(async () => { setStage(1); const L = [...S.layerGL.values()], id = (r) => L.filter(l => l.role === r).map(l => l.info.id); S.nests = []; const n = newNest(id("domain")[0], "bay"); n.h0 = 230; n.constraints = id("constraint"); Object.assign(n.size, { use_dis: true, dis: 0.004 }); renderNests(); await buildDomain(); await buildEdgefx(); });
  await h.idle();
  h.ok(await page.evaluate(() => $("gstart").value === "front" && $("hfmeet").value === "share" && $("glost").value === "50"), 'by front, shared nodes and 50% unless chosen otherwise');
  await page.evaluate(() => { openSection("b-con"); return hfPreview(); }); await h.idle();
  h.ok(await page.evaluate(() => /on shared nodes/.test($("hfinfo").textContent) && /\d+% of their length is kept/.test($("hfshare").textContent) && !$("hfshare").classList.contains("sev-error") && S.hf.dropped.some(d => d.reason === "shared")), 'shared nodes and the share kept: ' + await page.$eval("#hfshare", e => e.textContent));
  h.ok(await page.evaluate(() => S.hf.stats.conflicts === 0), 'and nothing is cut back');
  await page.selectOption("#hfmeet", "apart"); await page.waitForFunction(() => S.hf.stats.shared === 0, null, { timeout: 20000 }); await h.idle();
  h.ok(await page.evaluate(() => S.hf.stats.conflicts > 0 && !/on shared nodes/.test($("hfinfo").textContent)), 'kept apart: built again, and the shorter line is cut back');
  await page.selectOption("#hfmeet", "share"); await page.waitForFunction(() => S.hf.stats.shared > 0, null, { timeout: 20000 }); await h.idle();
  // the points counted
  await page.evaluate((d) => { openSection("b-gen"); S.genDir = d; $("gname").value = "rows"; $("gname").dispatchEvent(new Event("input")); }, process.env.OUT);
  await page.waitForFunction(() => /rows\.14/.test($("gfile").textContent) && /nodes.*at most/.test($("gtime").textContent), null, { timeout: 15000 });
  await page.evaluate(() => { window.seen = []; new MutationObserver(() => window.seen.push($("strip").textContent)).observe($("strip"), { childList: true, subtree: true, characterData: true }); });
  await page.click("#bgen"); await page.waitForFunction(() => S.meta.has_mesh && !S.build.running, null, { timeout: 180000 });
  await h.idle(); const counted = () => page.evaluate(() => window.seen.some(t => /Laying points from the shoreline[^]*[\d,]+ of about [\d,]+ points/.test(t)));
  for (let k = 0; k < 6 && !(await counted()); k++) { const v = await page.evaluate(() => S.meta.version); await page.evaluate((k) => { setStage(1); openSection("b-gen"); $("gname").value = "rows" + k; $("gname").dispatchEvent(new Event("input")); }, k); await page.waitForTimeout(600);      // (on a busy computer the page may ask only after they are laid)
    await page.evaluate(() => { setStage(1); $("bgen").click(); }); await page.waitForFunction((v) => S.meta.version !== v && S.meta.has_mesh && !S.build.running, v, { timeout: 180000 }); await h.idle(); }
  h.ok(await page.evaluate(() => window.seen.some(t => /Laying points from the shoreline[^]*[\d,]+ of about [\d,]+ points/.test(t))), 'the points are counted while they are laid');
  await page.waitForFunction(() => $("genlog").querySelector(".gm.done"), null, { timeout: 10000 });
  const text = await page.evaluate(() => $("genlog").textContent);
  h.ok(/points laid in rows from/.test(text) && /(at least \d+ degrees|left with an angle under 30)/.test(text) && !/Error/.test(text), 'the messages: ' + (text.match(/every angle[^.]*degrees|[\d,]+ elements? left[^)]*\)/) || [""])[0]);
  // the places of what is left: each press goes to the next
  const at = await page.evaluate(() => { const m = { kind: "progress", text: "2 elements left with an angle under 30 degrees (the smallest 21)", at: [[0.2925, 0.385, 1e-5], [0.2926, 0.3851, 1e-5]] }; renderGenLog({ messages: [m] }); $("gendet").open = true; const a = $("genlog").querySelector(".gat"); a.click(); const p = [S.cx, S.cy, S.stage]; $("genlog").querySelector(".gat").click(); return { p, q: [S.cx, S.cy] }; });
  h.ok(Math.abs(at.p[0] - 0.2925) < 1e-6 && at.p[2] === 2 && Math.abs(at.q[1] - 0.3851) < 1e-6, 'show goes to the worst, then to the next');
  // saved with the project; an older project says what is new
  const form = await page.evaluate(() => { $("gstart").value = "random"; $("glost").value = 30; const f = projectPayload().state; return { b: f.forms.build, g: f.build_request.generate }; });
  h.ok(form.b.gstart === "random" && form.b.hfmeet === "share" && form.g.start === "random" && form.g.lost === 0.3 && form.g.meeting === "share", 'kept with the project and for the command line');
};
