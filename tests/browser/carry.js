// Matching the mesh to its channels, on the sample harbor: a channel with its surroundings, adjusting it, applying, the next, undo, new depths, all at once.
module.exports = async (page, h) => {
  const shot = async (n) => { if (process.env.SHOTS) { await page.waitForTimeout(700); await page.evaluate(() => { $("toast").style.display = "none"; }); await page.screenshot({ path: `${process.env.SHOTS}/carry_${n}.png` }); } };
  const until = (f, a) => page.waitForFunction(f, a, { timeout: 60000 }), ready = () => until(() => S.ch && S.ch.r && !S.ch.busy && !S.ch.more), again = async (act) => { await page.evaluate(() => { S.ch.r.seen = true; }); await act(); await until(() => S.ch && S.ch.r && !S.ch.r.seen && !S.ch.busy && !S.ch.more); };
  const bad = () => page.evaluate(() => S.flow.change.filter(c => c < -20).length);
  await page.click('#startsample'); await until(() => S.tour);
  await page.evaluate(async () => { endTour(); await buildDomain(); await buildEdgefx(); $("gitmax").value = 25; $("gstart").value = "random"; $("hfmeet").value = "apart"; await generateMesh(); }); await until(() => S.meta.has_mesh && !S.build.running);      // (generated as in 1.8, which leaves a channel the elevation model closes)
  await page.evaluate(async () => { setStage(2); $("irun").click(); }); await until(() => S.meta.real_depth);
  await page.evaluate(() => { $("islandmin").click(); openSection("i-flow"); $("showmarks").checked = false; $("labels").value = "off"; $("labels").dispatchEvent(new Event("change")); }); await page.click('#flowrun'); await until(() => S.flow);
  const n0 = await bad(), a = await page.evaluate(() => ({ g: S.flow.regions.length, rows: document.querySelectorAll("#flowfix [data-g]").length, doubt: S.flow.regions.findIndex(g => g.doubts.length), v: S.meta.version }));
  h.ok(a.g >= 2 && a.rows === a.g && a.doubt >= 0 && n0 >= 1, `${n0} flagged sections in ${a.g} channels`); await shot('list');
  // the channel where the elevation model is in doubt: opened, or as it is
  await page.click(`#flowfix [data-g="${a.doubt}"]`); await ready(); await shot('doubt');
  const deep = () => page.evaluate(() => Math.max(...S.ch.r.along.model.filter(v => v !== null)));
  const d0 = await deep(); h.ok(await page.evaluate(() => $("chdoubt").style.display === "" && S.ch.r.tri.length > 20 && S.ch.shape.length > 5 && /nodes? change/.test($("chres").textContent) && S.meta.version === S.flow.version), 'the vicinity, with what would change; nothing has yet');
  await again(() => page.fill('#chcutd', '3').then(() => page.press('#chcutd', 'Tab'))); const d1 = await deep(); await again(() => page.click('#chdoubt [value="as"]')); const d2 = await deep(); h.ok(d1 < d0 && d2 > d0, `the bed where it is closed: ${d2.toFixed(2)} m as it is, ${d0.toFixed(2)} opened, ${d1.toFixed(2)} opened 3 m deep`);
  await again(() => page.click('#chdoubt [value="open"]'));
  // the plots: another cross-section, a depth set by hand and taken back
  const box = await page.locator('#chalong').boundingBox(), sec = await page.evaluate(() => S.ch.sec); await page.mouse.click(box.x + box.width - 25, box.y + 30); h.ok(await page.evaluate((s) => S.ch.sec !== s && S.ch.r.sections[S.ch.sec].s > 0.8 * S.chK.len, sec), 'a click on the plot shows the section there');
  const p = await page.evaluate(() => { const k = S.chK, s = k.len * 0.4, z = chAt(s).z; return [k.x(s), k.y(z), k.y(z - 0.8)]; });
  await page.evaluate(() => { S.ch.r.seen = true; }); await page.mouse.move(box.x + p[0], box.y + p[1]); await page.mouse.down(); await page.mouse.move(box.x + p[0], box.y + (p[1] + p[2]) / 2, { steps: 3 }); await page.mouse.move(box.x + p[0], box.y + p[2], { steps: 3 }); await page.mouse.up(); await until(() => S.ch.r && !S.ch.r.seen && !S.ch.busy && !S.ch.more && !S.ch.drag);
  h.ok(await page.evaluate(() => { const q = S.ch.pins[0]; return S.ch.pins.length === 1 && Math.abs(chAt(q.s).z + q[2] - S.ch.r.level) < 0.25; }), 'the green line can be dragged to a depth'); await shot('pin');
  const q = await page.evaluate(() => { const P = S.ch.pins[0], k = S.chK; return [k.x(P.s), k.y(S.ch.r.level - P[2])]; }); await again(() => page.mouse.dblclick(box.x + q[0], box.y + q[1])); h.ok(await page.evaluate(() => !S.ch.pins.length), 'and taken back');
  // the region: a corner dragged, a new one on a side, reach, start over
  const c = await page.evaluate(() => { const P = S.ch.shape.map(p => toScreen(...p)), k = P.reduce((b, p, i) => p[0] > P[b][0] ? i : b, 0), m = $("map").getBoundingClientRect(); return [P[k][0] + m.left, P[k][1] + m.top, S.ch.shape.length, S.ch.r.tri.length]; });
  await again(async () => { await page.mouse.move(c[0], c[1]); await page.mouse.down(); await page.mouse.move(c[0] - 40, c[1], { steps: 4 }); await page.mouse.up(); }); h.ok(await page.evaluate((n) => S.ch.outline && S.ch.outline.length === n, c[2]), 'the outline follows the mouse');
  const len = () => page.evaluate(() => S.ch.r.along.s[S.ch.r.along.s.length - 1]); const l1 = await len(); await again(() => page.fill('#chreach', '4').then(() => page.press('#chreach', 'Tab'))); const l2 = await len(); h.ok(l2 > l1, `reaches farther: ${l1.toFixed(0)} m to ${l2.toFixed(0)} m`);
  await page.click('#chreset'); await ready(); await again(() => page.uncheck('#chstep'));
  // applied, on to the next, skipped, back to the list with new numbers
  const nodes = await page.evaluate(() => S.meta.nodes), add = await page.evaluate(() => S.ch.r.n_added); await page.click('#chapply'); await until((k) => S.ch && S.ch.k !== k, a.doubt); await ready();
  h.ok(await page.evaluate((x) => S.meta.nodes === x && S.meta.flow.kept.length === 1 && S.meta.flow.cuts.length === 1, nodes + add), `applied with ${add} new nodes, and on to the next`); await shot('next');
  await page.click('#chapply'); for (let i = 0; i < a.g; i++) { await page.waitForTimeout(400); if (await page.evaluate(() => !S.ch)) break; await page.evaluate(() => $("chskip").click()); }
  await until(() => !S.ch && S.flow.version === S.meta.version); const n1 = await bad(); h.ok(n1 < n0, `after two of them: ${n1} flagged`);
  // new depths: matched again as applied
  await page.evaluate(() => $("irun").click()); await until(() => S.flowFix && S.flow.version === S.meta.version && $("flowdone").textContent.length > 20); h.ok(await bad() <= n1, 'matched again when the depths are taken again');
  await page.click('#flowkept [data-nokept="0"]'); await until(() => S.meta.flow.kept.length === 1); await page.click('#flowkept [data-nocut="0"]'); await until(() => !S.meta.flow.cuts.length && S.flow.doubts.length === 1); h.ok(true, 'what is kept can be taken back');
  // said to be right, and the rest at once
  const w = await page.evaluate(() => S.flow.regions.findIndex(g => g.doubts.length)); await page.click(`#flowfix [data-g="${w}"]`); await ready(); await page.click('#chright'); await until(() => !S.ch && !S.flow.doubts.length && /is right/.test($("flowkept").textContent)); h.ok(true, 'the model is right');
  if (await page.evaluate(() => !!$("flowcarry"))) { await page.click('#flowcarry'); await until(() => S.meta.flow.again && S.flow.version === S.meta.version); h.ok(/before/.test(await page.evaluate(() => $("flowdone").textContent)), 'all at once'); await page.click('#flowkept [data-noagain]'); await until(() => !S.meta.flow.again); }
  if (await page.evaluate(() => S.flow.regions.length > 0)) { await page.click('#flowfix [data-g="0"]'); await ready(); await page.evaluate(() => document.activeElement.blur()); await page.keyboard.press('Escape'); h.ok(await page.evaluate(() => !S.ch && $("chpan").style.display === "none"), 'Escape closes it'); }
};
