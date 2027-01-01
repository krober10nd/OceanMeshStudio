// The look and its motion: glass and solid, readable text, windows and buttons in motion, and that none of it gets in the way.
module.exports = async (page, h) => {
  const root = () => page.evaluate(() => ({ ...document.documentElement.dataset }));
  const frost = (id) => page.evaluate((i) => getComputedStyle($(i)).backdropFilter, id);
  const wait = (ms) => page.waitForTimeout(ms);
  const bar = () => page.evaluate(() => Array.from($("legbar").getContext("2d").getImageData(0, 0, 200, 10).data).join());
  await page.emulateMedia({ reducedMotion: 'no-preference' });

  // no graphics processor here: solid until glass is chosen
  h.ok((await root()).look === 'solid' && await frost('island') === 'none', 'solid where the map is drawn without a graphics processor');
  await page.waitForFunction(() => document.documentElement.dataset.motion === 'on', null, { timeout: 5000 }); h.ok(true, 'motion follows the computer');      // (the browser says so a moment later)
  await page.evaluate(() => { setStage(2); setFill("quality"); }); await wait(600); const solid = await bar();

  // the whole File menu, in both looks
  const menuWhole = () => page.evaluate(() => { const r = $("setmenu").getBoundingClientRect(), b = [...$("setmenu").querySelectorAll("button")];
    return r.right <= innerWidth && r.bottom <= innerHeight && b.every(x => { const q = x.getBoundingClientRect(), e = document.elementFromPoint(q.right - 12, q.top + q.height / 2); return e && x.contains(e); }); });
  await page.click('#tbsettings'); await wait(400); h.ok(await menuWhole(), 'solid: the whole menu shows and can be clicked');
  await page.click('#pjlook'); await wait(450);
  h.ok((await page.$eval('#looknote', e => e.textContent)).includes('without a graphics processor'), 'the dialog says why it is solid');
  await page.click('#looksel [data-v=glass]'); h.ok((await root()).look === 'glass' && (await frost('island')).includes('blur'), 'glass at once');
  await page.keyboard.press('Escape'); h.ok(await page.$eval('#lookdlg', e => e.style.display) === 'none', 'Esc closes the dialog');
  await wait(400); h.ok(await bar() === solid, 'the colour bar is the same in both looks');
  await page.click('#tbsettings'); await wait(400); h.ok(await menuWhole(), 'glass: the whole menu shows and can be clicked');
  h.ok(await page.evaluate(() => ["#top", ".menuwrap"].every(q => { const c = getComputedStyle(document.querySelector(q)); return c.backdropFilter === "none" && c.filter === "none" && c.transform === "none"; })), 'no filter on the task bar');

  // text on glass over black
  const low = await page.evaluate(() => {
    const px = (c) => { const x = document.createElement("canvas").getContext("2d"); x.fillStyle = "#000"; x.fillRect(0, 0, 1, 1); x.fillStyle = c; x.fillRect(0, 0, 1, 1); return x.getImageData(0, 0, 1, 1).data; };
    const L = (c) => { const [r, g, b] = [...px(c)].map(v => (v /= 255) <= 0.04045 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4); return 0.2126 * r + 0.7152 * g + 0.0722 * b; };
    const cs = getComputedStyle($("island")), ground = L(cs.backgroundColor); return ["--ink", "--muted", "--faint", "--err", "--warn", "--ok"].map(k => [k, (ground + 0.05) / (L(cs.getPropertyValue(k)) + 0.05)]).filter(v => !(v[1] >= 4.5)); });
  h.ok(!low.length, 'text on glass reads over black ' + JSON.stringify(low));

  // a dialog grows, and comes to rest in the middle
  const box = (q) => page.$eval(q, e => { const r = e.getBoundingClientRect(); return { x: r.left + r.width / 2, y: r.top + r.height / 2, w: r.width, full: e.offsetWidth }; });
  const start = await page.evaluate(() => new Promise(done => { $("pjcores").click(); const f = () => { if ($("coredlg").style.display !== "block") return requestAnimationFrame(f); done(document.querySelector("#coredlg .mbox").getBoundingClientRect().width / document.querySelector("#coredlg .mbox").offsetWidth); }; f(); }));
  h.ok(start < 0.99, 'a dialog starts small ' + start.toFixed(3)); await wait(400);
  const r = await box('#coredlg .mbox'); h.ok(Math.abs(r.x - 750) < 1 && Math.abs(r.y - 450) < 1 && Math.abs(r.w - r.full) < 1, 'and rests in the middle at full size ' + JSON.stringify(r));
  await page.click('#corecancel'); h.ok(await page.$eval('#coredlg', e => e.style.display) === 'none', 'closed at once for the page'); await wait(350);
  h.ok(await page.$eval('#coredlg', e => getComputedStyle(e).display) === 'none', 'and off the screen after the fade');

  // the map takes a click while a dialog fades
  await page.evaluate(() => { window.__down = []; window.addEventListener("mousedown", (e) => window.__down.push(!!e.target.closest("#map")), true); $("adddata").click(); }); await wait(500);
  await page.keyboard.press('Escape'); await wait(40); await page.mouse.move(...await h.mapXY(560, 640)); await page.mouse.down(); await page.mouse.up();
  h.ok((await page.evaluate(() => window.__down)).pop() === true, 'the map takes a click 40 ms after Esc'); await wait(400);

  // another element: new contents, no motion
  const at = async (k) => page.evaluate((k) => { const T = $("info").style.display, r = $("map").getBoundingClientRect(); return [r.left + r.width * k, r.top + r.height * 0.7]; }, k);
  await page.evaluate(() => closeInfo()); await wait(300);
  await page.mouse.click(...await at(0.5)); await page.waitForFunction(() => $("info").style.display === "block"); await wait(500); const one = await page.$eval('#info', e => e.innerText);
  await page.mouse.click(...await at(0.6)); await page.waitForFunction((t) => $("info").innerText !== t, one);
  h.ok(await page.evaluate(() => $("info").getAnimations().length) === 0, 'another element does not play the box again');

  // a press at the very edge of a button counts
  for (const id of ['tbfit', 'adddata']) {
    await page.evaluate((i) => { window.__n = 0; $(i).addEventListener("click", (e) => { e.stopImmediatePropagation(); window.__n++; }, { capture: true }); }, id);
    const b = await page.$eval('#' + id, e => { const q = e.getBoundingClientRect(); return [q.left, q.right, q.top + q.height / 2, q.top]; });
    for (const [x, y] of [[b[0] + 1.5, b[2]], [b[1] - 1.5, b[2]], [(b[0] + b[1]) / 2, b[3] + 1.5]]) { await page.mouse.move(x, y); await page.mouse.down(); await wait(120);
      if (y === b[2] && x < b[1] - 5) h.ok(await page.$eval('#' + id, e => +getComputedStyle(e).scale) < 0.97, id + ' gives under the pointer'); await page.mouse.up(); await wait(60); }
    h.ok(await page.evaluate(() => window.__n) === 3, 'each press at the edge of ' + id + ' counts once');
  }

  // the pill lies under the choice; a Build step still goes to the top
  const pill = () => page.evaluate(() => { const t = document.querySelector("#top .tabs"), b = t.querySelector(".on"), c = getComputedStyle(t, "::before"); return Math.abs(parseFloat(c.translate) - b.offsetLeft) + Math.abs(parseFloat(c.width) - b.offsetWidth); });
  await wait(400); h.ok(await pill() < 1, 'the pill is under Improve mesh'); await page.click('#tab1'); await wait(400); h.ok(await pill() < 1, 'and slides under Build mesh');
  await page.evaluate(() => openSection("b-efx")); await wait(500);
  h.ok(await page.evaluate(() => { const R = $("right"), d = $("b-efx").getBoundingClientRect().top - R.getBoundingClientRect().top; return Math.abs(d) < 2 || R.scrollTop + R.clientHeight >= R.scrollHeight - 2; }), 'a Build step opens at the top');
  await wait(1000); h.ok(await page.evaluate(() => document.getAnimations().filter(a => a.playState === "running").length) === 0, 'at rest nothing moves');

  // the choice is kept, and set before the page is drawn
  await page.evaluate(() => lookDialog(true)); await page.click('#looksel [data-v=solid]'); await page.click('#motionsel [data-v=off]');
  await page.addInitScript(() => { document.addEventListener("readystatechange", () => { window.__first = window.__first || { ...document.documentElement.dataset }; }); });
  await page.reload(); await page.waitForFunction(() => window.__ready === true);
  const first = await page.evaluate(() => window.__first); h.ok(first.look === 'solid' && first.motion === 'off', 'kept after a reload, from the start ' + JSON.stringify(first));

  // the computer asks for less motion: no change of size or place
  await page.evaluate(() => LOOK.set("motion", "auto")); h.ok((await root()).motion === 'on', 'as the computer: on');
  await page.emulateMedia({ reducedMotion: 'reduce' }); await page.waitForFunction(() => document.documentElement.dataset.motion === "off", null, { timeout: 10000 }); h.ok(true, 'followed when the computer changes');
  const still = await page.evaluate(() => new Promise(done => { lookDialog(true); const m = document.querySelector("#lookdlg .mbox"); requestAnimationFrame(() => { const q = m.getBoundingClientRect(); done([q.width / m.offsetWidth, q.left + q.width / 2]); }); }));
  h.ok(Math.abs(still[0] - 1) < 1e-3 && Math.abs(still[1] - 750) < 1, 'with less motion a dialog does not grow ' + still);
};
