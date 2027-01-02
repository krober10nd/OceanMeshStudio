# OceanMeshStudio: notes for coding agents

Start here, then read `openspec/project.md` (context and conventions) and `openspec/AGENTS.md` (workflow).
What the software does now is in `openspec/specs/*/spec.md`; finished changes are in
`openspec/changes/archive/`. Related features and fixes are grouped into one change in `openspec/changes/<id>/`
(with parts, one commit each); a chat works through a whole group.

## Rules that do not bend
- Dependencies: numpy and scipy only. Anything else (pyproj, rasterio) is optional and detected at run time.
- Everything the tool does is reachable in the viewer; command line and Python mirror it.
- Attribution in the software: "Keith Roberts" only (no DRAFT marks, no company name).
- User-facing text: plain words, few acronyms, expanded when used.
- Every change ships with tests (library and `State` server tests), guide text (`docs/GUIDE.md`) and, for
  viewer work, a headless-browser check with no page errors.

## Working on it
- Tests: `python -m pytest -q` (790 tests, about 20 minutes on 2 cores). `tests/test_gui_browser.py` runs one
  headless-browser script per feature from `tests/browser/` (skipped without node, Playwright and Chrome).
- Run: `python -m oceanmeshstudio gui [mesh] --port 8765 --no-browser`, then open http://127.0.0.1:8765/.
- Browser checks: Playwright with Chrome (`--use-gl=angle --use-angle=swiftshader`); wait for
  `window.__ready === true`; the page exposes `S` (state), `$` (getElementById), `post`, `openSection`,
  `setStage`, `fitTo`, `llToMerc`, `toScreen`. Map positions are kept in Web Mercator; `PROJ` (null: web map) is applied when
  drawing: use `toScreen`/`toMerc`, `scale(place)` and `trace(points)`, never `S.cx`, `S.zoom` arithmetic of your own. Example: `docs/tools/ecgc_screenshots.js`. The front page's pictures: `docs/tools/feature_pictures.py` (`sample`: floodplain, channels and the channel view, `constraints`: the constraint step, no data needed; `shoreline`: the shoreline check, no data needed) and `forming_picture.js` (the mesh as it forms) and `progress_picture.js` (the progress box), no data needed, and `front_page.js` (start its viewer with `OCEANMESHSTUDIO_CACHE` and `HOME` in empty folders, or the offer to restore unsaved work covers the page); those of `docs/PARALLEL.md`: `parallel_shoreline.py`, then `parallel_pictures.py` (never edited by hand; no picture of a mesh with errors). Those of `docs/MESHING.md`: `compare_starts.py --json`, then `meshing_pictures.py --numbers`. The test with very many constraints: `docs/tools/constraints_at_scale.py`. The scaling test: `docs/tools/parallel_scaling.py` (its shorelines: `scaling_shoreline.py`).
- Code map: `gui/server.py` (State, all `/api/...` routes), `gui/index.html` (viewer), `mesh.py`, `io.py`,
  `crs.py`, `geodata.py` (layers, elevation model stacks), `domain.py`, `edgefx.py`, `front.py` (the first points of a mesh, laid in rows, in tiles), `meshgen.py`, `operators.py`,
  `issues.py`, `vectors.py`, `nodal.py`, `tides.py`, `fort15.py`, `wind.py`, `boundary.py`, `meshops.py` (merge, nests),
  `workarea.py` + `gui/localedit.py` (edits of large meshes on their surroundings only; set `State.local_from = 0` to test them on a small one),
  `h5lite.py`, `tiff.py` (GeoTIFF, overviews, LZW, fast copy), `constraints.py` (constraint sets, Build step 4; the share kept: `check_kept`), `meeting.py` (lines that share nodes), `exact.py` (exact side and circle tests),
  `globe.py` (whole-globe domain and sizes; `make_domain`; the plane of large domains: `own_plane`, `as_drawn`), `cones.py` (joining the sizes of nests), `transitions.py` (their preview), `channels.py` (channels one element wide: refine or delete), `weirs.py` (weir geometry, checks, repair), `rivers.py` (discharge, fort.20), `regular.py` (evening out the connections: `regularize`, `even_edge`, `finish`), `parallel.py` (work on several cores, the same result for any number: `rows`, `pick`, `over`, `cores`), `crew.py` (helper programs for work that is all Python: `each`; `Shared`: something large once for all), `tiles.py` (cutting large meshes into tiles; used by `meshgen._run_in_tiles` and `regular._in_tiles`), `gui/steps.py` (the steps of a generation, for the progress box; the page: `strip`, `genStrip`, `stripDock`; `body[data-dock]`), `gui/forming.py` (the mesh as it forms: pictures of a run; the page: `S.form`, `followForming`), `gui/batch.py` (*Fix the obvious ones*, several areas at once; the review rules, the same as `reviewNeed` in the page), `numtext.py` (large text files of numbers), `speed.py` (time estimates, `compare` of core counts), `progress.py` (progress box), `cancel.py` (Stop; `unbroken`: what must not be stopped half done), `debuglog.py` (session log, debug reports), `sample.py` (the made-up sample harbor; its project `data/harbor.om2c` is made by `docs/tools/sample_project.js`), `transect.py` (sections: mesh against elevation model), `conveyance.py` (channels: sections placed by themselves; `Doubt`: where the elevation model closes one; `Cut`: a correction laid over it), `carry.py` + `gui/carrying.py` (matching the mesh to its channels: `regions`, `fit` (a preview: changes nothing until `put`), `carry` (all of them)); the page's channel view is `S.ch`, `timestep.py` (what holds the time step down; `mend`), `coarse.py` (the other way round, for models such as SCHISM: a Courant number above a limit, `stepfix.py` + `gui/stepping.py` (making the mesh allow a time step: `outline_of`, `fit` (a preview: changes nothing until `put`), `fix_all`); the page's view is `S.st`, and `outlineHit` and the functions after it are shared with the channel view, `obvious.py` (`fix`: quality, time step and channels in one go, for the command line and `build --fix`; what needs a look is left), `changes.py` + `gui/done.py` (what was done, in `<mesh>.changes.json`; the page's layer is `S.dn`; `write_mesh` removes an old one, so `save` it after writing), `quality_report.py` (the page; its pictures are made here, without a browser) with `gui/trust.py` (their routes), `heights.py` + `gui/surveyed.py` (crests and node heights from an xyz file; set again after generation and depths), `domain.py`: `_flood` (bathtub fill), `headless.py` (a project built from the command line, with the request the page saved), `gui/files.py` (recent and dropped files), `app.py` (the viewer as an app: one at a time, ends by itself; the Windows app around it: `packaging/windows`, tried by `release.yml`), `recovery.py` + `gui/autosave.py` (copies of unsaved work; `quit`; call
  the page's `autosave({mark})` wherever something is opened, saved or given up).

- Look and motion: colours, corners and timings are variables at the top of the stylesheet in `gui/index.html`; `LOOK` (in the head) sets `data-look` and
  `data-motion`. Open and close boxes with `style.display = "block"` / `"none"` only; the styles do the motion. No `filter`, `backdrop-filter` or
  `transform` on `#top` or another parent of `.menu` or `.modal` (the menu would be cut off). Buttons that shrink need the unseen border of
  `button:active::after`, or presses at their edge are lost. Browser checks run with reduced motion and solid boxes, but for `look_motion.js`.

- After a push, look at the tests on GitHub (Windows, macOS, Linux; no browser): `gh api repos/krober10nd/OceanMeshStudio/commits/<sha>/check-runs`.

## Git
- 1.8.0 is the latest release; 2.0.0 is being gathered on `place-points-by-front` (pull request #20). New work goes on a new branch from `main`. `main` needs a pull
  request approved by @krober10nd (ruleset; he bypasses as admin).
- The README lists every feature of a release: check it against the release notes before a pull request is ready.
- Commit as `Keith Roberts <krober10nd@users.noreply.github.com>`; push with `git -c push.negotiate=true push`.
- Releases are published by Keith on GitHub (sessions cannot create releases or tags).
- The version is written in one place, `__version__` in `oceanmeshstudio/__init__.py`: raise it before a release (tag `v` + version). When the
  release is published, `.github/workflows/release.yml` builds the wheel and the source package with `docs/tools/release_files.py`, tries them on
  Windows, macOS and Linux, and attaches them. It makes and tries the Windows app too; what Keith sets up for the Store and the Python Package Index: `packaging/README.md`. By hand, for a release without files: Actions > release files > Run workflow, with its tag.
