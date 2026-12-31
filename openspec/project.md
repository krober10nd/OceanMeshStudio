# Project Context

## Purpose
OceanMeshStudio builds, checks and fixes coastal ocean meshes (unstructured triangles for ADCIRC, SCHISM,
WAVEWATCH III and similar models) in a web browser. It is Keith Roberts's Python successor to OceanMesh2D
(MATLAB) and the earlier Python `oceanmesh`: OceanMesh2D sizing functions and multiscale nests, fast
generation, an issue walkthrough that improves the mesh, and the model set-up files (fort.13, fort.15).
Guiding principle: everything is done in the visual viewer; the command line and Python API mirror it.

## Tech Stack
- Python 3.9+ with **numpy and scipy only** (hard rule). Optional: pyproj (any coordinate system),
  rasterio (exotic GeoTIFF compression), pytest. No GDAL, CGAL, MATLAB or compiled extensions.
- Viewer: one self-contained page, `oceanmeshstudio/gui/index.html` (vanilla JavaScript, WebGL2), served by a
  standard-library `ThreadingHTTPServer` in `oceanmeshstudio/gui/server.py` (JSON POST endpoints `/api/...`).
- Own readers: shapefile, GeoJSON, GeoTIFF (`tiff.py`), netCDF-3 (scipy), netCDF-4/HDF5 (`h5lite.py`).
- Packaging: setuptools (`pyproject.toml`; the version from `__init__.py`; the files of a release: `docs/tools/release_files.py`), console script `oceanmeshstudio` (bare command opens the viewer).
- Windows, macOS and Linux. GPL-3.0-or-later.

## Project Conventions

### Code Style
- Modules have a docstring ending "Author: Keith Roberts." Attribution in the tool is "Keith Roberts" only
  (no DRAFT marks, no company name in the software).
- Vectorised numpy for anything per node/element; large inputs in strips or tiles to bound memory.
- Long jobs call `cancel.check()` (cooperative Stop button; `Cancelled` is a BaseException) and report through
  `progress` (stage, detail, advance) for the progress box; `GET /api/progress` reads it without the state lock.
- User-facing text: plain words, few acronyms, expand any that are used.

### Architecture Patterns
- `Mesh` (mesh.py): xy, tri, `node_attrs` (depth; nodal attributes as `f13:<name>[:k]`), boundaries
  (`BoundaryString`), fixed/frozen, geographic flag. Every operator carries `node_attrs` through.
- Server `State` holds the mesh, layers, undo/redo (mesh snapshots, `_push_undo`; on large meshes
  only the changed rows, `gui/localedit.py` and `workarea.py`), view transform
  (`ViewTransform` with any `CRS`), the build pipeline (nests → Domain → size function → constraint sets →
  generation) and the mesh's history (`mesh_history`, `earlier_meshes`; built layers carry `made_from`).
- `Mesh.constraints`: node pairs that must stay element edges, carried by every operator (`derive`), saved beside
  fort.14 / 2dm as `<file>.constraints.txt`.
- Layers: `LineLayer` (parts in lon/lat, closed flags) and `RasterLayer` (windowed `read`, any CRS);
  registered with a role (shoreline, outline, dem, lines, points, bc, prepared, edgefx...).
- New viewer features: a panel (`<details class="acc">`) plus a server method and a route; client uses
  `post()`, `busy()`, `toast()`, `logLine()`, `openBrowser()` (file dialog, `FILE_KINDS` on the server).

### Testing Strategy
- `python -m pytest -q` (541 tests, about 12 minutes). Each feature gets library tests and a `State` (server) test.
- Numerics are checked against references: Snyder's worked examples (projections), an exact copy of
  ADCIRCModules' loop (directional wind roughness), TideFac's published values (tidal factors).
- Viewer checks: headless Chrome through Playwright (`/opt/npm-tools/node_modules/playwright`,
  `--use-angle=swiftshader`), waiting for `window.__ready`; no page errors allowed.
  `tests/test_gui_browser.py` serves a `State` on a free port and runs `tests/browser/<part>.js` through
  `tests/browser/harness.js` (page errors fail the test; FAIL_SHOT=path saves a screenshot on failure).
  `docs/tools/ecgc_screenshots.js` retakes the guide's pictures on the ECGC example.
- CI: `.github/workflows/tests.yml` (Ubuntu 3.9 and 3.13, macOS, Windows; without browser checks). Look at its result after a push:
  `gh api repos/krober10nd/OceanMeshStudio/commits/<sha>/check-runs`. A run here is one platform only.

### Git Workflow
- `main` is protected (ruleset: pull request with code-owner approval; Keith bypasses as admin;
  `.github/CODEOWNERS` = @krober10nd). Work on a feature branch from `main` and merge by pull request.
- Commits authored "Keith Roberts <krober10nd@users.noreply.github.com>". One commit per feature with tests
  and guide text. Releases are made by Keith on the GitHub release page (not possible from Claude sessions).
- Spec-driven: changes are proposed in `openspec/changes/<id>/` before building (see `openspec/AGENTS.md`); a batch of
  related requests is one change with lettered parts, built in one chat, one commit per part.

## Domain Context
- OceanMesh2D concepts: h0 (minimum element size), nests (multiscale), size functions (distance, feature
  size, wavelength, slope, channels), gradation, Courant limit, high-fidelity constraints, fort.14/13/15.
- Reference example: OceanMesh2D Example 3, US East Coast and Gulf of Mexico (ECGC): 1 km to 50 km outer,
  30 m New York inset; about 113,000 nodes in about 80 s on 2 cores (gradation 0.2). Used for the viewer's pictures.

## Important Constraints
- Dependencies: numpy and scipy only (everything else optional and detected at run time).
- Must handle multi-million-node meshes and global datasets (GSHHS full: 9.3 million points; SRTM15+ 6.5 GB).
- Large-file reading is lazy/windowed; the viewer never loads a whole global raster.

## External Dependencies / Data
- Keith's working folder (Mac): `/Users/keithroberts/projects/working_with_oceanmesh` with `vectors/GSHHS_shp/`,
  `rasters/SRTM15_V2.7.nc` (and `rasters/ecgc_srtm15.npz`, an ECGC window cut for tests and pictures).
- Land-cover tables ship in `oceanmeshstudio/landcover/*.txt`; UTide constituent constants in
  `oceanmeshstudio/data/tide_constants.npz`.
