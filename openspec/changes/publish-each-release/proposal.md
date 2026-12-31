# Change: Publish each release as installable files, and as a Windows app

Status: proposed 2026-12-31, waiting for Keith's agreement; nothing is built yet. On `publish-releases`, from `main`; to be built after `run-on-debian-packages` is merged.

## Why
- The installable file (the wheel) is made and attached to a release by hand: 1.0.0 and 1.7.0 have one, 1.5.0 and 1.8.0 do not.
- `pip install` in the README takes whatever is on `main` that day, not a release.
- On Windows there is no way in without installing Python first, and the `.bat` launcher is flagged as a threat.
- With the Python Package Index (PyPI), `pip install oceanmeshstudio` gives the latest release, and `pip install --upgrade oceanmeshstudio` the next one.

## What changes
**A. Files for each release.** When Keith publishes a release on GitHub, a job builds the wheel and the source package, checks them and attaches them to the release. Nothing else about publishing changes: he still writes the notes and presses the button.
- It stops, with the reason, when the tag and the version in the software differ (tag `v1.9.0`, software `1.8.0`).
- The wheel is installed on Windows, macOS and Linux, and builds the sample harbor there, before it is attached.
- It can also be started by hand for a release that has no files, such as 1.8.0.

**B. The Python Package Index.** The same files go there next, after Keith approves that step on GitHub. No password or key is kept in the repository: PyPI recognises the job itself ("trusted publishing").

**C. A Windows app from the Microsoft Store.** The user finds OceanMeshStudio in the Store, presses *Install*, and starts it from the Start menu. The app holds its own Python, numpy and scipy, so nothing else is needed; it does not touch any other Python on the computer.
- The Store signs the app for free, so Windows shows no warning, and it updates the app by itself.
- The release job builds the package (MSIX) and tries it on Windows: it is installed, started, and builds the sample harbor. Keith sends it to the Store, which checks each version before it appears.
- Opening the app starts the viewer in the browser as now, without a black console window. For that the viewer needs a way to stop, which today is Ctrl+C: **File > Quit**, and, in the app only, stopping by itself 10 minutes after the last page is closed when no work is going on. Unsaved work is kept as it is now (autosave).
- Opening it a second time shows the viewer that is already running rather than starting another.
- `.14`, `.grd`, `.gr3`, `.2dm` and `.om2c` files offer OceanMeshStudio under *Open with*. It does not make itself the default.
- The `.bat` file stays for those who run a copy of the repository.

**D. Instructions.** The README and the guide give one way for each system first: the Store on Windows, apt on Debian and Ubuntu, `pip install oceanmeshstudio` on macOS and everywhere else (also for work computers where the Store is blocked); the line that installs from `main` stays, as the way to try what is not released yet. The apt instructions do not change.

## Found by a trial build of 1.8.0
1. **A wheel built in the usual way does not know its commit.** The version box and debug reports would say "commit unknown". Built from `git archive` it does (tried: `51cafa5`), so the job builds from that.
2. **The README's pictures and links would be broken on PyPI,** because they are relative (`docs/hero.png`). The job writes them out in full, pointing at the release's tag, in its own copy only; the README itself stays as it is.
3. **The version is written in three places** (`pyproject.toml`, `oceanmeshstudio/__init__.py`, `tests/test_workflows.py`). `pyproject.toml` would read it from `__init__.py`, and the test would no longer name a number, which leaves one place to change.

## Why the Store
| Way | Cost | Warning when installing |
|---|---|---|
| **Microsoft Store (proposed)** | free | none |
| Own installer, not signed | free | a strong one, and some workplaces block it |
| Own installer, signed through Microsoft | about 10 dollars a month | until enough people have downloaded it |
| Own installer, signed by SignPath Foundation | free for open source, by application | they say none; the publisher shown is SignPath Foundation, not Keith |

## What Keith needs to do (once)
For B:
1. Have an account on pypi.org, with two-step sign-in.
2. There, under *Publishing*, add a pending publisher: project `oceanmeshstudio`, owner `krober10nd`, repository `OceanMeshStudio`, workflow `release.yml`, environment `pypi`.
3. On GitHub, under *Settings > Environments*, make the environment `pypi` with himself as required reviewer.

For C:
1. Register as an individual developer with Microsoft (free; it asks for a government-issued ID and a selfie).
2. Reserve the name OceanMeshStudio there, and give the job the app's identity it then shows (not a secret).
3. Send in the first version: description, pictures, age rating, a privacy statement (nothing is collected; basemap pictures come from their providers).

The name on PyPI is not held until the first version is published. Whether either name is free has not been confirmed.

## To decide
- **B asks for approval each time** (proposed), or publishes as soon as the checks pass. A version on PyPI can be withdrawn but never replaced, so the extra click is worth it.
- **First version on PyPI:** the next release (proposed), which will ask for scipy 1.10 or newer; or 1.8.0 as it is, with scipy 1.12.
- **Publisher shown in the Store:** "Keith Roberts" (proposed, as in the software).
- **Order:** A, then C, then B (proposed: the Windows app helps the most people); each is its own pull request and can stop there.
- **Files for 1.8.0 on GitHub:** add them by starting the job by hand (proposed), or leave that release alone.

## Not in this change
- conda-forge, a Debian package and a macOS app (Apple asks for a paid membership). A `.deb` could later be built by the same job.

## Impact
- Specs: `installation`, `viewer`.
- Code: new `.github/workflows/release.yml` and `docs/tools/release_files.py`; new `packaging/windows/` (package description, icons, start script); `gui/server.py` and `gui/index.html` (Quit, second start); `pyproject.toml`, `tests/test_workflows.py`, README, guide.
- No new dependency for users; the app is a download of roughly 60 to 80 MB (an estimate, mostly scipy and numpy). The job itself uses `build`, and PyPI's own publishing action.
- Meshes do not change.
