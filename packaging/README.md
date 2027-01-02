# How a release reaches people

What happens by itself, and what only Keith can do. The workflow is `.github/workflows/release.yml`.

| Where | By itself | Keith |
|---|---|---|
| GitHub | Publishing a release builds the wheel and the source package from its tag, tries them on Windows, macOS and Linux, and attaches them | Publishes the release, tag `v2.0.0`, with the notes from `release-notes-2.0.md` |
| Python Package Index | The same files are sent there, once approved | Sets it up once (below), then approves each version |
| Microsoft Store | The Windows app is built, installed, used and checked as the Store does; it is kept with the run as *windows app* for 90 days | Sets it up once (below), then sends in each version |

The tag has to be `v` and the version in `oceanmeshstudio/__init__.py`. If they differ, the workflow stops, says so, and attaches nothing.

## Once: the Python Package Index
Until all of this is done nothing is sent there, and nothing else is held up.

1. Make an account on <https://pypi.org>, with two-step sign-in.
2. Under *Your projects, Publishing*, add a pending publisher for GitHub: project `oceanmeshstudio`, owner `krober10nd`, repository `OceanMeshStudio`, workflow `release.yml`, environment `pypi`. If the name is taken, this is where it shows. The name is only held once a version is published.
3. On GitHub, *Settings, Environments*: make `pypi`, tick *Required reviewers* and add yourself. Do this before step 4, or versions would go out without asking.
4. On GitHub, *Settings, Secrets and variables, Actions, Variables*: add `PYPI` with the value `on`.

When a release is published, GitHub then asks for approval. A version on the index can be withdrawn but never replaced.

## Once: the Microsoft Store
1. Register as an individual developer at <https://partner.microsoft.com/dashboard> (Microsoft asks for an identity document).
2. Make a new app (MSIX) and reserve the name *OceanMeshStudio*.
3. Under *Product identity* it shows `Package/Identity/Name` and `Package/Identity/Publisher`. Put both in `windows/identity.json`, set `store` to `true`, and commit. They are not secret. Until then the app is made with names for a trial, which the Store does not take.
4. Run the workflow (publishing a release, or *Actions, release files, Run workflow* with its tag), download *windows app* from the run, and send in the `.msix` inside. It is not signed: the Store signs it.
5. Fill in the listing with the texts below. Microsoft asks why the app needs `runFullTrust`: *It is a desktop program that reads and writes the mesh and elevation files that its user chooses, anywhere on the computer, and serves its own page to the browser on the same computer.*

### Texts for the listing
**Short description:** Build and improve coastal ocean meshes for storm surge, tide and circulation models, on a map in your browser.

**Description:** OceanMeshStudio makes the triangular meshes that coastal ocean models run on. Start from a shoreline and an elevation model, say how fine the mesh should be and where, and watch it form on the map. Then check it: element quality, the time step it allows, and whether its channels carry the flow they should. Most problems can be fixed with one button, with each change shown before you keep it. It reads and writes meshes for ADCIRC (Advanced Circulation model), SCHISM (Semi-implicit Cross-scale Hydroscience Integrated System Model), SMS (Surface-water Modeling System) and WAVEWATCH III, and handles meshes of several million nodes. A sample harbor with a short tour is included. Free and open source, under the GNU General Public License.

**Pictures:** `docs/hero.png`, `docs/build_edgefx.png`, `docs/walk_review.png`, `docs/improve_sections.png`, `docs/channels.png`.

**Category:** Developer tools or Education (there is none for science). **Age rating:** the questionnaire has nothing to report. **Privacy:** link to `docs/PRIVACY.md` on GitHub. **Website and support:** the repository and its issues.

### What the Store's checks say
24 checks, none of the required ones failed. One optional one does: Python can start other programs, which computers in "S mode" do not allow for some. OceanMeshStudio only starts copies of its own Python, for work on several cores.

## Once both are there
Put these first in *Install and run* of the README and in section 1 of the guide:

> **Windows:** install *OceanMeshStudio* from the Microsoft Store. Nothing else is needed.
>
> **macOS, and computers where the Store is blocked:** `pip install oceanmeshstudio`, then `oceanmeshstudio`. `pip install --upgrade oceanmeshstudio` gets the next release.

## Making the Windows app by hand
On Windows, with the Windows SDK, Visual Studio's C compiler and `pip install build pillow`:

```
python docs/tools/release_files.py prepare build/source
python -m build --wheel --outdir build/files build/source
python packaging/windows/build.py build/files/oceanmeshstudio-2.0.0-py3-none-any.whl build/windows
python packaging/windows/try_app.py build/windows
```

The last one installs the app with a certificate that it makes and trusts on that computer, so use one where that does not matter. To raise the Python inside, change `PYTHON` and `PYTHON_SHA256` in `windows/build.py`; python.org gives the second in the `.spdx.json` file beside the download.
