# OceanMeshStudio

Build, check and improve coastal ocean meshes in your browser.

Draw a domain, add shorelines and elevation data, build a multiscale mesh with OceanMesh2D-style sizing
functions, then walk through its problem areas and fix them. Everything runs on your own computer; the
only requirements are Python, numpy and scipy.

![Building a mesh](docs/build_nests.png)

## Install

Python 3.9 or newer is needed. From a copy of this repository:

```
pip install .
```

## Run

```
oceanmeshstudio
```

Your browser opens the viewer. Open a mesh (`fort.14`, `.grd`, `.gr3`, `.2dm`) from **File**, or start
building one with **Add data**. Press **?** in the viewer for the keyboard shortcuts.

To start with a mesh: `oceanmeshstudio gui fort.14`.

## Learn more

The [full guide](docs/GUIDE.md) covers every feature, the command line and the Python interface.

## Test

```
pip install ".[test]"
python -m pytest -q
```

## Licence

GPL-3.0-or-later. Keith Roberts.
