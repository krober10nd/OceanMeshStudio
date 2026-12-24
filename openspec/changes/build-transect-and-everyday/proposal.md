# Change: Projects built from the command line, a transect tool, and four everyday additions

Status: agreed 2026-12-23 (Keith picked them from a list of ideas); built on `build-transect-everyday`, on top of `sample-and-autosave`.

## Why
- The command line can improve a mesh but not make one, so a resolution study or an overnight run means sitting at the viewer.
- Whether a mesh carries a channel, a dune or a levee is not visible from colours on a map. A section through the elevation model and the mesh shows it.
- Small things that take a detour now: adding files, coming back to a project, a picture for a report, returning to the same place.

## What changes
**A. Build from the command line.** `oceanmeshstudio build project.om2c [out.14] [--set harbor.h0=30] [--scale 0.5] [--estimate]` makes the mesh a saved
project describes: domain, sizes, constraints, mesh, then depths and boundaries. The mesh is the same as the viewer's to the last bit.
**B. Transect.** Draw a line: the elevation model and the mesh along it, the element sizes below, and how much of the flow area the mesh keeps. Saved as a table.
**C. Drop files onto the map** to add data, or open a mesh or a project.
**D. Recent files** in the start dialog and under File.
**E. The map as a picture** (PNG) at one to four times the size of the window, with title, colour bar, scale bar and credits.
**F. Saved views**: name a place and return to it; kept in the project.

## Impact
- Specs: `viewer`, `mesh-generation`.
- Code: new `headless.py`, `transect.py`; `gui/server.py`, `gui/index.html`, `cli.py`.
- Projects hold the build's request from now on. One saved by an earlier version has to be opened and saved once before it can be built from the command line.
- No new dependency.
