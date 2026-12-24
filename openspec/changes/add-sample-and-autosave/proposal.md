# Change: A sample harbor with a short tour, and autosave

Status: agreed 2026-12-23 (Keith picked both from a list of ideas); built on `sample-and-autosave`.

## Why
- The only example, the US East and Gulf coasts, needs GSHHS and the 6.5 GB SRTM15+ file. Someone who hears of the tool and
  installs it has nothing to try it on.
- A generated mesh is saved by itself, but hand edits, nests, sizes and edited shorelines are not. If the terminal is closed, the
  computer restarts or the program ends, they are lost.

## What changes
**A. Sample harbor.** *Try the sample harbor* in the start dialog (and *File, Sample harbor*) writes a small made-up harbor to a folder
of the user's, sets up two nests and starts a tour. The mesh runs over the land to the 5 m contour, with the shoreline
kept as element edges, and round a hurricane levee, a weir (Keith's requests, 2026-12-23). No download, no internet connection. `oceanmeshstudio sample` writes the same files.

**B. Tour.** A card on the map leads through the nine steps from data to a finished mesh. It points at the button each step needs,
can press it, and goes on by itself when the step is done. It never blocks the viewer.

**C. Autosave.** While there is unsaved work, a copy is kept in the cache folder every 3 minutes (1, 3, 5, 10 or off). It goes away when
the work is saved. If the viewer ended with unsaved work, the next start offers to restore it. `oceanmeshstudio recover` lists what is
kept and writes a mesh from it, for when the viewer will not start.

## Impact
- Specs: `viewer` (Start dialog modified; Sample harbor, Guided tour, Autosave, Restoring unsaved work added), `mesh-io` (Project files
  unchanged; Exact copy of a mesh added).
- Code: new `sample.py`, `recovery.py`, `gui/autosave.py`; `gui/server.py` (the project document made in one place for projects and
  autosave), `gui/index.html`, `cli.py`.
- The start dialog now holds a third way in. The specification said it leads to data and to a mesh "and holds nothing else".
- No new dependency, no data file in the package.
