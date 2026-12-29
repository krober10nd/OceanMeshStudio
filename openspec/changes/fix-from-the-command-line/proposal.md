# Change: Fix the obvious ones on the command line, and show in the viewer what was done

Status: agreed 2026-12-29 (Keith asked that the fixes be in the command line, to get the obvious ones out of the way before the viewer, and that the viewer show with symbols what was done there); built on `fix-from-the-command-line`, from `courant-fix`.

## Why
- Quality, time step and channels each had a command. Nobody said in which order to run them, and none knew of the others.
- A mesh that came from the command line looked like any other in the viewer: what had been changed, and what had been left and why, was only in the terminal.

## What changes
**A. One command** (`obvious.py`): `fix` does quality, with `--target` the time step, with `--dem` the channels; `--dry-run` only lists; `build --fix` does it for a project. What needs a person is left.
**B. A record** (`changes.py`): `<mesh>.changes.json` beside the mesh, with every place changed or left; also from `timestep --fix` and `conveyance --fix`.
**C. The viewer** (`gui/done.py`): a message on opening, a layer with a sign for every place, a card with before and after and the old edges, and the right tool for what was left.

## Impact
- Specs: `viewer`, `command-line`.
- Code: new `obvious.py`, `changes.py`, `gui/done.py`; `cli.py`, `headless.py`, `io.py` (an old record goes when the mesh is written anew), `gui/batch.py` (tells what it did to each area), `stepfix.py`, `carry.py` (keep their fits), `gui/index.html`.
- `fix` without the new options changes a mesh as before; it now also lists what was left by its place, and writes the record.
- No new dependency.
