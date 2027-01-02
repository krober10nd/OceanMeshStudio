# Change: A progress box that says more and goes where you want it

## Why
Keith, 31 December 2026: the progress bar should be more sophisticated and say more, and the user should be able to move it, with fixed places where it docks. The same progress stood in three places, each with a line or two.

## What Changes
- **One box**: the steps of a generation with the time each took or will take, a bar divided by them, numbers, and the quality after every iteration with the value at which it stops. Other actions list the stages they have been through.
- **Places**: above the side panel (as before), below the map, or floating. By dragging, with the two places framed meanwhile, or from a button. Docked, it covers nothing: the panel or the map makes room, and the map keeps showing the same place. Remembered in the
  browser; Esc while dragging puts it back.
- The lines under *Generate mesh* that said the same are gone, and the box at the top of the map hides while this one shows.

## Impact
- `gui/steps.py` (new), `progress.py` (the stages before this one), `/api/job` (steps, share, left, curve, cores), the page, guide, front page. `time left` counts the iterations a run usually needs, not the most it may take.
