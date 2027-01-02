# Change: The mesh stays in view while zooming

## Why
Keith, 1 January 2027: when zooming in and out, the triangles are sometimes not there right away; and the headings in the two menus are smaller than what they head. While the view moved, a picture of the old view was moved along, for meshes of any size. Zooming out from 8 times the scale left up to 99% of the mesh in view blank until 0.16 seconds after the last scroll.

## What Changes
- The viewer measures how long its picture takes, until the graphics card is done. Up to 20 milliseconds it is drawn in every frame, up to 150 several times a second, and beyond that when the view rests or much of it is bare (up to 600).
- The last wider picture is kept and fills in what comes into view. It is dropped when the mesh or the layers change.
- Headings in the menus are as large as their items.
- The smoothing buffer is shared by the pictures, and both are freed when the window changes size (they were not).

## Impact
- The page only (`drawAgain`, `timeScene`, `blitScene`).
