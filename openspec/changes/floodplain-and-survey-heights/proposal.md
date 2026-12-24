# Change: The floodplain as it is meshed in practice, and crests from surveys

Status: asked for by Keith 2026-12-24; built on `heights-from-points`, on top of `trust-in-the-mesh`.

## Why
- With a floodplain, the edge of the mesh on land counted as shoreline and was refined. Nobody wants that: the resolution belongs at the shoreline and to what guides the flood.
- All ground below the elevation was meshed, connected or not. In practice the floodplain is what a flood fill from a seed reaches, so that only hydraulically connected ground is in the mesh.
- Many users have a floodplain boundary already and could not use it.
- Over land the largest element is much smaller than at sea (typically 150 m). That needed ranges by elevation typed as text.
- A weir had one crest height. Real crests come from surveys: x, y, height along the levee.
- The transect button's picture (a mountain) said little, and the tools that check a mesh were scattered.

## What changes
**A. Heights from points.** An xyz file gives weir crests, or nodes along a feature, their heights; kept with the project and set again after generation and depths.
**B. Over land.** A bathtub fill from the open water, both sides of weirs and seeds; or a drawn boundary; sizes by the shoreline only; largest size over land. The sample harbor follows.
**C. Viewer.** The transect button shows a line. Channels, time step and quality report stand together under *Can the mesh be relied on?*

## Impact
- Specs: `sizing-and-domain`, `viewer`. Code: new `heights.py`, `gui/surveyed.py`; `domain.py` (`Nest.seeds`, `Nest.flood_area`, `_flood`), `edgefx.py` (`max_el_land`, `land_from`), `gui`. Command `heights`.
- **Meshes with a floodplain change**: coarser along the contour, and without low ground that is not connected. To refine along the contour as before, give it as a feature.
- No new dependency.
