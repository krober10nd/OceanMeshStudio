# Change: Nest shorelines, constraint clarity and a lighter Build stage

Status: proposed and built 2026-12-19 on `dev-v1.5` (part of 1.5.0), at Keith's request.

## Why
* Every nest received every shoreline layer, so inside a finer nest the outer domain's coarse shoreline was
  joined to the nest's own: the meshing boundary there was the union of both. In OceanMesh2D each nest has its own
  geodata (its own shoreline), and the distance function (dpoly) of the finest nest decides inside it.
* Shoreline smoothing (moving average over n points) did not say how to turn it off; in nests it shifts a
  detailed shoreline and should be off by default.
* The Build stage carries more small text than one person reads.
* The high-fidelity constraint preview showed kept chains and only the points dropped in conflicts; points dropped
  near the boundary or in short pieces did not appear, and the original lines drew underneath, so it was not
  clear which constraints would be in the mesh.
* The generation stopping target (mean minus 3 standard deviations of quality) of 0.75 is low; 0.85 by default.

## What Changes
* **A. Shorelines per nest.** Each nest ticks its own shoreline layers (as it does elevation models). Inside a
  nest only its shorelines (and its outline) shape the domain, so the meshing boundary there follows them alone.
  A shoreline layer is not drawn inside nests that do not use it. Default assignment: a shoreline layer that lies
  inside a finer nest's outline goes to that nest only; any other goes to the outer nest and to nests without a
  shoreline. Older projects (no assignment) keep using every shoreline layer. Smoothing reads "shoreline
  smoothing (points; 0 or 1 = off)", 5 for the outer nest and off for nests 2 and up.
* **B. Constraints.** The preview draws kept constraints (green, with their fixed points) and every dropped piece
  by reason: near the boundary (orange), conflict with another constraint (red), piece too short (grey), with a
  legend and a per-layer table (points kept and dropped for each reason). The original constraint lines are hidden
  while the preview is shown (a tick shows them). After generation, segments that could not be made mesh edges are
  marked.
* **C. Build stage text** shortened to the key facts (controls unchanged; details stay in tooltips and the guide).
  Generation stops at mean minus 3 standard deviations of 0.85 by default.

## Impact
* Specs: `sizing-and-domain` (Multiscale nests), `mesh-generation` (Generate; new Constraints requirement),
  `viewer` (Layers).
* Code: `gui/index.html`, `gui/server.py`, `constraints.py`, `meshgen.py`, `domain.py` (docs only); tests; guide.
* Behaviour: in a project where nests overlap different shoreline layers, nests 2 and up now use only their
  ticked layers. Generation runs longer by default (0.85 target).
