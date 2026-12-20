# Change: Constraints apply only in their nest; constraint panel fits

Status: built 2026-12-19 on `dev-v1.5` (part of 1.5.0), at Keith's request.

## Why
* A constraint layer was attached to the finest nest containing its centre, then every resampled point the domain
  allowed was kept, so a large layer (a national shoreline) was enforced across the whole domain and resampled at
  the nest's h0 along all of its length (221,810 points in Keith's case).
* The constraint panel's table ran past the panel's edge (long layer names, unformatted numbers).

## What Changes
* Each nest ticks its constraint layers (as shorelines). A constraint is enforced only where its nest decides the
  domain (inside the nest's outline and outside finer nests): resampled points elsewhere are left out first, as
  "outside its nest", and are not drawn. Lines are cut to the nest's surroundings before resampling, so a large
  layer costs only what lies near the nest. Default: the finest nest whose outline holds the layer's centre, else the
  outer nest. Projects without the assignment keep the old rule (the finest nest containing the centre) and are
  now clipped to it.
* The panel's table: one row with the layer name (wrapping) and which nests use it, then the counts with thousands
  separators, in columns that fit; counts in the legend keep to one line each.

## Impact
* Specs: `mesh-generation` (Constraints kept and dropped).
* Code: `constraints.py`, `gui/server.py`, `gui/index.html`; tests; guide.
