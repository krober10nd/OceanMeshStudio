# Tasks (branch dev-v1.5; one commit per part)

## A. Shorelines per nest
- [x] A.1 `shorelines` per nest (ids) sent with the build; default assignment; old projects use all
- [x] A.2 Nest card ticks shoreline layers; Inputs rows say which nests use a shoreline
- [x] A.3 Shoreline layers not drawn inside nests that do not use them (`/api/layer/display_mask`)
- [x] A.4 Smoothing label with "0 or 1 = off"; default 5 for nest 1, 0 for nests 2+
- [x] A.5 Tests: domain with two nests and two shorelines (boundary from the nest's shoreline only); mask; browser

- [x] A.6 Found: with several shorelines in one nest the land is filled even-odd, so where a coarse and a detailed
  shoreline overlap the land between them became water (both lines were boundary); one shoreline per nest avoids it

## B. Constraints kept and dropped
- [x] B.1 `build_constraints` records each resampled point's fate and source layer; per-layer stats
- [x] B.2 Preview: kept (green) and dropped pieces by reason, legend, per-layer table, originals hidden
- [x] B.3 Generation reports and marks segments that could not be recovered as edges
- [x] B.4 Tests: reasons and per-layer counts; browser

## C. Build stage
- [ ] C.1 Shorter hints and notes in Inputs, Nests, Mesh size, Generate (no control changes)
- [ ] C.2 Stop target 0.85 (viewer, `generate`, server, command line where used)
- [ ] C.3 Guide updated
