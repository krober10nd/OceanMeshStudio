# Design

- **One choice of model** (`Thresholds.model`) and not a second limit beside the first: with both on, a mesh would be told to be coarser and finer at once.
- **As the manual's table**: speed √(g·h) without the current, at least 0.1 m of water. It gives the table's sizes to within 3%, and the 250 m the manual's wiki names for dry land at 100 s. The size used there is not defined for a triangle; the longest side is taken, which is the strict reading.
- **Sides, not elements, are measured**: splitting works on sides, so what is measured is what is changed.
- **Halving the worst side of each element, then evening out**, against splitting every element in four: fewer nodes for places just over the limit. Halving alone left nodes with four neighbours (175 warnings on a small slope); the step that evens out connections, on the refined part only, brought them to 7, with a mean
  quality of 0.98.
- **Building asks for 0.7 of the largest side**, because generated sides come out longer and shorter than asked, and because refining ends there too.
- **Channels are matched without keeping a largest time step** for such a model, since it has none. If matching makes the bed shallower, what is then too coarse is refined again.
- **A limit of ten times the nodes**: a time step meant for ADCIRC, a second or so, would refine without end.
- **One smallest Courant number in the size settings**: the older one, with ADCIRC's wave speed, is shown only where a project already has it. On a made-up domain, at 100 s, it left as many elements too coarse for SCHISM as no limit at all (444, against 13).
- **Removing nodes for a Courant number that is too large is not offered** for a model such as SCHISM: it undoes the refining (1,174 nodes to 258 on a small mesh).
