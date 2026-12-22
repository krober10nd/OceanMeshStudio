# Design

- **Threads, not processes.** Meshes and grids are shared without copies, and numpy and scipy release Python's lock while they work on arrays.
  Processes would copy gigabytes and start slowly on Windows and macOS. Work made of many small numpy calls gains nothing from threads, so it is
  batched first.
- **The same result.** Pieces have a fixed number of rows (32,768), each writes only its own rows, and nothing is summed across pieces.
- **Triangulation.** Qhull took most of what could not be shared. Tiles of about 40,000 points are triangulated apart. A triangle whose
  circumcircle lies in its tile is final; the few points not surrounded by final ones are triangulated together and fill the gaps. Checked by
  the outline of the final part and Euler's formula, else all points are done at once.
- **Flat triangles on straight sides.** Points on one straight side of the outline give triangles with an area of rounding only, and which way
  round they are is chance. They made the parts not fit for outlines with points along their sides, and the whole triangulation was done as
  well. They are now set aside while the parts are
  fitted together and put back after: points there may move off the line later, and the hull has to stay whole.
- **Memory.** Nests built at the same time are limited to a part of the computer's memory.
- **Measured (2 cores).** 351,000 nodes: 80 s before, 61 s on 1 core, 43 s on 2. 142,000 nodes: 35, 29 and 23 s.

## Evening out (part D)
- **Why not smooth more.** An irregular node (five or seven neighbours) can only go away together with others. Smoothing and single flips stop
  at about 72% nodes with six neighbours. Small random trials on patches of four rings, kept when better, reach 88 to 91%.
- **Kept only when better.** The score adds up neighbours, quality, steps in area above 0.40 and the number of elements against the sizes. A trial
  may not add elements with all nodes on the boundary, nor leave a boundary node with fewer than three neighbours.
- **The same for any number of cores.** Patches never overlap; they are handled in fixed groups of 250, each with its own seed.
- **The boundary.** Area steps left over sat along the shoreline, where spacing did not follow the sizes. Nodes slide on the domain's own
  boundary, corners stay. Turn about with the trials, three times.
- **Elements in a different order.** `workarea.put_back` recognised elements by their three node numbers only. New nodes take the numbers of
  removed ones, so a new element could match an old one that goes round the other way and keep its row, turned over. The direction is now
  compared too.
