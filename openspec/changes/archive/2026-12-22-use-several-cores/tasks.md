# Tasks

## A. Building
- [x] A1 `parallel.py`: pieces of a fixed size on threads; errors and Stop come through; work inside work shares its cores
- [x] A2 Triangulation in tiles, equal to the whole one; distances, sizes, joining of nests, forces and quality in pieces
- [x] A3 Setting: File menu, Generate step, `--cores`, `set_cores`, environment variable; kept for later sessions; comparison on this computer
- [x] A4 Tests: the same mesh on 1, 2 and 5 cores; tiles against the whole triangulation, with straight sides and clusters
- [ ] A5 Keith: the comparison on a computer with more cores

## B. Large meshes
- [x] B1 Measured at 4.6 million nodes; edge tables by counting, checks and colour fields in pieces, the same to the last bit
- [x] B2 `numtext.py`: fort.14 read and written many numbers at a time; the same doubles and the same bytes
- [x] B3 Depths onto the mesh: element boxes of the nodes and bilinear look-ups in pieces
- [x] B4 Stop never breaks into putting a mesh in place or writing a file (`cancel.unbroken`)

## C. Improve
- [x] C1 Node-by-node smoothers try all places of a node at once: the same meshes, twice as fast on one core
- [x] C2 `crew.py`: helper programs, since threads made this slower (20 s against 11 s)
- [x] C3 *Fix the obvious ones* as rounds of areas that do not touch (`gui/batch.py`), one Undo step each; `oceanmeshstudio fix`
- [x] C4 *Improve* shares its patches out when there are several
- [ ] C5 Keith: a run on a computer with more cores, and on Windows

## D. Better meshes from the generator (the front page's pictures, at Keith's request)
- [x] D1 `regular.py`: small trials about irregular nodes, kept where better; the same result for any number of cores; operator `regularize`
- [x] D2 Nodes along the domain's boundary spaced in step with the sizes (`even_edge`); both after generation, on by default
- [x] D3 Water narrower than a chosen number of h0 left out, per nest, off by default; the shoreline exact elsewhere
- [x] D4 Viewer: light mesh edges on dark fills, elements across 180 degrees at both edges of world maps, no map label over another
- [x] D5 Global domains with every GSHHS polygon: 66 s to 7 s
- [x] D6 Fixed: an area put back into a large mesh could turn elements over, when new nodes got the numbers of an old element
- [x] D7 Pictures of the front page from real data, made by scripts
- [x] D9 Longitude/latitude elements measured on the sphere: checks of a part and of the whole agree on whole-globe meshes
- [x] D10 Patches start with more points, so their elements have the size asked for
- [x] D8 Version number 1.7.0 (1.6 is not released by itself)

## Closing
- [x] Z1 Tests on Windows, macOS and Linux (they had failed on GitHub since 1.5 for the reasons in D9 and D10 and two test-only ones)
- [x] Z2 Deltas folded into `specs/`; archived 2026-12-22 (open items: `openspec/changes/README.md`)
