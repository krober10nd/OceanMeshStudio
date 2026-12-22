# Tasks

## A. Building
- [x] A1 `parallel.py`: pieces of a fixed size on threads; errors and Stop come through; work inside work shares its cores
- [x] A2 Triangulation in tiles, equal to the whole one; distances, sizes, joining of nests, forces and quality in pieces
- [x] A3 Setting: File menu, Generate step, `--cores`, `set_cores`, environment variable; kept for later sessions; comparison on this computer
- [x] A4 Tests: the same mesh on 1, 2 and 5 cores; tiles against the whole triangulation, with straight sides and clusters
- [ ] A5 Keith: the comparison on a computer with more cores

## B. Large meshes
- [ ] B1 Checks, quality fields, opening and elevation at 5 million nodes: measure, then share what takes longest

## C. Improve
- [ ] C1 Problem areas that do not touch, at the same time, with the same result whatever the number of cores

## D. Better meshes from the generator (the front page's pictures, at Keith's request)
- [x] D1 `regular.py`: small trials about irregular nodes, kept where better; the same result for any number of cores; operator `regularize`
- [x] D2 Nodes along the domain's boundary spaced in step with the sizes (`even_edge`); both after generation, on by default
- [x] D3 Water narrower than a chosen number of h0 left out, per nest, off by default; the shoreline exact elsewhere
- [x] D4 Viewer: light mesh edges on dark fills, elements across 180 degrees at both edges of world maps, no map label over another
- [x] D5 Global domains with every GSHHS polygon: 66 s to 7 s
- [x] D6 Fixed: an area put back into a large mesh could turn elements over, when new nodes got the numbers of an old element
- [x] D7 Pictures of the front page from real data, made by scripts
- [x] D8 Version number 1.7.0 (1.6 is not released by itself)
