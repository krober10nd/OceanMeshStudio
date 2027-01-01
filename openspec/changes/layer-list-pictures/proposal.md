# Change: Layer pictures that show the kind of data

## Why
Keith, 1 January 2027: in the layer list, vector data should have a line, and everything else a coloured raster icon with the colour map in use. Both had the same small square, and that of elevation models was not in the map's colours.

## What Changes
- Lines have a line in their colour and width; points have dots; grids have coloured cells in the colours the map gives them (elevations, element sizes, a colour for each nest). The mesh has triangles in its current colour map, white when only its edges show.
- The basemap has tiles, and the latitude and longitude lines have lines.

## Impact
- The page; the meshing region's layer says its colours (`tints`). Nothing saved changes.
