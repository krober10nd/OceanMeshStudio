# Design

## Channels
- **Finding them without a centre line.** On a grid of elevations every wet cell has a nearest dry cell. Where two neighbouring cells have theirs on opposite sides, the two are banks facing each other, and the line between them
  is the narrowest way across there. No skeleton has to be built or followed.
- **Narrowest first, then spread out**: a section keeps others away by about its own width, so narrow places are never skipped in favour of wide ones beside them.
- **Only where there is mesh** (the middle of the section): a river the mesh leaves out on purpose is no loss.
- **Conveyance, not only area.** Two sections of the same area carry differently; depth^(5/3) over the width is Manning's with the same slope and roughness on both sides.
- **Cells without a value are neither water nor bank**, and a section that meets one is left out.
- The grid has at most 4 million cells; the message says how narrow a channel it can see.

## Time step
- The same Courant number as the check and OceanMesh2D's CalcCFL, turned round. Places are groups of joined nodes, because one short edge flags two.
- **Mending** repeats the existing Courant limit (`bound_courant`): one round leaves new short edges behind, from the smoothing after it. It keeps the round with the fewest nodes in the way.
- The suggested goal is what is left when one node in a thousand is mended.

## Report
- **Made by the library, pictures included** (element at each pixel by the nearest centres, PNG with zlib), so the command line and the viewer give the same page. The viewer adds the map as it is drawn.
- **The settings are recorded when the mesh is generated**, not read from the form when the report is written.
- One file, nothing loaded from elsewhere. Text from the user is escaped. "Draft" and "prepared by" are the user's choice; the tool puts in no name.
