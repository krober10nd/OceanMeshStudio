# Design

## Build from the command line
- **The page's own request is saved in the project** and sent through the same server code (`State`), so there is no second version of the rules that
  turn settings into a build. That is what makes the mesh the same.
- **Projects keep drawn lines and constraint sets exactly.** They were rounded to 10 decimals, which was enough to give another mesh (5,127 nodes for 5,162).
- **`--set` names a nest** (by name or number) or `all`. A plain `h0=30` is accepted only for a project with one nest, because giving every nest the same
  smallest size is almost never meant. `--scale` multiplies every size, for resolution studies.
- **Everything that can be wrong is said before the work starts**: files that are missing, a setting that does not exist, an output that is there already.
- **Constraint sets edited by hand** are used as they are, unless sizes are changed: then they are made again, and it says so.

## Transect
- **The mesh's profile is exact**: the line is cut with every element it crosses, so there is a point at each edge and the profile is what the model sees.
- **Flow area** is the area below a water level (0 m unless given), over the part where both the mesh and the elevation model have values.

## Dropped files
- A browser gives a page a dropped file's name, size, date and contents, never its folder. The file is therefore looked for where files were last chosen and
  in the usual folders; the one with the same name, size and date is used in place. Only when it is not found are the contents copied, to
  `OceanMeshStudio files` in the home folder, and the message says so.
- The copy is only accepted from the viewer's own page (a header that other web sites cannot send), and only for the kinds of file the viewer opens.
