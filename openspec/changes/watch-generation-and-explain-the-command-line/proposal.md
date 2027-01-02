# Change: See the mesh form, and a command line section one can follow

## Why
Keith, 31 December 2026: an option to see the mesh being made in the viewer, not too expensive for large meshes. And whether the guide explains the command line: it lists the commands, but has no example from start to finish, and leaves out three
commands and many options. "By front" is not the clearest name for how the first points are laid.

## What Changes
- **A. Show the mesh as it forms** (*Generate mesh*, off at first, can be switched during a run): the points on the map after every round, the newest rows in orange; close up the triangles too. At most 250 x 160 points a picture, pictures at most a twentieth of the
  time, the same mesh. *First points: by front* reads *in rows from the shoreline*.
- **B. Guide, section 3**: a walkthrough with the sample harbor, every line of it run by a test; the commands by task in the order of the viewer; the commands and options that were missing. A test fails when a command or an option is not in the guide.
  `oceanmeshstudio sample` writes the project `harbor.om2c` as well, so that the walkthrough needs no viewer. The check's largest Courant number is 0.5 everywhere (`check --dt` and `gui --dt` had 0.7). A file that is there already is said in plain words.

## Impact
- `gui/forming.py` (new), `meshgen.generate(on_points=...)`, `front.fill(show=...)`, the page, guide, front page. No setting or file changes.
