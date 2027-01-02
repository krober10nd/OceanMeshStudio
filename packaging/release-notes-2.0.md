## Highlights

- **More regular meshes, in less time:** points are now laid in rows from the shoreline and from your constraint lines, and the spring forces only even out what is left. Small angles are much rarer. Measured on 2 processor cores:

  | Random points, as in 1.8 → rows | Mid-Atlantic Bight | US East and Gulf coasts, New York at 30 m | World ocean |
  |---|---|---|---|
  | Elements with an angle under 30 degrees | 18 → 1 | 39 → 12 | 64 → 13 |
  | Quality of the worst 1% of elements | 0.868 → 0.886 | 0.868 → 0.900 | 0.890 → 0.905 |
  | Time | 17 s → 13 s | 44 s → 33 s | 42 s → 39 s |

  [How OceanMeshStudio makes a mesh](https://github.com/krober10nd/OceanMeshStudio/blob/main/docs/MESHING.md)
- **Constraint lines that meet share nodes**, where one of them used to be cut. Levees, roads and channel beds stay connected. Tested with a million constraint points in a mesh of 3.2 million nodes: every one was kept.
- **Give a channel its flow back:** where the mesh chokes a channel, its depths are fitted to the elevation model and the flow. See and adjust the result on the map before anything changes. Places where the elevation model itself closes a channel, such as a road over a culvert, are marked and can be opened.
- **Make the mesh allow a larger time step:** go to each place that holds it down and see what would change: nodes moved apart, edges flipped, or a node removed. Apply it one place at a time or everywhere at once.
- **For SCHISM too:** SCHISM (Semi-implicit Cross-scale Hydroscience Integrated System Model) needs elements that are not too large for its time step. Say that the mesh is for SCHISM, and the ones that are get refined.
- **Get the obvious problems out of the way first:** `oceanmeshstudio fix fort.14 better.14 --target 2 --dem dem.tif` improves quality, time step and channels in one go. The viewer then shows on the map what was done and what is left for you.
- **Watch the mesh form**, and see what a run is doing: each step with its time, the quality as it rises, and about how long is left. Dock the progress box or put it anywhere.
- **Easier to find your way:** *Improve mesh* has six plain sections in working order, and the time step and Courant number are set in one place. *File* and *Settings and help* are separate menus.

## Also new

- *File, Quit* ends the program and offers to save first.
- The mesh stays in view while you zoom and pan.
- The layer list shows each layer as it is drawn: a line, points, or cells in the map's colors.
- Runs with the packages of Debian 12 and Ubuntu 24.04 or newer, without pip.
- `oceanmeshstudio app` starts the viewer as an app does: one at a time, and it ends by itself ten minutes after its last page is closed.
- The comparison of processor cores offers a larger test on computers with 4 cores and 4 GB of memory, or more.
- The guide has a first run on the command line from start to finish, and lists every command.

## Changed from 1.8

- **The same design gives a different mesh**, with 2 to 16% more nodes in our tests. For the earlier way, choose *first points: at random* under *Generate mesh* and *lines that meet: are kept apart* under *Constraints*, or `--set start=random --set lines=apart` on the command line.
- **Generation stops when more than half of the constraints would be lost**, by length, and the earlier mesh stays. The limit can be changed.
- Lines that end at the shoreline stop where there is room for one more element.
- The largest Courant number starts at 0.5 everywhere. `check --dt` and `gui --dt` used 0.7.
- Removing nodes for the time step smooths only their surroundings, not the whole mesh.
- *Start over* is now *New project*.
- scipy 1.10 is new enough (it was 1.12).

## Fixed

- Unticking *include the mesh* when saving a project had no effect.
- A rare crash while generating large meshes, when a tile was triangulated again in the middle of an iteration.
- In narrow windows, *Add data* fell off the edge of the top bar.

## Good to know

- Tested on Windows, macOS and Linux. The viewer has been tested in Chrome only.
- Speed has not been measured on more than 4 processor cores.
- Refining for SCHISM has been tested on small made-up meshes, and not yet in a run of the model.
- Remeshing part of an open mesh still starts from random points.

## Install

```
pip install https://github.com/krober10nd/OceanMeshStudio/releases/download/v2.0.0/oceanmeshstudio-2.0.0-py3-none-any.whl
oceanmeshstudio
```

You need Python 3.9 or newer; numpy and scipy are installed for you. On Debian and Ubuntu you can do [without pip](https://github.com/krober10nd/OceanMeshStudio#install-and-run).
