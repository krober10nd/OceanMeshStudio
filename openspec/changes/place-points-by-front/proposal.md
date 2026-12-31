# Change: Place points by a front, then forces, then repair

Status: revised 2026-12-31 after Keith's answers and a comparison with JIGSAW and Triangle, agreed by Keith the same day. Being built on `place-points-by-front`, from `main`.

## Why
- Generation starts from scattered points. The force iterations move them but hardly change which nodes are neighbours, so about 70% of interior nodes end with six neighbours, whatever the number of iterations.
- *Evening out the connections* repairs this by many small trials. It takes about half of the time of a large mesh and ends at 85 to 87%.
- Nodes reach the shoreline only by being pushed over it and put back, which leaves thin elements there.
- Points laid down row by row from shorelines and constraints start out regular. In trials this gave better meshes on every domain, in less time on all but a small globe (`design.md`).

## What Keith asked for
1. The front is the default. More nodes than now are fine, also the 8% and 13% of the trials.
2. A hybrid of the two methods, front and forces, everywhere, the whole globe included.
3. The parallel algorithm stays: tiles, helper programs, the same mesh on any number of cores.
4. Constraints are kept, also millions of points and edges, with good elements beside them.
5. More than MESH2D: the most reliable and accurate triangles that all the techniques at hand can give together.
6. It works with the signed distance, the geometry model and the size functions as they are.
7. Generation goes on when constraints are lost, with a warning, and stops only when more than half are not kept. This goes by the length of the lines: a stretch is kept when it lies within half an element of a constraint edge of the mesh. Stretches dropped when the constraint set is built count as not kept. Single points, which have no length, go by number.
8. The refined algorithms of MESH2D, JIGSAW and Triangle, where they help.
9. Constraint lines that meet or run close share nodes by default. A line may then lie up to about 0.8 of an element from where it was drawn, only where it runs that close to another line; today such stretches are dropped. Cutting lines apart stays as a setting.

## What changes
Generation becomes a chain. Each step does what it is best at and leaves the constraints alone.

| Step | From | What it does |
|---|---|---|
| 1. Boundary nodes | OceanMesh2D's constraint resampling | Spaces nodes along shorelines, leaves out crowded ones |
| 2. Front | Frontal-Delaunay (Rebay, Engwirda) | Fills the water in rows, from shorelines and from both sides of constraint lines |
| 3. Forces | DistMesh, as now | Smooths the seams where fronts meet; far fewer iterations |
| 4. Evening out | As now, with a shortest edge after JIGSAW's example | Mends five and seven neighbours without making short edges |
| 5. Worst first | The hill climb of *Improve*, as now; JIGSAW has a like one | Works on the poorest elements left, and says what it could not mend |

**A. Boundary nodes** along the domain's edge, before anything else.
**B. The front, in tiles**, with SeismicMesh's division of work: each tile gets the piece of the front in its box and a halo of its neighbours' points.
**C. Constraints**: fixed from the first step on, a source of fronts, and checked against every new point.
**D. The chain**: forces start from the front and stop sooner; evening out follows; the worst-first step becomes part of generation.
**E. Viewer, command line, guide.** The random start stays as a setting for one release.
**F. Constraint lines that meet or run close share nodes** instead of being cut apart, and the 50% rule.
**G. Exact arithmetic where it is needed**, after Triangle: which side of an edge or circle a node is on is worked out exactly when rounding could decide it.

## Impact
- Specs: `mesh-generation`, `constraints`.
- Code: new `front.py`; `delaunay.py` (`insert`), `meshgen.py` (start, stop rule, last step), `speed.py`, `headless.py`, `cli.py`, `gui/server.py`, `gui/index.html`. `constraints.py` (lines that share nodes, what is kept); `regular.py` (shortest edge). **No change** to `domain.py`, `edgefx.py`, `weirs.py` or `globe.py`'s distances and sizes.
- **Every mesh comes out different** from the one version 1.8 makes of the same project.
- **More nodes**: 2 to 4% on most trials, 8% on the sample harbor, 13% on a small globe. Today's meshes are a little coarser than the size function asks for; these follow it.
- No new dependency; numpy and scipy only. No code of MESH2D, JIGSAW or Triangle, whose licences do not allow it here.

## Not in this change
- Evening out only at seams, and aimed repairs of five and seven neighbours.
- A guarantee on the smallest angle (see *Size only, never shape* in `design.md`).
