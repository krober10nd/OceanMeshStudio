# Design

- **Moving first, because it costs least.** On the sample harbor (10,847 nodes) 42 places in the way of 1.25 times the time step were mended by moving 133 nodes, with none removed. At one place of a coarser mesh of the same harbor (1,672 nodes) moving cost its channel 1.5% of the flow, removing a node 25%.
- **One smooth problem for all free nodes of a region**: how much edges are too short, how much elements are worse than they were (or than 0.6), a floor for the quality that outweighs both, and how far nodes go. Solved with L-BFGS and exact gradients: hundredths of a second for a usual place.
- **No farther than half an edge** from where a node was, or many nodes creep a long way where removing one would do. Going farther is tried last, when nothing else is enough.
- **Removing: every way of closing the shortest edge is tried**, each with the nodes round it settled, and the best is kept. With more than 24 short edges, many that do not touch are closed at once, fewer when that spoils an element.
- **Where 40 short edges in a row cannot be helped, it stops**: such a place wants larger elements, and the message says so.
- **The bed is the smoothest rise that is nowhere less than needed** (a screened membrane between bounds), not a bump of a given shape. When the limit keeps one node from the target, the others are raised only for the time step that one allows.
- **Depths of moved nodes come from the mesh as it was**, not from the elevation model: that would undo depths matched to a channel.
- **Flow is compared with the mesh as it is now**, not with the elevation model: the question is what this change costs. The mesh serves as the elevation model of the channel check.
- **Edges are made 0.3% longer than needed**, since positions are rounded when a file is written.
- **Not kept with the project.** A change of the bed is lost when the depths are interpolated again, and the guide says so.
- **Cost**: on a mesh of a million nodes with 60 such places, one place is worked out in under 0.2 s and all of them in 3 s (2 cores).
