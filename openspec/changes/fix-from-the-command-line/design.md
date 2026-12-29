# Design

- **Quality, time step, channels, in this order.** Four orders were tried on a small mesh (1,672 nodes, a river of 160 m, elements of 90 m). All ended about equal, but the quality step took channel sections more than 10% short of their flow from 12 to 15 of 19.
  Matching the channels last brought them to 3 and kept the time step.
- **A second quality step after the time step was tried and left out**: it improved nothing on two meshes and one place on a third.
- **Obvious means the shoreline stays.** The review rules of the quality step already leave changes of the boundary to a person; so the time step does without removing shoreline nodes here, though the viewer offers it. The bed is not made shallower. Channels where the elevation
  model seems wrong are not matched to it.
- **A target out of reach changes nothing.** Above a fifth of the nodes in the way, mending turned into moving half the mesh for a time step that the shoreline kept from being reached anyway.
- **The record is tied to the file's contents**, by a hash. Numbers of nodes would not tell an edited mesh from the one written.
- **Positions, not node numbers**, so signs stay right through edits, renumbering and another coordinate system.
- **What is left is looked at again** when the mesh changes: quality and time step by the checks themselves; for a channel only the person can say.
- **Signs are filled or hollow**, not only coloured, and larger than issue markers with a white edge, so that they are told apart from those and without colour.
