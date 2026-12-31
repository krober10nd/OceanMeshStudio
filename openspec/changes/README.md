# Open changes

- `run-on-debian-packages`: built on `run-on-debian-packages` (from `main`), waiting for review; left: a Debian package.
- `fix-from-the-command-line`: built on `fix-from-the-command-line` (from `courant-fix`), waiting for review; left: a real mesh.
- `mend-the-time-step`: built on `courant-fix` (from `channels-carry`), waiting for review; left: a real mesh.
- `match-mesh-to-channels`: built on `channels-carry` (from `main`), waiting for review; left: a real mesh with a 10 m elevation model.
- `add-glass-look-and-motion`: built on `dev-glass-look` (from `main`), waiting for review; left: Safari, Firefox and Edge by hand, and new pictures.
- `work-in-tiles`: merged by pull request #5; to be folded into the specs and archived.
- `publish-each-release`: agreed; to be built after `run-on-debian-packages` is merged.

Add one folder per change (see ../AGENTS.md); finished ones move to archive/.

## Left to check from finished changes
These need Keith's computer or data and hold nothing up:
- *Compare on this computer* and *Fix the obvious ones* on more than 2 cores, and on Windows with its security software;
- timings on his own mesh of about 5 million nodes;
- the whole-globe Example 7 with GSHHS and SRTM15+;
- a short ADCIRC run that reads a fort.15 and fort.20 with river discharge;
- weirs against the 2019 paper (the OceanMesh2D code was followed).
