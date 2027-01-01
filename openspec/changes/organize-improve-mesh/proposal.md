# Change: Improve mesh in plain sections

## Why
Keith, 31 December 2026: the *Improve mesh* panel needs clear sections. A title should not be a question or catchy, but plain, practical and obvious. After the issues are fixed a Courant number has to be set, and that was far down the panel.
The Courant number was set in three places (*Checks and thresholds*, *Time step*, *Mesh operations*), with 0.7 in one and 0.5 in the others.

## What Changes
- Six sections in working order: **Mesh quality**, **Depths and heights**, **Time step and channels**, **Model input**, **Remesh and merge**, **Checks and reports**.
- **Time step and Courant number** is the only place where both are set. It says whether the mesh passes, also in its title when closed. The limit starts at 0.5.
- While the depths or, after them, the time step are missing, *Flagged issues* says so, with a button that opens the place. (A new mesh asked for a time step before it had depths.)
- Plain titles: *Fix the issues, worst first* is now *Flagged issues*; *What the channels carry*: *Channel conveyance*; *Mesh operations*: *Remesh or extract an area*; *Checks and thresholds*: *Check limits*; *Detailed statistics*: *Statistics*; the
  heading *Can the mesh be relied on?* is gone.

## Impact
- Viewer, guide, front page, quality report. Nothing in the library, the command line or saved projects changes; no tool is removed.
