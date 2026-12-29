# Change: Match the mesh to its channels

Status: agreed 2026-12-26 (Keith asked for a way to use the channel check, agreed to a region with a fitted surface that he can see and adjust); built on `channels-carry`, from `main`.

## Why
- The channel check says which channels the mesh chokes, but not what to do about it other than build the mesh again.
- Often a small change of depths, or a node or two, gives a channel its flow back.
- The elevation model is sometimes wrong itself: a road over a culvert closes a channel that is open. Matching the mesh to it would copy the mistake.

## What changes
**A. Places where the elevation model seems wrong.** Dry ground across a channel, or a place that carries far less than the channel on both sides. A correction (`Cut`) can be laid over the elevation models; their files are never changed.
**B. Regions and a fitted surface.** The flagged sections of a channel make a region, bank to bank and two widths on at each end. The depths of its wet nodes are fitted together to all cells of the elevation model, the conveyance and
smoothness, fading out at the ends. Nodes are added only where none lies in the channel. The time step is kept unless told otherwise.
**C. The channel view.** One channel with its surroundings: outline, change of depth, bed and cross-sections. The outline, the reach, the weight, the limits, single depths and the correction can be adjusted; Apply, Skip, or all at once.
**D. Kept.** Applied regions and corrections stay with the project and are matched again whenever the mesh takes its depths, also in `oceanmeshstudio build`.

## Impact
- Specs: `viewer`.
- Code: new `carry.py`, `gui/carrying.py`; `conveyance.py` (`Doubt`, `Cut`, `corrected`, `lay`), `channels.py` (`split_sides`), `geodata.py` (corrections only make deeper), `gui/trust.py`, `cli.py`, `headless.py`. `conveyance --fix`, `--open`.
- The check places a few more sections, where a channel is suddenly tight. In the sample harbor 24 instead of 23.
- No new dependency.
