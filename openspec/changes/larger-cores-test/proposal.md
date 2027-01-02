# Change: A larger cores test, where the computer suits it

## Why
Keith, 1 January 2027: the cores test should scale up when it finds enough hardware, with the standard test as the default. The standard mesh of about 117,000 nodes cannot keep many cores busy: on 2 cores it gained 1.14 times, one of 386,000 nodes 1.4 to 1.6 times.

## What Changes
- With 4 cores and 4 GB of memory, or more, *Processor cores* and `oceanmeshstudio cores` offer a larger test and say how large it is and how long it takes. It runs only when asked for (*Larger test*, `cores --larger`).
- Its size goes by the computer: about 100,000 nodes for each core, at most 1.5 million, in at most six tenths of the memory.

## Impact
- `speed.py` (`larger`, `compare`), `cli.py`, `State.cores`, the page. The standard test is unchanged, but it warms up with all cores.
