"""Makes scaling_shoreline.npz, the shorelines of parallel_scaling.py, so that the test needs no downloads.

    python docs/tools/scaling_shoreline.py SOURCES new_york.shp coast.shp

world     GSHHS, full resolution (Wessel and Smith 1996; matplotlib/basemap: gshhs_f.dat, gshhsmeta_f.dat), land over 20 square km and
          the ice front of Antarctica, thinned to 800 m, which is well under the smallest element of the world nest
coast     the US coast (NOAA) and new_york (New York City, New York State, NOAA), as parallel_shoreline.py makes them

Kept as whole steps of 0.00001 degrees (about a metre).

Author: Keith Roberts.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from oceanmeshstudio import geodata as G                                    # noqa: E402

STEP = 1e-5


def thin(p, tol):
    """The ring without the points that lie closer than tol (metres) to the line through those kept (Douglas and Peucker)."""
    q = p * np.array([111_195.0 * max(0.05, np.cos(np.radians(p[:, 1].mean()))), 111_195.0])
    keep = np.zeros(len(p), bool)
    far = int(np.argmax(((q - q[0]) ** 2).sum(1)))
    keep[[0, far, len(p) - 1]] = True
    todo = [(0, far), (far, len(p) - 1)]
    while todo:
        a, b = todo.pop()
        if b - a < 2:
            continue
        d, r = q[b] - q[a], q[a + 1:b] - q[a]
        n = d @ d
        t = np.clip(r @ d / n, 0, 1)[:, None] if n else 0.0
        e = ((r - t * d) ** 2).sum(1)
        k = int(np.argmax(e))
        if e[k] > tol * tol:
            keep[a + 1 + k] = True
            todo += [(a, a + 1 + k), (a + 1 + k, b)]
    return p[keep]


def world(src):
    f = next(Path(src).glob("**/gshhs_f.dat"))
    raw, out = np.memmap(f, "<f4", "r"), []
    for row in (f.parent / "gshhsmeta_f.dat").read_text().splitlines():
        v = row.split()
        if v[0] in "15" and float(v[1]) > 20.0:                              # 1: land, 5: Antarctica with its ice
            p = np.array(raw[int(v[5]) // 4:(int(v[5]) + int(v[6])) // 4], float).reshape(-1, 2)
            p = thin(p, 800.0)
            if len(p) > 3:
                out.append(p)
    return out


def pack(rings):
    q = [np.round(np.asarray(r) / STEP).astype(np.int32) for r in rings]
    q = [r[np.r_[True, (np.diff(r, axis=0) != 0).any(1)]] for r in q]
    return np.vstack([np.vstack([r[:1], np.diff(r, axis=0)]) for r in q]).T, np.array([len(r) for r in q], np.int32)     # steps pack smaller


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    kinds = {"world": world(sys.argv[1])}
    for name, f in (("new_york", sys.argv[2]), ("coast", sys.argv[3])):
        kinds[name] = [p for p in G.load_layer(f).parts]
    out = {}
    for k, r in kinds.items():
        out[k], out[k + "_n"] = pack(r)
        print(k, len(r), "rings,", sum(map(len, r)), "points")
    f = Path(__file__).with_name("scaling_shoreline.npz")
    np.savez_compressed(f, **out)
    print(f.name, round(f.stat().st_size / 1e6, 2), "MB")
