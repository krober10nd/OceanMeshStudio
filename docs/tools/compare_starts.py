"""Compares the two ways to make the first points of a mesh, by front and at random, step by step, with the program's own functions.

    python docs/tools/compare_starts.py [harbor] [island] [finer] [lines] [globe] [--cores 2] [--json out.json]

Every domain is made up and nothing has to be downloaded:
    harbor   the sample harbor of the viewer (oceanmeshstudio.sample)
    island   an island with a crinkled shore in open water, about 48,000 nodes
    finer    the same with half the sizes and more, about 500,000 nodes
    lines    the island with 60 straight constraint lines that cross each other
    globe    the whole ocean around four made-up continents, with three nests and a weir

The steps are those of Generate mesh: the first points with the forces, evening out the connections, and mending the worst elements first.  Print-out: a table in
Markdown.  The numbers in docs/MESHING.md come from here.

Author: Keith Roberts.
"""
import argparse
import json
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "tests")]
from oceanmeshstudio import geodata as G                                    # noqa: E402
from oceanmeshstudio import meshgen as MG                                   # noqa: E402
from oceanmeshstudio import parallel as par                                 # noqa: E402
from oceanmeshstudio import quality as Q                                    # noqa: E402
from oceanmeshstudio import regular as RG                                   # noqa: E402
from oceanmeshstudio import sample                                          # noqa: E402
from oceanmeshstudio.crs import CRS                                         # noqa: E402
from oceanmeshstudio.domain import Domain, Nest                             # noqa: E402
from oceanmeshstudio.edgefx import SizeOptions, build_size                  # noqa: E402
from oceanmeshstudio.pipeline import improve, mend_worst                                # noqa: E402


def layer(name, parts, closed):
    return G.LineLayer(name, "", CRS.geographic(), [np.asarray(p, float) for p in parts], [closed] * len(parts))


def harbor():
    return Domain(sample.nests(sample.write(tempfile.mkdtemp() + "/sample")))


def island(h0=100.0, dis=0.05, largest=600.0, n=2000, lines=()):
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    r = 0.12 * (1 + 0.25 * np.sin(5 * t) + 0.05 * np.sin(37 * t) + 0.02 * np.sin(91 * t))
    more = {"constraints": [layer("lines", lines, False)]} if len(lines) else {}
    return Domain([Nest("bay", [np.array([[-70.6, 39.6], [-69.4, 39.6], [-69.4, 40.4], [-70.6, 40.4]])], [layer("island", [np.c_[-70 + r * np.cos(t), 40 + r * np.sin(t)]], True)],
                        h0=h0, size=SizeOptions(dis=dis, max_el=largest), **more)])


def crossing(n=60, seed=4):
    rng = np.random.default_rng(seed)
    a, w = np.c_[rng.uniform(-70.5, -69.5, n), rng.uniform(39.68, 40.32, n)], rng.uniform(0, 2 * np.pi, n)
    b = a + 0.25 * np.c_[np.cos(w), np.sin(w)]
    b = np.clip(b, [-70.55, 39.65], [-69.45, 40.35])
    return [np.linspace(p, q, 40) for p, q in zip(a, b)]


def globe():
    import test_globe as TG                                                 # (its made-up continents)
    from oceanmeshstudio import globe as GL
    g = TG.nest()

    def fine(name, b, h0, **kw):
        return TG.Nest(name, outline=TG.box(*b), shorelines=g.shorelines, h0=h0, size=SizeOptions(dis=0.2, max_el=400e3, g=0.2), **kw)
    return GL.make_domain([g, fine("shelf", (-48, -25, -30, -5), 50e3), fine("bay", (-45, -18, -38, -10), 20e3, weirs=[(np.array([[-39.6, -13.2], [-38.5, -12.6]]), 3.0, 4e3, 20e3)]),
                           fine("strait", (170, 48, 195, 58), 40e3)])


DOMAINS = {"harbor": harbor, "island": island, "finer": lambda: island(40.0, 0.03, 150.0, 6000), "lines": lambda: island(lines=crossing()), "globe": globe}


def measure(D, S, m):
    """What the tables hold of a mesh; sizes and quality in the plane it was made in."""
    P, t, e = D.from_lonlat(m.xy), m.tri, m.edges
    q = np.abs(MG._quality(P, t))
    a = Q.element_angles(m.derive(P, t, np.arange(len(P)), np.arange(len(t))), P)
    f = np.hypot(*(P[e[:, 0]] - P[e[:, 1]]).T) / S(0.5 * (P[e[:, 0]] + P[e[:, 1]]))
    v = m.valence[~m.boundary_nodes]
    c = m.constraint_edges_present() if m.constraints is not None and len(m.constraints) else np.ones(1, bool)
    return {"nodes": m.n_nodes, "six": float((v == 6).mean()), "steady": float(q.mean() - 3 * q.std()), "worst": float(np.percentile(q, 1)), "smallest": float(a.min()),
            "under30": int((a.min(axis=1) < 30).sum()), "over90": float((a.max(axis=1) > 90).mean()), "short": float((f < 0.7).mean()), "shortest": float(f.min()), "kept": float(c.mean())}


def chain(D, S, start):
    """The steps of Generate mesh with one start: [(step, mesh, seconds, iterations)]."""
    turns, t = [0], time.perf_counter()
    m = MG.generate(D, S, clean=False, init=start, on_iteration=lambda i, *a: turns.append(i))
    out = [("points and forces", m, time.perf_counter() - t, turns[-1])]
    t = time.perf_counter()
    m = RG.finish(m, D, S, short=RG.SHORT if start == "front" else 0.0)[0]
    out.append(("evened out", m, time.perf_counter() - t, 0))
    t = time.perf_counter()
    m = improve(mend_worst(m) if start == "front" else m).mesh
    return out + [("worst first", m, time.perf_counter() - t, 0)]


ROWS = [("Nodes", "nodes", "{:,}"), ("Interior nodes with six neighbours", "six", "{:.1%}"), ("Quality, mean minus 3 standard deviations", "steady", "{:.3f}"),
        ("Quality of the worst 1% of elements", "worst", "{:.3f}"), ("Smallest angle (degrees)", "smallest", "{:.1f}"), ("Elements with an angle under 30 degrees", "under30", "{:,}"),
        ("Elements with an angle over 90 degrees", "over90", "{:.2%}"), ("Edges shorter than 0.7 of the size asked for", "short", "{:.2%}"),
        ("Constraint edges kept", "kept", "{:.2%}"), ("Iterations of the forces", "turns", "{:,}"), ("Time (s)", "time", "{:.1f}")]


def run(name):
    D = DOMAINS[name]()
    S = build_size(D)
    got = {}
    for start in ("random", "front"):
        steps = chain(D, S, start)
        got[start] = [dict(measure(D, S, m), step=s, time=t, turns=n) for s, m, t, n in steps]
        last = got[start][-1]
        last["time"], last["turns"] = sum(x["time"] for x in got[start]), got[start][0]["turns"]
        print(f"  {start}: " + "; ".join(f"{x['step']} six {x['six']:.3f} steady {x['steady']:.3f} under 30 {x['under30']} shortest {x['shortest']:.2f}" for x in got[start]), file=sys.stderr, flush=True)
    return got


def main():
    a = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    a.add_argument("domains", nargs="*", help=", ".join(DOMAINS))
    a.add_argument("--cores", type=int, default=0)
    a.add_argument("--json")
    a = a.parse_args()
    names = a.domains or list(DOMAINS)
    if a.cores:
        par.set_cores(a.cores)
    out = {}
    for n in names:
        print(n, file=sys.stderr, flush=True)
        out[n] = run(n)
        if a.json:
            Path(a.json).write_text(json.dumps(out, indent=1))
    print("| | " + " | ".join(f"{n}: at random | by front" for n in names) + " |")
    print("|---" * (1 + 2 * len(names)) + "|")
    for text, key, how in ROWS:
        print(f"| {text} | " + " | ".join(how.format(out[n][s][-1][key]) for n in names for s in ("random", "front")) + " |")


if __name__ == "__main__":
    main()
