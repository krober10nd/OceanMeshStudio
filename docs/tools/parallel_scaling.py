"""How much faster more processor cores make a real mesh: the world ocean, refined into New York's waters.

    python docs/tools/parallel_scaling.py                 the whole test
    python docs/tools/parallel_scaling.py --quick         a small mesh on 1 core and on all, to see that everything works
    python docs/tools/parallel_scaling.py --show FILE     the summary of a results file
    --cores 1,2,4    these numbers of cores    --out FILE    where the results go    --mesh FILE.npz    also keep the mesh
    --anyway         go on although the computer is not ready (on battery, busy, ...)

The mesh is made again and again with different numbers of cores, each time in a new Python program, from the domain to evening out the
connections.  Everything needed is here: numpy, scipy and scaling_shoreline.npz.  Results are written after every run, so a test that was
stopped goes on where it was when the same command is given again.  At the end there is a short summary; the file has the details.

What is measured, and why:
* the seconds of each step, the time each worker process was busy, memory, and a check that the mesh is the same every time;
* how much work this computer does in all with several programs that share nothing.  Laptops have fast and slow cores, and slow down when
  all are busy, so ten cores do not do ten times the work of one whatever the program.  This is the limit to compare with;
* the runs go from most cores to fewest and back, so that a computer that warms up does not favour either end, and after each run the test
  waits until a small piece of work takes as long as it did at the start.

Author: Keith Roberts.
"""
import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):          # one core is to be one core
    os.environ[_k] = "1"

import numpy as np                                                          # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
REST, WINDOW = (30.0, 240.0), 30.0                                         # seconds: least and most between runs, and of the limit
STEPS = ("domain", "sizes", "iterations", "cleaning", "connectivity")
CASES = {"full": {"world": 5000.0, "coast": 1000.0, "new_york": 100.0, "harbor": 35.0, "iterations": 60, "rounds": 60},
         "quick": {"world": 20_000.0, "coast": 3000.0, "new_york": 250.0, "harbor": 100.0, "iterations": 30, "rounds": 30}}


# ----------------------------------------------------------------------------- the mesh
def shorelines():
    from oceanmeshstudio import geodata as G
    z, out = np.load(HERE / "scaling_shoreline.npz"), {}
    for k in ("world", "coast", "new_york"):
        at, steps = np.r_[0, np.cumsum(z[k + "_n"])], z[k]
        parts = [np.cumsum(steps[:, a:b], axis=1, dtype=np.int64).T * 1e-5 for a, b in zip(at, at[1:])]
        out[k] = G.LineLayer(k, "", G.CRS.geographic(), parts, [True] * len(parts))
    return out


def nests(case):
    """The world ocean, the coast from Virginia to Massachusetts, New York's waters, and its harbor and rivers."""
    from oceanmeshstudio.domain import Nest
    from oceanmeshstudio.edgefx import SizeOptions
    L = shorelines()
    box = lambda w, e, s, n: [np.array([(w, s), (e, s), (e, n), (w, n)], float)]
    return [Nest("World ocean", globe=True, shorelines=[L["world"]], h0=case["world"], narrow=1.0, size=SizeOptions(dis=0.15, max_el=5 * case["world"], g=0.15)),
            Nest("Virginia to Massachusetts", outline=box(-76.5, -69.5, 36.8, 42.3), shorelines=[L["coast"]], h0=case["coast"], narrow=1.0,
                 size=SizeOptions(dis=0.12, max_el=10_000.0, g=0.15)),
            Nest("New York", outline=box(-74.36, -73.44, 40.24, 41.16), shorelines=[L["new_york"]], h0=case["new_york"], narrow=1.0, min_area=2e4,
                 size=SizeOptions(dis=0.12, max_el=1500.0, g=0.12), transition={"rate": 0.15}),
            Nest("Harbor and rivers", outline=box(-74.28, -73.60, 40.47, 40.93), shorelines=[L["new_york"]], h0=case["harbor"], narrow=1.0, min_area=5e3,
                 size=SizeOptions(dis=0.15, max_el=600.0, g=0.15), transition={"rate": 0.12})]


def one(case, cores, keep=None):
    """The mesh, made once on so many cores: what the results file says about it."""
    from oceanmeshstudio import crew, globe, meshgen, regular
    from oceanmeshstudio import parallel as par
    from oceanmeshstudio.edgefx import build_size
    N = nests(case)
    clock, work, plain, last = time.perf_counter, [], crew._Helper.do, [0.0]
    t0 = clock()

    def timed(self, name, x):
        a = clock()
        r = plain(self, name, x)
        work.append((self.p.pid, "connectivity" if "regular" in name else "iterations", round(a - t0, 3), round(clock() - t0, 3)))
        return r
    crew._Helper.do = timed

    def note(*_):
        last[0] = clock()
    with par.using(cores):
        at = [clock()]
        D = globe.make_domain(N)
        at.append(clock())
        S = build_size(D)
        at.append(clock())
        m = meshgen.generate(D, S, itmax=case["iterations"], init="lattice", qual_tol=0.99, on_iteration=note)
        at += [last[0], clock()]
        m = regular.finish(m, D, S, case["rounds"])[0]
        at.append(clock())
    crew.close()
    from oceanmeshstudio.quality import element_quality
    if keep:
        np.savez_compressed(keep, xy=m.xy, T=m.tri)
    pid = {p: i for i, p in enumerate(dict.fromkeys(w[0] for w in work))}
    return {"cores": cores, "seconds": round(at[-1] - at[0], 2), "steps": {k: round(b - a, 2) for k, a, b in zip(STEPS, at, at[1:])},
            "start": round(at[0] - t0, 3), "nodes": m.n_nodes, "elements": len(m.tri), "quality": round(float(np.mean(element_quality(m))), 4),
            "mesh": hashlib.sha256(m.xy.tobytes() + m.tri.tobytes()).hexdigest()[:16], "memory_gb": memory_used(),
            "work": [(pid[p], k, a, b) for p, k, a, b in work]}


def memory_used():
    """Most memory this program held, and the largest of its workers (with the file that they share), in GB."""
    try:
        import resource
    except ImportError:
        return None
    unit = 1e9 if sys.platform == "darwin" else 1e6
    return [round(resource.getrusage(w).ru_maxrss / unit, 2) for w in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)]



# ----------------------------------------------------------------------------- what the computer can do
def small_job():
    """A function that makes a mesh of about one tile: the kind of work the workers do, about a second of it."""
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.domain import Domain, Nest
    from oceanmeshstudio.edgefx import SizeOptions, build_size
    from oceanmeshstudio.meshgen import generate
    t = np.linspace(0, 2 * np.pi, 4000)
    r = 0.5 * (1 + 0.15 * np.cos(5 * t) + 0.05 * np.cos(31 * t))
    land = G.LineLayer("land", "", G.CRS.geographic(), [np.c_[-70 + r * np.cos(t), 38 + 0.8 * r * np.sin(t)]], [True])
    D = Domain([Nest("small", outline=[np.array([[-72, 36.5], [-68, 36.5], [-68, 39.5], [-72, 39.5]], float)], shorelines=[land], h0=1300.0,
                     size=SizeOptions(dis=0.06, max_el=8000.0, g=0.15))])
    S = build_size(D)
    return lambda: generate(D, S, itmax=10, init="lattice", qual_tol=1.0)


def load(seconds):
    """One of several programs that share nothing: works until the time is up and says how many jobs it did a second."""
    from oceanmeshstudio import parallel as par
    par.set_cores(1)
    job = small_job()
    job()
    print("ready", flush=True)
    sys.stdin.readline()
    t0, n, t = time.perf_counter(), 0, 0.0
    while t < seconds or n < 2:
        job()
        n, t = n + 1, time.perf_counter() - t0
    print(n / t, flush=True)


def limit(programs, seconds):
    """Jobs a second that so many programs do together."""
    P = [subprocess.Popen([sys.executable, __file__, "--load", str(seconds)], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) for _ in range(programs)]
    try:
        for p in P:
            if p.stdout.readline().strip() != "ready":
                raise SystemExit("a program of the test did not start")
        for p in P:
            p.stdin.write("go\n")
            p.stdin.flush()
        return sum(float(p.stdout.readline()) for p in P)
    finally:
        for p in P:
            p.kill()
            p.wait()


def probe(job, times=3):
    """Seconds of the small job now, on one core (the best of a few)."""
    best = 1e9
    for _ in range(times):
        t = time.perf_counter()
        job()
        best = min(best, time.perf_counter() - t)
    return best


def cool(job, cold):
    """Wait until the small job takes as long as at the start.  Returns (its time at once, its time at the end, seconds waited)."""
    t0, hot = time.perf_counter(), probe(job)
    time.sleep(REST[0])
    now = probe(job)
    while now > 1.04 * cold and time.perf_counter() - t0 < REST[1]:
        time.sleep(min(15.0, REST[0]))
        now = probe(job)
    return round(hot, 4), round(now, 4), round(time.perf_counter() - t0, 1)


def ask(*command):
    try:
        return subprocess.run(command, capture_output=True, text=True, timeout=20).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return ""


def computer():
    """The computer and the software, without anything that names its owner."""
    import scipy

    import oceanmeshstudio
    from oceanmeshstudio import parallel as par
    d = {"system": f"{platform.system()} {platform.release()}", "machine": platform.machine(), "chip": platform.processor(), "cores": par.available(),
         "memory_gb": round((par.memory() or 0) / 2 ** 30), "python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
         "oceanmeshstudio": getattr(oceanmeshstudio, "__version__", "")}
    if sys.platform == "darwin":
        d["system"] = "macOS " + platform.mac_ver()[0]
        d["chip"] = ask("sysctl", "-n", "machdep.cpu.brand_string") or d["chip"]
        d["model"] = ask("sysctl", "-n", "hw.model")
        fast, slow = (ask("sysctl", "-n", f"hw.perflevel{k}.physicalcpu") for k in (0, 1))
        if fast.isdigit() and slow.isdigit():
            d["fast_cores"], d["slow_cores"] = int(fast), int(slow)
    elif sys.platform.startswith("linux"):
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                d["chip"] = line.split(":", 1)[1].strip()
                break
    h = hashlib.sha256()
    for f in sorted((HERE.parents[1] / "oceanmeshstudio").glob("*.py")) + [HERE / "scaling_shoreline.npz"]:
        h.update(f.read_bytes())
    d["code"] = h.hexdigest()[:12]
    return d


def not_ready(case):
    """What would spoil the test: a list of sentences."""
    import shutil
    import tempfile
    out = []
    if sys.platform == "darwin":
        if ask("sysctl", "-n", "sysctl.proc_translated") == "1":
            out.append("This Python is made for Intel processors and runs through a translator. Use one made for Apple silicon.")
        if "Battery Power" in ask("pmset", "-g", "batt"):
            out.append("The computer runs on its battery. Plug it in.")
        if any(v.split()[-1] == "1" for v in ask("pmset", "-g").splitlines() if "lowpowermode" in v):
            out.append("Low Power Mode is on. Turn it off in System Settings, Battery.")
    if hasattr(os, "getloadavg") and os.getloadavg()[0] > 3.0:
        out.append(f"The computer is busy (load {os.getloadavg()[0]:.1f}). Close other programs, or wait a minute if it has just started.")
    if case == "full" and shutil.disk_usage(tempfile.gettempdir()).free < 10e9:
        out.append("Less than 10 GB of disk space are free. The workers share a file of a few GB while they work.")
    return out


# ----------------------------------------------------------------------------- the test
def counts(pc):
    """The numbers of cores to try: 1, 2, 4, ... and all; every second one on a computer with few; the number of fast cores."""
    n = pc["cores"]
    c = {1, n} | {2 ** i for i in range(1, 9) if 2 ** i < n} | ({pc["fast_cores"]} if "fast_cores" in pc else set())
    if n <= 12:
        c |= set(range(2, n, 2))
    return sorted(k for k in c if 1 <= k <= n)


def plan(cores):
    """The runs in order, as (cores, which time): from most to fewest and back."""
    down = sorted(cores, reverse=True)
    return [(c, 1) for c in down] + [(c, 2) for c in down[::-1]]


def write(file, R):
    new = Path(str(file) + ".new")
    new.write_text(json.dumps(R, separators=(",", ":")))
    os.replace(new, file)


def run(args):
    case, pc = "quick" if args.quick else "full", computer()
    file = Path(args.out or f"scaling_{case}.json").resolve()
    R = {"case": case, "sizes": CASES[case], "computer": pc, "runs": []}
    if file.exists():
        old = json.loads(file.read_text())
        if any(old.get(k) != R[k] for k in ("case", "sizes", "computer")):
            raise SystemExit(f"{file} is from another computer, version or case. Move it away, or give another file with --out.")
        R = old
    cores = sorted({int(c) for c in args.cores.split(",")}) if args.cores else [1, pc["cores"]] if args.quick else counts(pc)
    if cores[0] < 1:
        raise SystemExit("the numbers of cores must be 1 or more")
    todo = [(c, k) for c, k in ([(c, 1) for c in cores] if args.quick else plan(cores)) if not any((r["cores"], r["turn"]) == (c, k) for r in R["runs"])]
    print(f"{pc['chip']}, {pc['cores']} cores" + (f" ({pc['fast_cores']} fast, {pc['slow_cores']} slow)" if "fast_cores" in pc else "")
          + f", {pc['memory_gb']} GB, {pc['system']}\nPython {pc['python']}, numpy {pc['numpy']}, OceanMeshStudio {pc['oceanmeshstudio']}")
    if not todo:
        print("\nAll runs are done.")
        return finish(R, file)
    bad = not_ready(case)
    for b in bad:
        print("* " + b)
    if bad and not args.anyway:
        raise SystemExit("\nNot started. Give --anyway to go on all the same.")
    R["warnings"] = sorted(set(R.get("warnings", [])) | set(bad))
    awake = None
    if sys.platform == "darwin":
        awake = subprocess.Popen(["caffeinate", "-i", "-m", "-s", "-w", str(os.getpid())])
    print(f"\n{len(todo)} runs with {', '.join(map(str, cores))} cores. Leave the computer alone, with its lid open. Control-C stops; the same command goes on.\n"
          f"Results: {file}\n", flush=True)
    from oceanmeshstudio import parallel as par
    par.set_cores(1)
    try:
        job = small_job()
        job()
        R.setdefault("cold", round(probe(job, 5), 4))
        for i, (c, k) in enumerate(todo):
            print(f"{time.strftime('%H:%M')}  run {i + 1} of {len(todo)}: {c} core{'s' if c > 1 else ''} ...", end=" ", flush=True)
            top = limit(c, min(5.0, WINDOW) if args.quick else WINDOW)
            p = subprocess.run([sys.executable, __file__, "--one", str(c), "--case", json.dumps(CASES[case])] + (["--mesh", args.mesh] if args.mesh else []),
                               stdout=subprocess.PIPE, text=True)
            if p.returncode:
                raise SystemExit(f"\nThe run failed (code {p.returncode}); the runs before it are kept.")
            r = json.loads(p.stdout.strip().splitlines()[-1])
            last = i == len(todo) - 1
            r.update(turn=k, limit=round(top, 4), when=time.strftime("%H:%M"))
            r["probe"] = [round(probe(job), 4), None, 0] if last or args.quick else None
            print(f"{r['seconds']:.0f} s, {r['nodes']:,} nodes", flush=True)
            R["runs"].append(r)
            write(file, R)
            if r["probe"] is None:
                r["probe"] = cool(job, R["cold"])
                write(file, R)
    except KeyboardInterrupt:
        raise SystemExit("\nStopped. The same command goes on from here.")
    finally:
        if awake:
            awake.terminate()
    finish(R, file)


def finish(R, file):
    print("\n" + summary(R))
    print(f"\nSend the lines above, or better the file, which also has the times of every tile:\n{file}")


# ----------------------------------------------------------------------------- the summary
def table(R):
    """For each number of cores the averages of its runs: seconds, steps, speed against 1 core, the limit, and how busy the workers were."""
    out, by = [], {}
    for r in R["runs"]:
        by.setdefault(r["cores"], []).append(r)
    mean = lambda v: float(np.mean(v))
    for c, runs in sorted(by.items()):
        d = {"cores": c, "times": [r["seconds"] for r in runs], "seconds": mean([r["seconds"] for r in runs]), "limit": mean([r["limit"] for r in runs]),
             "steps": {k: mean([r["steps"][k] for r in runs]) for k in STEPS}, "busy": {}}
        for k in ("iterations", "connectivity"):
            d["busy"][k] = mean([sum(b - a for _, w, a, b in r["work"] if w == k) / c / max(r["steps"][k], 1e-9) for r in runs]) if c > 1 else None
        out.append(d)
    if out and out[0]["cores"] == 1:
        for d in out[::-1]:
            d["speed"], d["limit"] = out[0]["seconds"] / d["seconds"], d["limit"] / out[0]["limit"]
            d["step_speed"] = {k: out[0]["steps"][k] / max(d["steps"][k], 1e-9) for k in STEPS}
    else:                                                                    # nothing to compare with
        for d in out:
            d["speed"] = d["limit"] = float("nan")
    return out


def summary(R):
    """The results in a few lines of plain text."""
    pc, runs, T = R["computer"], R["runs"], table(R)
    if not runs:
        return "no runs yet"
    same = len({r["mesh"] for r in runs}) == 1
    L = [f"OceanMeshStudio scaling test ({R['case']}): {runs[0]['nodes']:,} nodes, {runs[0]['elements']:,} elements, mean quality {runs[0]['quality']:.3f}",
         f"{pc['chip']}, {pc['cores']} cores" + (f" ({pc['fast_cores']} fast + {pc['slow_cores']} slow)" if "fast_cores" in pc else "") + f", {pc['memory_gb']} GB, {pc['system']}, "
         f"Python {pc['python']}, numpy {pc['numpy']}, code {pc['code']}",
         f"mesh {'the same in all runs' if same else 'NOT THE SAME IN ALL RUNS'}: {', '.join(sorted({r['mesh'] for r in runs}))}", "",
         "cores  seconds  speed  limit | domain  sizes  iterations  cleaning  connectivity | workers busy   single runs"]
    for d in T:
        s, b = d["steps"], d["busy"]
        busy = "-" if b["iterations"] is None else f"{100 * b['iterations']:.0f}%, {100 * b['connectivity']:.0f}%"
        L.append(f"{d['cores']:5d}  {d['seconds']:7.1f}  {d['speed']:5.2f}  {d['limit']:5.2f} | {s['domain']:6.1f}  {s['sizes']:5.1f}  {s['iterations']:10.1f}  {s['cleaning']:8.1f}  "
                 f"{s['connectivity']:12.1f} | {busy:12s}   {', '.join(f'{t:.1f}' for t in d['times'])}")
    hot = [r["probe"][0] / R["cold"] for r in runs if r.get("probe")]
    mem = [r["memory_gb"][0] for r in runs if r.get("memory_gb")]
    L += ["", "speed: times as fast as 1 core. limit: the work of so many programs that share nothing, against one of them."]
    if hot:
        L.append(f"small job right after a run: {min(hot):.2f} to {max(hot):.2f} times its time at the start (above 1: slowed down, as when hot)")
    if mem:
        L.append(f"memory of the main program at most {max(mem):.1f} GB")
    return "\n".join(L + ["Note: " + w for w in R.get("warnings", [])])


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--quick", action="store_true")
    a.add_argument("--anyway", action="store_true")
    for k in ("cores", "out", "show", "mesh"):
        a.add_argument("--" + k)
    a.add_argument("--one", type=int, help=argparse.SUPPRESS)                # what the test starts itself
    a.add_argument("--case", help=argparse.SUPPRESS)
    a.add_argument("--load", type=float, help=argparse.SUPPRESS)
    args = a.parse_args(argv)
    if args.show:
        print(summary(json.loads(Path(args.show).read_text())))
    elif args.load or args.one:
        try:
            load(args.load) if args.load else print(json.dumps(one(json.loads(args.case), args.one, args.mesh)))
        except KeyboardInterrupt:
            raise SystemExit(130)
    else:
        run(args)


if __name__ == "__main__":
    main()
