"""Large meshes in tiles by helper programs (change work-in-tiles): the same mesh on any number of cores, nothing to see where tiles met,
fixed points and constraint edges kept, and what the helpers share."""
import os
import tempfile

import numpy as np
import pytest

from oceanmeshstudio import cancel, crew, tiles
from oceanmeshstudio import geodata as G
from oceanmeshstudio import meshgen as MG
from oceanmeshstudio import parallel as par
from oceanmeshstudio import regular as RG
from oceanmeshstudio.crs import CRS
from oceanmeshstudio.domain import Domain, Nest
from oceanmeshstudio.edgefx import SizeOptions, build_size


@pytest.fixture(autouse=True)
def ends():
    was = par._cores
    yield
    par._cores = was
    crew.close()


def layer(name, parts, closed):
    return G.LineLayer(name, "", CRS.geographic(), [np.array(p, float) for p in parts], [closed] * len(parts))


@pytest.fixture(scope="module")
def bay():
    t = np.linspace(0, 2 * np.pi, 400, endpoint=False)
    r = 0.12 * (1 + 0.25 * np.sin(5 * t))
    isle = np.c_[-70 + r * np.cos(t), 40 + r * np.sin(t)]
    box = np.array([[-70.6, 39.6], [-69.4, 39.6], [-69.4, 40.4], [-70.6, 40.4]])
    road = np.array([[-70.5, 39.7], [-70.0, 39.72], [-69.5, 39.7]])
    D = Domain([Nest("bay", [box], [layer("isle", [isle], True)], h0=600, size=SizeOptions(dis=0.08, max_el=3000), constraints=[layer("road", [road], False)])])
    return D, build_size(D)


def test_cuts():
    P = np.random.default_rng(0).normal(size=(20_000, 2)) ** 3                      # crowded in the middle
    w = 0.02 + 0.05 * np.hypot(*P.T)
    for turn in (0, 1, 2):
        got = tiles.cuts(P, 1500, turn, w)
        own = [i[m] for i, _, m in got]
        assert len(got) == 13 and np.array_equal(np.sort(np.concatenate(own)), np.arange(len(P)))    # each point has one tile
        assert max(map(len, own)) < 2 * 1500
        for i, box, m in got:
            d = tiles.away(P, box)
            assert np.array_equal(np.sort(i), np.flatnonzero((d < w) | np.isin(np.arange(len(P)), i[m])))   # and all company near it
    a, b = tiles.cuts(P, 1500, 1), tiles.cuts(P, 1500, 2)
    assert a[0][2] is None and a[0][1] != b[0][1]                                    # cut elsewhere the next time
    same = tiles.cuts(P, 1500, 1)
    assert all(np.array_equal(x[0], y[0]) for x, y in zip(a, same))
    assert len(tiles.cuts(np.zeros((10, 2)), 3)) >= 1                                # all on one place: no endless halving
    Q = np.vstack([np.zeros((900, 2)), np.random.default_rng(1).random((100, 2))])   # most on one place, with company
    for turn in range(6):
        got = tiles.cuts(Q, 50, turn, np.full(1000, 0.1))
        assert all(m.any() for _, _, m in got)
        assert np.array_equal(np.sort(np.concatenate([i[m] for i, _, m in got])), np.arange(1000))


def test_generation_in_tiles(bay, monkeypatch):
    D, S = bay
    whole = MG.generate(D, S, itmax=30, qual_tol=9, init="lattice")
    monkeypatch.setattr(MG, "TILE", 900)
    got, seen, said = [], [], []
    for c in (1, 3):
        par.set_cores(c)
        got.append(MG.generate(D, S, itmax=30, qual_tol=9, init="lattice", on_iteration=lambda *a: seen.append(a), progress=lambda it, n, s: said.append(s)))
    a, b = got
    assert np.array_equal(a.xy, b.xy) and np.array_equal(a.tri, b.tri)               # one core or helpers: the same bits
    assert abs(a.n_nodes / whole.n_nodes - 1) < 0.02 and whole.n_nodes > 3000
    q, w = RG._quality(D.from_lonlat(a.xy), a.tri), RG._quality(D.from_lonlat(whole.xy), whole.tri)
    assert q.min() > 0 and abs(q.mean() - w.mean()) < 0.008
    assert len(a.constraints) == len(whole.constraints) and a.constraint_edges_present().all()
    assert np.array_equal(np.sort(a.xy[a.fixed], axis=0), np.sort(whole.xy[whole.fixed], axis=0))
    its = [s[0] for s in seen[:len(seen) // 2]]
    assert its == [i for i in range(1, 31) if i not in (10, 20)]
    last = seen[-1]
    assert abs(last[1] / a.n_nodes - 1) < 0.02 and abs(last[2] / a.n_elems - 1) < 0.03 and abs(last[3] - q.mean()) < 0.01     # each element counted once
    assert any("merged" in s for s in said)


def test_stopping_in_tiles(bay, monkeypatch):
    D, S = bay
    monkeypatch.setattr(MG, "TILE", 900)
    par.set_cores(2)
    said = []

    def step(it, *a):
        if it == 3:
            cancel.request_finish()
    m = MG.generate(D, S, itmax=60, qual_tol=9, init="lattice", on_iteration=step, progress=lambda i, n, s: said.append(s))
    assert m.n_nodes > 3000 and sum("as asked" in s for s in said) == 1
    said.clear()
    cancel.clear()
    m = MG.generate(D, S, itmax=60, qual_tol=0.5, init="lattice", progress=lambda i, n, s: said.append(s))
    assert sum("stopped at iteration" in s for s in said) == 1                       # good enough


def test_evening_out_in_tiles(bay, monkeypatch):
    D, S = bay
    m = MG.generate(D, S, itmax=30, qual_tol=9, init="lattice")
    P = D.from_lonlat(m.xy)
    whole, f0 = RG.finish(m, D, S, 60)
    monkeypatch.setattr(RG, "TILE", 700)
    got = []
    for c in (1, 3):
        par.set_cores(c)
        got.append(RG.finish(m, D, S, 60))
    (a, f), (b, _) = got
    assert np.array_equal(a.xy, b.xy) and np.array_equal(a.tri, b.tri)
    assert f["six_after"] > f0["six_after"] - 0.015 and f["quality_after"] > f0["quality_after"] - 0.003
    assert a.constraint_edges_present().all() and len(a.constraints) == len(m.constraints)
    q = RG._quality(D.from_lonlat(a.xy), a.tri)
    assert q.min() > 0.2 and np.isclose(np.abs(RG._area(D.from_lonlat(a.xy), a.tri)).sum(), np.abs(RG._area(P, m.tri)).sum(), rtol=2e-3)
    held = m.fixed
    assert {tuple(x) for x in m.xy[held]} <= {tuple(x) for x in a.xy}
    seen = []
    x = RG.regularize_mesh(m, 25, say=lambda *s: seen.append(s[0]))                  # with the mesh's own sizes
    assert seen == [10, 20, 25] and x.info["six_after"] > x.info["six_before"] + 0.1


def test_what_helpers_share(tmp_path, monkeypatch):
    def full(*_):
        raise OSError(28, "No space left on device")
    big = {"a": np.arange(300_000.0), "b": np.zeros((3, 5), np.int8), "c": "text"}
    par.set_cores(3)
    with crew.Shared(big, 5) as s:
        assert os.path.getsize(s.path) > 8 * 300_000
        assert s.each("oceanmeshstudio.crew:shared", [s.ref] * 2)[1]["a"].sum() == big["a"].sum()
        assert crew.shared(s.ref) is big                                             # here it is the thing itself
        path = s.path
    crew.close()
    assert not os.path.exists(path)
    with crew.Shared(lambda: 1, 5) as s:                                             # cannot be sent: done here
        assert s.path is None and s.each("oceanmeshstudio.crew:shared", [s.ref])[0]() == 1
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    monkeypatch.setattr(crew.struct, "pack", full)
    with crew.Shared(big, 5) as s:                                                   # a full disk: done here, nothing left behind
        assert s.path is None and not list(tmp_path.iterdir())
    monkeypatch.undo()
    par.set_cores(1)
    with crew.Shared(big, 5) as s:
        assert s.path is None                                                        # nobody to share it with


def test_the_globe_can_be_shared():
    from oceanmeshstudio.globe import make_domain
    t = np.linspace(0, 2 * np.pi, 60, endpoint=False)
    land = layer("land", [np.c_[20 + 15 * np.cos(t), 10 + 15 * np.sin(t)]], True)
    D = make_domain([Nest("globe", None, [land], h0=300e3, globe=True, size=SizeOptions(dis=0.2, max_el=900e3))])
    S = build_size(D)
    P = D.from_lonlat(np.array([[20.0, 10], [60, 10], [-100, -50], [0, 85]]))
    par.set_cores(2)
    with crew.Shared((D, S), 4, MG._lean) as s:
        assert s.path
        d, z = _look(s, P)
    assert np.allclose(d, D.sdf(P)) and np.allclose(z, S(P))


def _look(s, P):
    ref = (0,) + s.ref[1:]                                                           # as a helper sees it: from the file
    D, S = crew.shared(ref)
    try:
        return D.sdf(P), S(P)
    finally:
        crew._here.clear()


def test_a_tile_whose_flips_do_not_settle(monkeypatch):
    """Then it is triangulated anew in the middle of an iteration, and which triangles are in the water is asked again (New York's shoreline did it)."""
    from oceanmeshstudio import delaunay
    D = Domain([Nest("bay", [np.array([[-70.6, 39.6], [-69.4, 39.6], [-69.4, 40.4], [-70.6, 40.4]])], [layer("isle", [_isle()], True)], h0=400, size=SizeOptions(dis=0.08, max_el=2000))])
    S = build_size(D)
    monkeypatch.setattr(MG, "TILE", 2500)
    real, made = delaunay.KeptDelaunay.__init__, []

    def short(self, p, max_rounds=60, exact=False):
        real(self, p, 2, exact)
        made.append(self)
    with par.using(1):
        monkeypatch.setattr(delaunay.KeptDelaunay, "__init__", short)
        for start in ("random", "front"):
            made.clear()
            m = MG.generate(D, S, itmax=20, init=start, clean=False)
            assert max(t.rebuilds for t in made) > 2 and (m.signed_area() > 0).all()


def _isle(n=600):
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    r = 0.12 * (1 + 0.25 * np.sin(5 * t) + 0.05 * np.sin(37 * t))
    return np.c_[-70 + r * np.cos(t), 40 + r * np.sin(t)]
