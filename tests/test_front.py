"""The first points of a mesh laid by an advancing front: the boundary's nodes, tiles, constraints, and that it is never worse than a random start."""
import math

import numpy as np
import pytest
from scipy.spatial import cKDTree
from test_tiles import layer

import oceanmeshstudio as oms
from oceanmeshstudio import front as FR
from oceanmeshstudio import meshgen as MG
from oceanmeshstudio import parallel as par
from oceanmeshstudio import regular as RG
from oceanmeshstudio import sample
from oceanmeshstudio.constraints import build_constraints
from oceanmeshstudio.domain import Domain, Nest
from oceanmeshstudio.edgefx import SizeOptions, build_size
from oceanmeshstudio.quality import element_quality

BOX = np.array([[-70.6, 39.6], [-69.4, 39.6], [-69.4, 40.4], [-70.6, 40.4]])


def star(n=600, r0=0.12, wild=1.0, at=(-70.0, 40.0)):
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    r = r0 * (1 + 0.25 * np.sin(5 * t) + wild * (0.05 * np.sin(37 * t) + 0.02 * np.sin(91 * t)))
    return np.c_[at[0] + r * np.cos(t), at[1] + r * np.sin(t)]


def bay(shores, h0=400, dis=0.08, max_el=2000, lines=(), **kw):
    extra = dict(constraints=[layer("lines", list(lines), False)]) if len(lines) else {}
    return Domain([Nest("bay", [BOX], [layer("land", list(shores), True)], h0=h0, size=SizeOptions(dis=dis, max_el=max_el), **extra, **kw)])


def facts(D, S, m):
    P = D.from_lonlat(m.xy)
    q = np.abs(MG._quality(P, m.tri))
    a = P[m.tri]
    L = np.stack([np.hypot(*(a[:, (i + 1) % 3] - a[:, (i + 2) % 3]).T) for i in range(3)], 1)
    c = np.stack([(L[:, (i + 1) % 3] ** 2 + L[:, (i + 2) % 3] ** 2 - L[:, i] ** 2) / (2 * L[:, (i + 1) % 3] * L[:, (i + 2) % 3]) for i in range(3)], 1)
    e = m.edges
    f = np.hypot(*(P[e[:, 0]] - P[e[:, 1]]).T) / S(0.5 * (P[e[:, 0]] + P[e[:, 1]]))
    v = m.valence[~m.boundary_nodes]
    return dict(six=float((v == 6).mean()), least=float(q.mean() - 3 * q.std()), worst=float(np.percentile(q, 1)), sharp=int((c.max(axis=1) > math.cos(math.radians(30))).sum()),
                short=float((f < 0.7).mean()), median=float(np.median(f)), shortest=float(f.min()))


@pytest.fixture(scope="module")
def isle():
    D = bay([star()])
    return D, build_size(D)


# ----------------------------------------------------------------------------- choosing, and all points there are
def test_chosen_is_as_if_one_by_one():
    r = np.random.default_rng(0)
    for n in (0, 1, 2, 30, 800):
        X, reach, rank = r.random((n, 2)), r.uniform(0.02, 0.1, n), r.integers(0, 5, n).astype(float)
        got = FR._chosen(X, reach, rank)
        taken = []
        for i in np.lexsort((X[:, 1], X[:, 0], rank)):
            if all(np.hypot(*(X[i] - X[j])) >= min(reach[i], reach[j]) for j in taken):
                taken.append(i)
        near = np.hypot(*(X[:, None] - X[None]).transpose(2, 0, 1)) < np.minimum(reach[:, None], reach[None])
        np.fill_diagonal(near, False)
        assert not near[np.ix_(got, got)].any()                                 # none too near
        assert (got | near[:, got].any(axis=1)).all()                           # and none left out for nothing
        if n <= 30:
            assert sorted(taken) == np.flatnonzero(got).tolist()


def test_points_knows_the_nearest_however_they_came():
    r = np.random.default_rng(1)
    p = r.random((5, 2))
    A = FR._Points(p)
    for k in (1, 40, 3, 700, 2, 2, 0, 90):
        q = r.random((k, 2))
        p = np.vstack([p, q])
        A.add(q)
    x = r.random((300, 2))
    d, i = A.nearest(x)
    assert A.n == len(p) and len(A.trees) < 9 and np.allclose(d, cKDTree(p).query(x)[0]) and np.allclose(np.hypot(*(p[i] - x).T), d)


# ----------------------------------------------------------------------------- the boundary's nodes
def test_first_row_is_spaced_by_the_sizes_and_keeps_corners(isle):
    D, S = isle
    q = FR.first_row(D, S)
    h = S(q)
    d = cKDTree(q).query(q, k=2)[0][:, 1] / h
    assert np.abs(D.sdf(q)).max() < 1e-3 * S.h0 and d.min() >= FR.CROWD * 0.97 and np.percentile(d, 99) < 1.4
    corners = D.A[cKDTree(D.A).query(D.from_lonlat(BOX))[1]]                         # (as the domain has them)
    assert cKDTree(q).query(corners)[0].max() < 1e-3 * S.h0


def test_a_ragged_shoreline_does_not_crowd_its_nodes():
    """Many sharp corners nearer to each other than an element."""
    s = star(3000)
    s = np.array([-70.0, 40.0]) + (s - [-70.0, 40.0]) * np.random.default_rng(0).normal(1, 0.012, (3000, 1))
    D = bay([s])
    S = build_size(D)
    q = FR.first_row(D, S)
    pr = cKDTree(q).query_pairs(FR.CROWD * S.h0 * 0.99, output_type="ndarray")
    mid = 0.5 * (q[pr[:, 0]] + q[pr[:, 1]])
    d = np.hypot(*(q[pr[:, 0]] - q[pr[:, 1]]).T)
    along = np.hypot(*np.diff(D.from_lonlat(np.vstack([s, s[:1]])), axis=0).T).sum() / 400
    assert (np.abs(D.sdf(mid)) > 0.24 * d).all() and len(pr) < 0.15 * len(q) and len(q) < 0.8 * along      # only across water or land


def test_small_island_keeps_three_nodes_and_a_creek_both_banks():
    tiny = star(40, 0.0018, 0, (-70.3, 39.8))                                        # 350 m across, elements of 400 m
    w = 0.0012                                                                       # a creek of 100 m through a square island
    x0, x1, y0, y1 = -70.1, -69.9, 39.95, 40.05
    halves = [np.array([[x0, y0], [-70 - w / 2, y0], [-70 - w / 2, y1], [x0, y1]]), np.array([[-70 + w / 2, y0], [x1, y0], [x1, y1], [-70 + w / 2, y1]])]
    D = bay([tiny] + halves, min_area=0.0, narrow=0.0)
    S = build_size(D)
    q = D.to_lonlat(FR.first_row(D, S))
    assert (np.hypot(q[:, 0] + 70.3, q[:, 1] - 39.8) < 0.003).sum() == 3
    n = [int((np.abs(q[:, 0] + 70 - s * w / 2) < 1e-5).sum()) for s in (-1, 1)]
    want = 0.1 * 111_000 / 400
    assert min(n) > 0.75 * want


def test_a_shoreline_there_twice_gets_one_row():
    """Two nests hold the same coast, drawn a little differently: their lines lie on top of each other."""
    a, b = star(900), star(890, 0.12 + 1e-5)
    inner = np.array([[-70.02, 39.8], [-69.8, 39.8], [-69.8, 40.2], [-70.02, 40.2]])
    D = Domain([Nest("o", [BOX], [layer("a", [a], True)], h0=800, size=SizeOptions(dis=0.1, max_el=4000)),
                Nest("i", [inner], [layer("b", [b], True)], h0=400, size=SizeOptions(dis=0.1, max_el=2000))])
    S = build_size(D)
    q = FR.first_row(D, S)
    d = cKDTree(q).query(q, k=2)[0][:, 1] / S(q)
    assert (d < 0.5).sum() <= 2


# ----------------------------------------------------------------------------- the front
def test_front_is_the_same_on_any_number_of_cores(monkeypatch):
    monkeypatch.setattr(FR, "TILE", 150)
    D = bay([star()], h0=200, dis=0.06, max_el=900)
    S = build_size(D)
    got = []
    for c in (1, 2, 5):
        with par.using(c):
            got.append(FR.fill(D, S))
    (p, f), rest = got[0], got[1:]
    assert f["tiles"] > 3 * f["turns"] and all(np.array_equal(p, q) for q, _ in rest)
    d = cKDTree(p).query(p, k=2)[0][:, 1]
    s = D.sdf(p)
    n = f["boundary"]
    assert (d[n:] >= 0.98 * FR.APART * S(p[n:]) * 0.95).all() and (s[n:] < -0.4 * S(p[n:])).all() and np.abs(s[:n]).max() < 1
    monkeypatch.setattr(FR, "TILE", 10 ** 9)                                         # all in one piece: no seams from the tiles
    one, _ = FR.fill(D, S)
    six = [facts(D, S, MG.generate(D, S, clean=False, itmax=5))["six"]]
    monkeypatch.setattr(FR, "TILE", 150)
    six.append(facts(D, S, MG.generate(D, S, clean=False, itmax=5))["six"])
    assert abs(len(one) - len(p)) < 0.01 * len(one) and abs(six[0] - six[1]) < 0.015


def test_open_coast():
    """About 50,000 nodes, in tiles from the front on."""
    D = bay([star(2000)], h0=100, dis=0.05, max_el=600)
    S = build_size(D)
    m = oms.generate(D, S, clean=False)
    a = facts(D, S, m)
    f, _ = RG.finish(m, D, S, short=RG.SHORT)
    b = facts(D, S, f)
    assert a["six"] > 0.9 and b["six"] > 0.94 and b["least"] > 0.955 and b["worst"] > 0.935 and b["sharp"] == 0 and b["short"] < 1e-4 and 0.95 < b["median"] < 1.05
    assert (f.signed_area() > 0).all() and abs(m.n_nodes / S.estimate_nodes() - 1) < 0.1


def _harbor(tmp_path):
    return Domain(sample.nests(sample.write(str(tmp_path / "s"))))


def _coast(tmp_path):
    from test_parallel import coast
    return Domain([Nest("a", outline=[np.array([[-74, 34.5], [-66, 34.5], [-66, 41.5], [-74, 41.5]])], shorelines=[coast()], h0=4000.0, size=SizeOptions(dis=0.15, max_el=25e3, g=0.15))])


def _lined(tmp_path):
    y = np.linspace(39.65, 40.35, 12)
    x = np.linspace(-70.55, -69.45, 300)
    return bay([star()], lines=[np.c_[x, v + 0.012 * np.sin(40 * x + k)] for k, v in enumerate(y)])


@pytest.mark.parametrize("make", [_harbor, _coast, _lined])
def test_never_worse_than_a_random_start(make, tmp_path):
    D = make(tmp_path)
    S = build_size(D)
    got = {}
    for init in ("random", "front"):
        its = []
        m = MG.generate(D, S, init=init, clean=False, on_iteration=lambda i, *a: its.append(i))
        m, _ = RG.finish(m, D, S, short=RG.SHORT if init == "front" else 0)
        if m.constraints is not None and len(m.constraints):
            assert m.constraint_edges_present().all()
        got[init] = dict(facts(D, S, m), its=its[-1])
    r, f = got["random"], got["front"]
    assert f["six"] > r["six"] and f["least"] > r["least"] and f["worst"] > r["worst"] and f["sharp"] <= r["sharp"] + 1 and f["short"] <= r["short"] and f["its"] < r["its"], got      # (one on the coast with the scipy of Debian 12)


def test_constraint_nodes_stay_and_fronts_start_from_their_lines(tmp_path):
    D = _lined(tmp_path)
    S = build_size(D)
    cs = build_constraints(D, S)
    r = np.random.default_rng(0)
    x = r.uniform(D.A.min(0), D.A.max(0), (400, 2))
    h = S(x)
    ok = (D.sdf(x) < -2 * h) & (cKDTree(cs.points).query(x)[0] > 1.5 * h)
    x, h = x[ok], h[ok]
    x = x[FR._chosen(x, 2 * h, np.arange(len(x)))][:60]                              # and single points
    said = []
    m = MG.generate(D, S, clean=False, constraints=cs, pfix=D.to_lonlat(x), progress=lambda i, n, s: said.append(s))
    m, _ = RG.finish(m, D, S, short=RG.SHORT)
    P = D.from_lonlat(m.xy)
    want = np.vstack([cs.points, x])
    assert m.constraint_edges_present().all() and cKDTree(P).query(want)[0].max() < 1e-6 and int(m.fixed.sum()) == len(want)
    assert any("already edges, 0 recovered" in s for s in said)                      # the circles over them were kept free
    q = element_quality(m)[m.fixed[m.tri].any(axis=1)]
    assert np.percentile(q, 1) > 0.83                                                 # (0.842 to 0.861 when the points move by a millimetre; from a random start 0.76 to 0.79)
    lined = np.r_[np.ones(len(cs.points), bool), np.zeros(len(x), bool)]
    p, _ = FR.fill(D, S, want, lined)
    assert np.array_equal(p[:len(want)], want)


def test_random_and_lattice_starts_are_kept_and_the_front_is_the_default(isle):
    D, S = isle
    a, b, c = (MG.generate(D, S, itmax=8, clean=False, **k) for k in ({}, {"init": "front"}, {"init": "random"}))
    assert np.array_equal(a.xy, b.xy) and np.array_equal(a.tri, b.tri) and a.n_nodes != c.n_nodes


def test_too_many_nodes_is_said(isle):
    D, S = isle
    with pytest.raises(ValueError, match="more than 3,000 nodes"):
        MG.generate(D, S, max_nodes=3000)


def test_stop_now_ends_the_front(isle):
    from oceanmeshstudio import cancel
    D, S = isle
    seen = []

    def on(n):
        seen.append(n)
        cancel.request()
    with pytest.raises(cancel.Cancelled):
        MG.generate(D, S, on_front=on)
    cancel.clear()
    assert len(seen) == 1


def test_the_worst_elements_come_last():
    """Areas round small angles are improved, nothing else is touched, and constraint edges stay."""
    from oceanmeshstudio import quality as Q
    from oceanmeshstudio.pipeline import mend_worst
    from oceanmeshstudio.synthetic import coastal_mesh
    m = coastal_mesh(4000, seed=2)
    a = Q.element_angles(m).min(axis=1)
    r = mend_worst(m)
    b = Q.element_angles(r).min(axis=1)
    assert (a < 30).sum() > 20 and (b < 30).sum() < 0.5 * (a < 30).sum()
    was = {tuple(p) for p in np.round(m.xy, 9).tolist()}
    assert np.mean([tuple(p) in was for p in np.round(r.xy, 9).tolist()]) > 0.6
    even = mend_worst(r)
    assert (Q.element_angles(even).min(axis=1) < 30).sum() <= (b < 30).sum()


def test_corners_of_the_domain_stay():
    """A square corner keeps its node through cleaning, with an edge of its own; loose ends of the shoreline and the outline make one node there."""
    from oceanmeshstudio.issues import find_issues
    from oceanmeshstudio.pipeline import improve, mend_worst, open_corners
    x = np.linspace(-70.10, -69.90, 220)
    land = np.vstack([np.c_[x, 40.052 + 0.012 * np.sin(31.0 * (x + 70))], [[-69.90, 40.2], [-70.10, 40.2]]])
    box = np.array([[-70.08, 39.97], [-69.92, 39.97], [-69.92, 40.1], [-70.08, 40.1]])
    D = Domain([Nest("bay", [box], [layer("land", [land], True)], h0=420.0, size=SizeOptions(dis=0.12, max_el=950.0), window=0, min_area=0.0)])
    S = build_size(D)
    q = FR.first_row(D, S)
    d = cKDTree(q).query(q, k=2)[0][:, 1]
    assert (d > 0.7 * S(q)).all()
    m = oms.generate(D, S, clean=False)
    r = improve(mend_worst(m)).mesh
    for m2 in (open_corners(m), r, oms.generate(D, S)):
        P = D.from_lonlat(m2.xy)
        for c in D.from_lonlat(box[:2]):
            i = int(np.argmin(np.hypot(*(P - c).T)))
            assert np.hypot(*(P[i] - c)) < 0.1 * S(c[None])[0] and (m2.tri == i).any(axis=1).sum() >= 2
        assert (m2.signed_area() > 0).all()
    assert abs(r.signed_area().sum() / m.signed_area().sum() - 1) < 0.004 and find_issues(r).issues["dangling"].count == 0


# -- sizes that differ by a factor of ten thousand in one domain (found with the real world ocean and a harbor of 100 m) ----------------
def _wide():
    import test_globe as TG
    from oceanmeshstudio import globe as GL
    g = TG.nest()
    x, y = -30.0, 25.0                                                                # open water, but for an island of its own
    isle = layer("isle", [star(800, 0.03, at=(x, y)), star(400, 0.008, at=(x + 0.06, y + 0.05))], True)
    return GL.make_domain([g, TG.Nest("harbor", outline=TG.box(x - 0.1, y - 0.1, x + 0.1, y + 0.1), shorelines=[isle], h0=60.0, size=SizeOptions(dis=0.1, max_el=400e3, g=0.1))])


def test_no_point_is_lost_where_sizes_differ_by_thousands():
    """Qhull drops points when a hull far away takes its digits: they are put in one by one, exactly."""
    from oceanmeshstudio import exact
    from oceanmeshstudio.delaunay import KeptDelaunay
    r = np.random.default_rng(2)
    p = np.vstack([5e9 * np.c_[np.cos(np.arange(8)), np.sin(np.arange(8))], 6e7 + 100 * r.uniform(0, 40, (2000, 2))])
    T = KeptDelaunay(p, exact=True)
    lost = len(p) - len(np.unique(T.tri))
    assert lost > 100 and T.whole(p) == 0 and len(np.unique(T.tri)) == len(p)
    assert (exact.side(p, *T.tri.T) > 0).all() and len(T.tri) == 2 * len(p) - 2 - 8


def test_steps_along_a_shore_follow_the_sizes():
    """Not the smallest size of the domain: a coast in mid-ocean would need millions of steps."""
    asked = [0]

    def size(q):
        asked[0] += len(q)
        return np.maximum(100.0, 0.2 * np.hypot(*q.T))
    q, h = FR._in_steps(np.array([[0.0, 0.0], [3e7, 0.0], [3e7, 2e7]]), size, 100.0)
    d = np.hypot(*np.diff(q, axis=0).T)
    assert (d <= FR.FINE * np.minimum(h[1:], h[:-1]) * 1.0001).all() and np.allclose(h, size(q)) and len(q) < 2000 and asked[0] < 20_000


def test_a_harbor_in_the_world_ocean_is_filled():
    D = _wide()
    S = build_size(D)
    q = FR.first_row(D, S)
    F = FR._Front(D, S, q, S(q), np.ones(len(q), bool), np.ones(len(q), bool))
    assert len(np.unique(F.T.tri)) == len(F.p)                                       # all shoreline nodes are in the first triangulation
    p, f = FR.fill(D, S)
    assert f["turns"] < 25
    from oceanmeshstudio.delaunay import triangulate
    t = triangulate(p)
    t = t[D.sdf(p[t].mean(axis=1)) < -1e-3 * S.h0]
    c, r = FR._circles(p, t)
    big = r * math.sqrt(3) > FR.LARGE * S(p[t].reshape(-1, 2)).reshape(-1, 3).mean(axis=1)
    c = c[big]
    room = (D.sdf(c) < -FR.SHORE * S(c)) & (cKDTree(p).query(c)[0] > FR.APART * S(c))                 # only the circles over the shore's edges keep some open
    assert room.sum() < 0.015 * len(t)
    a = p[t]
    u, v, c = a[:, 1] - a[:, 0], a[:, 2] - a[:, 0], a.mean(axis=1)
    edge = np.sqrt(np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]) * 2 / math.sqrt(3))
    far = np.hypot(*(c - D.from_lonlat(np.array([[-30.0, 25.0]]))[0]).T)
    for lo, hi in ((0, 2e4), (2e4, 1e5), (1e5, 1e6), (1e6, 1e10)):                       # from the harbor to the far ocean the sizes asked for (a random start leaves
        s = (far >= lo) & (far < hi)                                                       # elements of a quarter of them round the harbor)
        assert s.sum() > 500 and 0.92 < np.median(edge[s] / S(c[s])) < 1.08, (lo, hi)


def test_nodes_pushed_onto_each_other_are_one():
    """After the forces: of two points at nearly one place on the shore one goes, a fixed one never; the two banks of a spit both keep theirs."""
    D = bay([np.array([[-70.2, 39.9], [-69.8, 39.9], [-69.8, 40.1], [-70.2, 40.1]]), np.array([[-70.0, 40.15], [-69.9, 40.15], [-69.9, 40.1512], [-70.0, 40.1512]])], h0=500, min_area=0.0, window=0)
    S = build_size(D)
    at = lambda *q: D.project(D.from_lonlat(np.array(q, float)))
    a, b = at((-70.0, 39.9), (-69.95, 40.1499)), at((-70.1, 40.1), (-69.95, 40.1513))
    h = S(a[:1])[0]
    p = np.vstack([a[:1], a[:1] + [0.1 * h, 0], b[:1], b[:1] + [0.02 * h, 0], a[1:], b[1:], a[:1] + [0, -5 * h], a[:1] + [0.2 * h, -5 * h]])
    assert 0.05 * h < np.hypot(*(p[4] - p[5])) < 0.4 * h
    assert FR.spare(D, S, p, 0).tolist() == [False, True, False, True, False, False, False, True]
    assert FR.spare(D, S, p, 2).tolist() == [False, False, False, True, False, False, False, True]


def test_long_edges_do_not_decide_how_short_ones_push():
    """After a front every bar counts against its own size.  With one scale by length, as DistMesh has it, a few elements of 10 km that are too long
    told those of 100 m in a harbor to grow by a third, and pushed them into each other."""
    def lattice(n, step, at):
        i, j = np.meshgrid(np.arange(n), np.arange(n))
        return np.c_[(i + 0.5 * (j % 2)).ravel(), j.ravel() * math.sqrt(3) / 2] * step + at
    small, large = lattice(30, 100.0, (0.0, 0.0)), lattice(12, 13_000.0, (1e6, 0.0))

    class Two:
        def sdf(self, p):
            return np.where((p[:, 0] < 4000) | (p[:, 0] > 9e5), -2e4, 1e6)

        def project(self, p):
            return p
    p = np.vstack([small, large])
    size = lambda q: np.where(q[:, 0] < 4000, 100.0, 10_000.0)
    ask = {}
    for laid in (False, True):
        S = MG.Steps(Two(), size, p.copy(), 0, 0.1, 100.0, exact=laid)
        S.do(1, False)
        ask[laid] = math.sqrt(S.sums[0] / S.sums[1])
    assert ask[False] > 1.25 and 0.99 < ask[True] < 1.06, ask


@pytest.mark.parametrize("wide", [1.1, 1.3, 1.5])
def test_a_narrow_channel_has_nodes_in_midstream(wide):
    """A channel little wider than an element, between two banks or two constraint lines: with nodes on the banks only it would carry next to nothing."""
    x = np.linspace(-70.3, -69.7, 400)
    y = 0.02 * np.sin(12 * (x + 70))
    half = 0.5 * wide * 400 / 111_200
    top, low = np.c_[x, 40 + y + half], np.c_[x, 40 + y - half]
    banks = [np.vstack([top, [[-69.7, 40.3], [-70.3, 40.3]]]), np.vstack([low, [[-69.7, 39.7], [-70.3, 39.7]]])]
    flat = dict(h0=400, dis=0.0, max_el=400, window=0, min_area=0.0)
    for D in (bay(banks, **flat), bay([star(r0=0.02, at=(-69.6, 39.7))], lines=[top, low], **flat)):
        S = build_size(D)
        m = MG.generate(D, S, clean=False)
        m, _ = RG.finish(m, D, S, short=RG.SHORT)
        P = D.from_lonlat(m.xy)
        on = m.boundary_nodes.copy()
        if m.constraints is not None and len(m.constraints):
            on[m.constraints] = True
        c = m.xy[m.tri].mean(axis=1)
        inside = (np.abs(c[:, 1] - 40 - 0.02 * np.sin(12 * (c[:, 0] + 70))) < half) & (np.abs(c[:, 0] + 70) < 0.25)
        assert inside.sum() > 150 and on[m.tri[inside]].all(axis=1).mean() < 0.06
