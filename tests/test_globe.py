"""Meshes of the whole globe: the plane, the domain in halves and regions, sizes, generation without a seam, and what a mesh
across 180 degrees needs everywhere else (change improve-boundaries-..., part K)."""
import numpy as np
import pytest

from oceanmeshstudio import geodata as G
from oceanmeshstudio import globe as GL
from oceanmeshstudio import quality as Q
from oceanmeshstudio.crs import CRS
from oceanmeshstudio.domain import Nest
from oceanmeshstudio.edgefx import SizeOptions, build_size
from oceanmeshstudio.issues import find_issues
from oceanmeshstudio.mesh import EARTH_RADIUS, Mesh, PolarStereographic, TransverseMercator, haversine, plane_for
from oceanmeshstudio.meshgen import generate


def blob(lon, lat, r, seed, rough=0.25, n=400):
    """A rough round piece of land about a place: r degrees across the ground."""
    rng = np.random.default_rng(seed)
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    k = np.arange(2, 9)
    a, p = rng.normal(size=len(k)) / k, rng.uniform(0, 2 * np.pi, len(k))
    d = np.radians(r) * (1 + rough * (a[:, None] * np.cos(k[:, None] * t + p[:, None])).sum(0))
    y, x = np.radians(lat), np.radians(lon)
    la = np.arcsin(np.sin(y) * np.cos(d) + np.cos(y) * np.sin(d) * np.cos(t))
    lo = x + np.arctan2(np.sin(t) * np.sin(d) * np.cos(y), np.cos(d) - np.sin(y) * np.sin(la))
    return np.c_[(np.degrees(lo) + 180) % 360 - 180, np.degrees(la)]


def world(split=True):
    """Land as shorelines have it: continents, islands, one that lies across 180 degrees (as two rings that meet there, or as one),
    and a southern continent whose ring goes round the pole."""
    from oceanmeshstudio.domain import clip_ring
    parts = [blob(-95, 45, 26, 1), blob(-60, -15, 20, 2), blob(20, 5, 27, 3), blob(75, 52, 27, 4), blob(134, -25, 15, 5), blob(-150, 20, 3, 6), blob(0, 50, 4, 7)]
    far = blob(180, 62, 9, 8)
    if split:
        u = far.copy()
        u[:, 0] %= 360
        parts += [clip_ring(u, (0, -90, 180, 90)), clip_ring(u, (180, -90, 360, 90)) - [360, 0]]
    else:
        parts.append(far)
    lon = np.linspace(-180, 180, 721)
    south = np.c_[lon, -71 + 4 * np.cos(np.radians(3 * lon)) + 2 * np.cos(np.radians(7 * lon))]
    parts.append(np.vstack([south, [[180, -90], [-180, -90]]]) if split else south[:-1])
    return G.LineLayer("world", "", CRS.geographic(), parts, [True] * len(parts))


def nest(h0=150e3, hi=400e3, **kw):
    return Nest("ocean", globe=True, shorelines=[world(kw.pop("split", True))], h0=h0, size=SizeOptions(dis=0.2, max_el=hi, g=0.2), **kw)


def unit(ll):
    return GL._unit(np.asarray(ll, float))


def on_sphere(m):
    """Quality and turning of the elements on the sphere itself."""
    a, b, c = (unit(m.xy)[m.tri[:, i]] for i in range(3))
    n = np.cross(b - a, c - a)
    l2 = ((b - a) ** 2).sum(1) + ((c - b) ** 2).sum(1) + ((a - c) ** 2).sum(1)
    return 2 * np.sqrt(3) * np.linalg.norm(n, axis=1) / l2, np.einsum("ij,ij->i", n, a) > 0


@pytest.fixture(scope="module")
def ocean():
    D = GL.make_domain([nest()])
    S = build_size(D)
    return D, S, generate(D, S, itmax=60, init="lattice")


def test_planes():
    rng = np.random.default_rng(0)
    lon, lat = rng.uniform(-180, 180, 4000), np.degrees(np.arcsin(rng.uniform(-1, 1, 4000)))
    for south in (False, True):
        p = PolarStereographic(south)
        P = p.forward(lon, lat)
        assert np.abs(p.inverse(P[:, 0], P[:, 1]) - np.c_[lon, lat]).max() < 1e-9
    assert plane_for(np.c_[lon, lat]) == PolarStereographic(False)
    assert isinstance(plane_for(np.c_[lon / 4, lat]), TransverseMercator)
    assert plane_for(np.array([[179.0, 0], [-179.0, 0]])).lon0 == pytest.approx(180)


@pytest.mark.parametrize("split", [True, False])
def test_the_domain_has_no_seam(split):
    D = GL.make_domain([nest(split=split)])
    rng = np.random.default_rng(1)
    v = rng.normal(size=(20000, 3))
    v /= np.linalg.norm(v, axis=1)[:, None]
    ll = np.c_[np.degrees(np.arctan2(v[:, 1], v[:, 0])), np.degrees(np.arcsin(v[:, 2]))]
    P = D.from_lonlat(ll)
    # inside: not in any continent, tested about each continent's own middle
    land = np.zeros(len(ll), bool)
    from oceanmeshstudio.domain import inpoly, ring_edges
    for c in [(-95, 45, 26, 1), (-60, -15, 20, 2), (20, 5, 27, 3), (75, 52, 27, 4), (134, -25, 15, 5), (-150, 20, 3, 6), (0, 50, 4, 7), (180, 62, 9, 8)]:
        r = blob(*c)
        tm = TransverseMercator(c[0])
        near = haversine(ll[:, 0], ll[:, 1], c[0], c[1]) < np.radians(2.2 * c[2]) * EARTH_RADIUS
        land[near] |= inpoly(tm.forward(ll[near, 0], ll[near, 1]), ring_edges([tm.forward(r[:, 0], r[:, 1])]))
    land |= ll[:, 1] < -71 + 4 * np.cos(np.radians(3 * ll[:, 0])) + 2 * np.cos(np.radians(7 * ll[:, 0]))
    d = D.sdf(P) / GL.MESH_PLANE.scale(P)
    far = np.abs(d) > 60e3                                     # shorelines are resampled at half the smallest size
    assert ((d < 0) == ~land)[far].all() and (D.inside(P) == ~land)[far].all()
    # distances are those on the ground, to the nearest shoreline
    B = unit(D.to_lonlat(0.5 * (D.A + D.B)))
    from scipy.spatial import cKDTree
    true = 2 * EARTH_RADIUS * np.arcsin(cKDTree(B).query(v)[0] / 2)
    s = (true < 5e5) & (true > 2e5)                             # farther out they stop at the rim of a half, which is far enough
    e = np.abs(np.abs(d[s]) / true[s] - 1)
    assert np.quantile(e, 0.98) < 0.25 and np.median(e) < 0.05                  # cells here are 75 to 150 km
    assert not D.outline_flag.any() and not D.open_south
    assert D.area() == pytest.approx((~land).mean() * 4 * np.pi * EARTH_RADIUS ** 2, rel=0.02)


def test_the_mesh_is_whole(ocean):
    D, S, m = ocean
    q, up = on_sphere(m)
    assert up.all() and q.mean() > 0.93 and np.quantile(q, 0.01) > 0.6
    n = find_issues(m).counts()
    assert not any(n[k] for k in ("inverted", "nonmanifold_edge", "pinched_boundary", "dangling", "disconnected", "duplicate_node", "duplicate_elem")), n
    span = np.ptp(m.xy[m.tri][:, :, 0], axis=1) > 180
    assert span.sum() > 15 and abs(q[span].mean() - q.mean()) < 0.03
    pole = np.abs(m.xy[m.tri][:, :, 1]).min(axis=1) > 80
    assert pole.sum() > 10 and abs(q[pole].mean() - q.mean()) < 0.05
    # its edge is the shoreline and nothing else
    e = m.xy[m.boundary_edges]
    mid = unit(e[:, 0]) + unit(e[:, 1])
    mid /= np.linalg.norm(mid, axis=1)[:, None]
    P = D.from_lonlat(np.c_[np.degrees(np.arctan2(mid[:, 1], mid[:, 0])), np.degrees(np.arcsin(mid[:, 2]))])
    assert np.abs(D.sdf(P) / GL.MESH_PLANE.scale(P)).max() < 1.2e5
    # Euler: holes = pieces of land less one (the southern continent is outside)
    assert m.n_nodes - len(m.edges) + m.n_elems == 1 - 8
    assert 0.75 < m.n_nodes / S.estimate_nodes() < 1.15
    # sizes are what was asked for, everywhere
    c = m.corners().mean(axis=1)
    want = S(D.from_lonlat(c)) / GL.MESH_PLANE.scale(D.from_lonlat(c))
    r = Q.element_size(m) / want
    assert 0.85 < np.median(r) < 1.2 and np.quantile(r, 0.02) > 0.5 and np.quantile(r, 0.98) < 1.7
    lat = np.abs(c[:, 1])
    assert abs(np.median(r[lat < 30]) - np.median(r[(lat > 45)])) < 0.06


def test_measures_do_not_care_about_180_degrees(ocean):
    _, _, m = ocean
    q, _ = on_sphere(m)
    assert np.quantile(np.abs(Q.element_quality(m) - q), 0.99) < 0.05
    a, b, c = (unit(m.xy)[m.tri[:, i]] for i in range(3))
    area = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1) * EARTH_RADIUS ** 2
    assert np.quantile(np.abs(Q.element_area(m) / area - 1), 0.99) < 0.05
    assert Q.element_area(m).sum() == pytest.approx(ocean[0].area(), rel=0.02)
    # turned a third of the way round the globe, nothing changes
    t = Mesh(np.c_[(m.xy[:, 0] + 120 + 180) % 360 - 180, m.xy[:, 1]], m.tri, geographic=True)
    assert np.allclose(Q.element_quality(m), Q.element_quality(t), atol=1e-9) and np.allclose(Q.element_size(m), Q.element_size(t), rtol=1e-9)
    a, b = find_issues(m).counts(), find_issues(t).counts()
    assert a == b
    assert m.crosses and (np.ptp(m.corners()[:, :, 0], axis=1) > 180).sum() <= 1        # only the one that holds the pole


def box(lon0, lat0, lon1, lat1):
    return [np.array([[lon0, lat0], [lon1, lat0], [lon1, lat1], [lon0, lat1]], float)]


@pytest.fixture(scope="module")
def nested():
    """The ocean with two finer nests: one on a coast with a finer one inside, one across 180 degrees."""
    g = nest()
    fine = lambda name, b, h0, **kw: Nest(name, outline=box(*b), shorelines=g.shorelines, h0=h0, size=SizeOptions(dis=0.2, max_el=400e3, g=0.2), **kw)
    weir = np.array([[-39.6, -13.2], [-38.5, -12.6]])
    D = GL.make_domain([g, fine("shelf", (-48, -25, -30, -5), 50e3), fine("bay", (-45, -18, -38, -10), 20e3, weirs=[(weir, 3.0, 4e3, 20e3)]),
                        fine("strait", (170, 48, 195, 58), 40e3)])
    S = build_size(D)
    return D, S


def test_regions_agree_with_the_halves_where_they_meet(nested):
    D, S = nested
    assert [list(p.numbers) for p in D.pieces] == [[0], [0], [0, 1, 2], [0, 3]]
    for p in D.pieces[2:]:
        q = GL._box_ring(p.core, 200)
        P = p.back(q)
        for i in np.unique(np.r_[0, 1]):                      # the same places seen from the half that owns the other side
            h = D.pieces[i]
            s = ((P * P).sum(1) > 4 * EARTH_RADIUS ** 2) == bool(i)
            if not s.any():
                continue
            Q1, k1 = h.there(P[s])
            a = p.size(q[s]) / p.proj.scale(q[s])
            b = h.size(Q1) / h.proj.scale(Q1)
            d1, d2 = p.domain.sdf(q[s]) / p.proj.scale(q[s]), h.domain.sdf(Q1) / h.proj.scale(Q1)
            wet = np.maximum(d1, d2) < -150e3
            assert not wet.any() or np.abs(a / b - 1)[wet].max() < 0.12
            assert ((d1 < 0) == (d2 < 0))[np.minimum(np.abs(d1), np.abs(d2)) > 60e3].all()
    c = np.array([[-41.0, -14.0], [-36.0, -20.0], [180.0, 53.0], [-178.0, 53.0], [-30.0, 30.0]])
    P = D.from_lonlat(c)
    assert D.nest_of(P).tolist() == [2, 1, 3, 3, 0] == D.grid_of(P).tolist()
    true = S(P) / GL.MESH_PLANE.scale(P)
    assert true[-1] > 300e3 and true[2] < 200e3
    # sizes grow no faster than allowed anywhere along a way out of the nests
    for a, b in (((-41, -14), (-20, 0)), ((180, 53), (180, 20)), ((-172, 53), (-140, 45))):
        t = np.linspace(0, 1, 2000)[:, None]
        l = np.array(a, float) + t * (np.array(b, float) - a)
        P = D.from_lonlat(l)
        h = S(P) / GL.MESH_PLANE.scale(P)
        step = haversine(l[:-1, 0], l[:-1, 1], l[1:, 0], l[1:, 1])
        far = step.cumsum()
        g = np.abs(h[20:] - h[:-20]) / np.maximum(np.r_[0, far][20:] - np.r_[0, far][:-20], 1)
        assert np.quantile(g, 0.99) < 0.26, g.max()


def test_a_mesh_with_nests(nested):
    D, S = nested
    m = generate(D, S, itmax=60, init="lattice")
    q, up = on_sphere(m)
    n = find_issues(m).counts()
    assert up.all() and q.mean() > 0.92
    assert not any(n[k] for k in ("inverted", "nonmanifold_edge", "pinched_boundary", "dangling", "disconnected", "duplicate_elem")), n
    c = m.corners().mean(axis=1)
    P = D.from_lonlat(c)
    r = Q.element_size(m) / (S(P) / GL.MESH_PLANE.scale(P))
    k = D.nest_of(P)
    for j in range(4):
        assert 0.8 < np.median(r[k == j]) < 1.25, j
    per = S.estimate_nodes(per_nest=True)
    assert len(per) == 4 and 0.75 < m.n_nodes / sum(per) < 1.2
    w = [b for b in m.boundaries if b.back is not None]
    assert len(w) == 1 and np.allclose(haversine(*m.xy[w[0].nodes].T, *m.xy[w[0].back].T), 4e3, rtol=0.05)      # the weir's true width


def test_weirs_are_checked_on_their_own_plane(nested):
    from oceanmeshstudio.weirs import check_weirs
    D, _ = nested
    assert check_weirs(D) == [] and D.weir_nest == [2]
    g = D.data[0].nest
    import dataclasses
    bad = dataclasses.replace(D.data[2].nest, weirs=[(np.array([[-39.7, -13.6], [-38.4, -12.6], [-38.5, -13.6], [-39.6, -12.6]]), 3.0, 4e3, 20e3)])
    E = GL.make_domain([g, D.data[1].nest, bad])
    issues = check_weirs(E)
    assert issues and issues[0]["severity"] == "error" and "crosses itself" in issues[0]["message"]
    at = E.to_lonlat(np.array([issues[0]["at"]]))[0]
    assert -40 < at[0] < -38 and -14 < at[1] < -12


def test_only_the_first_nest_covers_the_globe_and_a_missing_south_is_said():
    with pytest.raises(ValueError, match="only the first"):
        GL.make_domain([nest(), nest()])
    n = nest()
    n.shorelines[0].parts, n.shorelines[0].closed = n.shorelines[0].parts[:-1], n.shorelines[0].closed[:-1]
    D = GL.make_domain([n])
    assert D.open_south and any("Antarctica" in t for t in D.notes)


def test_estimate_and_cost():
    from oceanmeshstudio.edgefx import quick_estimate
    e = quick_estimate([nest(60e3, 120e3)], budget_cells=60_000)
    S = build_size(GL.make_domain([nest(60e3, 120e3)]))
    assert not e["exact"] and 0.85 < e["nodes"] / S.estimate_nodes() < 1.15
    a, b = GL.cost(4000), GL.cost(2000)
    assert 2.5 < b["bytes"] / a["bytes"] < 4.1 and 2e9 < a["bytes"] < 9e9


def test_a_nest_round_the_pole():
    g = nest()
    ring = np.array([[x, 78.0] for x in range(-180, 180, 10)])
    D = GL.make_domain([g, Nest("arctic", outline=[ring], shorelines=g.shorelines, h0=60e3, size=SizeOptions(dis=0.2, max_el=120e3, g=0.2))])
    S = build_size(D)
    m = generate(D, S, itmax=50, init="lattice")
    q, up = on_sphere(m)
    lat = np.degrees(np.arcsin(np.clip(unit(m.xy)[m.tri].mean(axis=1)[:, 2] / np.linalg.norm(unit(m.xy)[m.tri].mean(axis=1), axis=1), -1, 1)))
    assert up.all() and q.mean() > 0.92 and (lat > 85).sum() > 100
    assert np.median(Q.element_size(m)[lat > 85]) < 130e3 < 250e3 < np.median(Q.element_size(m)[np.abs(lat) < 30])
    assert D.nest_of(D.from_lonlat(np.array([[0, 89.9], [90, 85], [0, 70.0]]))).tolist() == [1, 1, 0]


# ----------------------------------------------------------------------------- the viewer's side
@pytest.fixture()
def served(ocean):
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio import workarea as W
    s = State(W.own_copy(ocean[2]), None, leaf=400)
    s.quick_summary()
    return s


def seam_elements(m):
    return np.flatnonzero(np.ptp(m.xy[m.tri][:, :, 0], axis=1) > 180)


def test_elements_across_180_are_drawn_and_found_in_one_place(served):
    s = served
    m = s.mesh
    E = seam_elements(m)
    E = E[np.abs(m.xy[m.tri[E]][:, :, 1]).max(axis=1) < 80]
    T = s._tri_merc(m.tri)
    assert (np.ptp(T[:, :, 0], axis=1) > 0.5).sum() <= 1
    for e in E[:10]:
        c = T[e].mean(axis=0)
        for x in (c[0], c[0] - 1):
            assert s.element_at(x, c[1]) == e == s.elements_at(x, c[1])[0]
    span = [b[2] - b[0] for b in s.chunk_box]
    assert np.median(span) < 0.5


def test_edits_across_180_degrees_leave_a_sound_mesh(served):
    from oceanmeshstudio import workarea as W
    from test_workarea import same
    s = served
    m0 = W.own_copy(s.mesh)
    n0 = find_issues(m0).counts()
    E = seam_elements(m0)
    E = E[np.abs(m0.xy[m0.tri[E]][:, :, 1]).max(axis=1) < 60]
    T = s._tri_merc(m0.tri)
    c = T[E[len(E) // 2]].mean(axis=0)
    assert s._is_large()                                                   # done on the surroundings, laid out without a jump
    r = s.node_insert({"x": float(c[0] - 1), "y": float(c[1]), "r": 1e-9})
    assert r["changed"], r
    box = [float(c[0] - 0.04), float(c[1] - 0.04), float(c[0] + 0.04), float(c[1] + 0.04)]
    r = s.run({"mode": "climb", "region": {"type": "bbox", "coords": box}, "rings": 1})
    assert r["ok"], r
    v = int(m0.tri[E[2]][0])
    if not m0.boundary_nodes[v]:
        p = s.merc[v]
        assert s.move_node({"node": v, "x": float(p[0] + 1e-3), "y": float(p[1])})["ok"]
    r = s.patch_area({"region": {"type": "polygon", "coords": [[box[0], box[1]], [box[2], box[1]], [box[2], box[3]], [box[0], box[3]]]}, "mode": "remesh", "size": "neighbours"})
    assert r["ok"] and r["n_removed"] > 4, r
    assert s.patch_area({"accept": True})["ok"]
    m = s.mesh
    q, up = on_sphere(m)
    n = find_issues(m).counts()
    assert up.all() and np.abs(m.xy[:, 0]).max() <= 180
    assert all(n[k] <= n0[k] for k in ("inverted", "dangling", "pinched_boundary", "disconnected", "duplicate_node", "nonmanifold_edge"))
    assert Q.element_area(m).sum() == pytest.approx(Q.element_area(m0).sum(), rel=2e-3)
    assert s.report.counts() == n
    while s.undo:
        s.undo_redo("undo")
    same(s.mesh, m0)


def test_depths_and_files(ocean, tmp_path):
    from oceanmeshstudio import tiff
    from oceanmeshstudio.io import read_mesh, write_mesh
    lon, lat = -180 + 0.5 * (np.arange(720) + 0.5), 90 - 0.5 * (np.arange(360) + 0.5)
    f = lambda x, y: -3000 + 800 * np.cos(np.radians(2 * x)) * np.cos(np.radians(y))
    tiff.write_tiff(tmp_path / "z.tif", f(*np.meshgrid(lon, lat)).astype(np.float32), -180, 90, 0.5, 0.5, epsg=4326, geographic=True)
    L = G.read_geotiff(tmp_path / "z.tif")
    m = ocean[2]
    for method in ("linear", "ca"):
        _, z = G.grid_data(m, L, CRS.geographic(), method=method)
        assert np.isfinite(z).all() and np.abs(z - f(m.xy[:, 0], m.xy[:, 1])).max() < (25 if method == "linear" else 120), method
    write_mesh(tmp_path / "g.14", m)
    b = read_mesh(tmp_path / "g.14")
    assert np.array_equal(b.tri, m.tri) and np.abs(b.xy - m.xy).max() < 1e-7 and np.allclose(Q.element_area(b), Q.element_area(m), rtol=1e-6)


def finish(s, req):
    import time
    r = s.build_generate(req)
    assert r["ok"], r
    while s.job["running"]:
        time.sleep(0.05)
    assert not s.job["error"], s.job["error"]


def test_the_viewer_builds_a_globe_with_a_nest_across_180(tmp_path):
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.crs import lonlat_to_merc
    s = State(None, None)
    w = world()
    G.write_features(tmp_path / "world.geojson", [([r], {}) for r in w.parts], polygons=True)
    shore = s.add_layer(str(tmp_path / "world.geojson"))["id"]
    line = lambda ll, name, role: s._register_layer(G.LineLayer(name, "", CRS.geographic(), [np.array(ll, float)], [name == "box"]), role=role)["id"]
    box = line([[170, 0], [190, 0], [190, 15], [170, 15], [170, 0]], "box", "domain")
    ridge = line([[176, 4], [184, 9]], "ridge", "constraint")
    bar = line([[-140, -20], [-128, -20]], "bar", "weir")
    size = {"use_dis": True, "dis": 0.2, "max_el": 500e3, "g": 0.2}
    nests = [{"name": "ocean", "globe": True, "shorelines": [shore], "h0": 200e3, "size": size, "outline": "extent"},
             {"name": "fine", "outline": box, "shorelines": [shore], "h0": 60e3, "size": {**size, "max_el": 100e3}, "constraints": [ridge]}]
    req = {"nests": nests, "weirs": [{"id": bar, "crest": 1, "width": 40e3, "spacing": 100e3}]}
    e = s.build_estimate(req)
    assert e["ok"], e
    r = s.build_domain(req)
    assert r["ok"] and len(r["layers"]) == 2, r
    sea = 4 * np.pi * (EARTH_RADIUS / 1000) ** 2
    assert 0.5 * sea < r["area_km2"] < 0.9 * sea
    assert r["weirs"][0]["width"] == pytest.approx(40e3, rel=1e-3) and r["weirs"][0]["spacing"] == pytest.approx(100e3, rel=1e-3)
    p = s.layers[r["layers"][0]["id"]]
    step = np.frombuffer(p.vertex_payload, np.float32).reshape(-1, 3)[:, 2]
    assert 0.3 < np.median(step) < 1.7                                      # spacing against h0 / 2, on the ground
    t = s.transition({**req, "k": 1})
    assert t["ok"] and t["parent"] == 0 and t["line"]["reach"] > 0, t
    x = np.concatenate([np.array(q)[:, 0] for q in t["outline"]])
    assert np.ptp(x) < 0.1                                                  # drawn in one piece
    r = s.build_edgefx(req)
    assert r["ok"], r
    assert 55e3 < r["h_min"] < 101e3 and 400e3 < r["h_max"] < 510e3
    q = lonlat_to_merc(np.array([179.0, -30.0]), np.array([7.0, -10.0]))
    a, b = (s.size_at({"x": float(v[0]), "y": float(v[1])}) for v in q)
    assert a["inside"] and a["nest"] == 2 and a["h"] < 105e3 and b["inside"] and b["nest"] == 1
    r = s.export_size_tiff({"path": str(tmp_path / "h.tif"), "res": 100e3})
    assert r["ok"], r
    L = G.read_geotiff(tmp_path / "h.tif")                                    # the right way up
    z = G._bilinear_bands(L, *L.colrow(np.array([-30.0, 179.0]), np.array([-10.0, 7.0])), 10 ** 7)
    assert z[0] == pytest.approx(b["h"], rel=0.1) and z[1] == pytest.approx(a["h"], rel=0.1)
    c = s.constraints_build({"nests": nests})
    assert c["ok"] and c["stats"]["segments"] > 4, c
    finish(s, {"itmax": 40, "nests": nests, "bc": "auto", "name": "globe", "folder": str(tmp_path)})
    m = s.mesh
    qual, up = on_sphere(m)
    assert m.crosses and up.all() and qual.mean() > 0.85
    assert m.constraint_edges_present().mean() > 0.9
    r = s.build_time({"itmax": 40})
    assert 0.6 < r["nodes"] / m.n_nodes < 1.5 and e["nodes"] == pytest.approx(r["nodes"], rel=0.3)
    ratio = s._size_ratio(m)
    assert 0.8 < np.nanmedian(ratio) < 1.3 and np.isfinite(ratio).mean() > 0.97
    r = s.build_invert()
    assert r["ok"] and 0.1 * sea < r["area_km2"] < 0.5 * sea
    r = s.export_domains({"path": str(tmp_path / "nests.geojson"), "nests": nests})
    assert r["ok"], r


def test_a_fine_globe_asks_first_and_never_refuses(monkeypatch):
    from oceanmeshstudio.gui import server as SV
    n = lambda h: [nest(h0=h)]
    monkeypatch.setattr(SV.PAR, "memory", lambda: 64e9)
    assert SV.State._globe_question(n(4000.0)) is None
    ask = SV.State._globe_question(n(2000.0))
    assert "2 km" in ask and "64 GB" in ask and "Continue anyway?" in ask and "more than there is" not in ask
    monkeypatch.setattr(SV.PAR, "memory", lambda: 8e9)
    assert "more than there is" in SV.State._globe_question(n(1000.0))
    monkeypatch.setattr(SV.PAR, "memory", lambda: None)
    assert "Continue anyway?" in SV.State._globe_question(n(1000.0))
    assert SV.State._globe_question([Nest("n", h0=10.0)]) is None
    s = SV.State(None, None)                                               # through the route: a question, then a go-ahead
    lay = s._register_layer(world(), role="shoreline")["id"]
    req = {"nests": [{"name": "ocean", "globe": True, "shorelines": [lay], "h0": 300e3, "size": {"use_dis": True, "dis": 0.2}}]}
    monkeypatch.setattr(SV.globe, "PAUSE_H0", 400e3)
    r = s.build_domain(req)
    assert not r["ok"] and r["confirm"] and s.build.get("domain") is None
    assert s.build_domain({**req, "go_ahead": True})["ok"] and s.build["domain"].whole_globe


def test_labels_of_a_view_without_ends():
    """A sphere seen from far out has no box: the page sends nulls."""
    from oceanmeshstudio.gui.server import State
    from test_boundary_delete import plate
    s = State(plate(8), "a.14")
    all_ = [None, None, None, None]
    assert s.edge_labels(all_)["ok"] and s.labels(all_)["ok"]


def test_an_element_is_measured_the_same_alone_and_in_the_whole_mesh(ocean):
    """Quality, angles and steps in area on the sphere: a flat map of the globe had them off by up to 0.08, 9 degrees and 0.25."""
    m = ocean[2]
    q, up = on_sphere(m)
    assert np.allclose(Q.element_quality(m), q, atol=1e-12)
    ang, step, area = Q.element_angles(m), Q.pair_area_change(m).max(axis=1), Q.element_area(m)
    assert np.allclose(ang.sum(axis=1), 180) and area.sum() == pytest.approx(0.71 * 5.1e14, rel=0.35)
    for e in range(0, m.n_elems, 97):
        sub, es, _ = m.local_submesh(np.array([e]))
        k = int(np.flatnonzero(es == e)[0])
        assert abs(Q.element_quality(sub)[k] - q[e]) < 1e-12 and np.allclose(Q.element_angles(sub)[k], ang[e], atol=1e-9)
        assert abs(Q.pair_area_change(sub).max(axis=1)[k] - step[e]) < 1e-9


def test_turned_over_elements_on_the_sphere():
    from test_boundary_delete import plate
    m = plate(8)
    t = m.tri.copy()
    t[3] = t[3][::-1]
    b = Mesh(m.xy, t, geographic=True)
    assert np.flatnonzero(Q.signed_area(b) <= 0).tolist() == [3] == np.flatnonzero(Q.element_quality(b) <= 0).tolist()
    assert find_issues(b).issues["inverted"].index.tolist() == [3]
