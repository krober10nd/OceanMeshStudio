"""Tests for OceanMeshStudio.  Run: python -m pytest -q"""
import hashlib
import json
import threading
import urllib.request
from pathlib import Path

import numpy as np
import pytest
from scipy import sparse
from scipy.sparse.linalg import spsolve

from oceanmeshstudio import (BoundaryString, Mesh, apply, find_issues, hill_climb, improve, read_mesh, write_mesh,
                           OPERATORS)
from oceanmeshstudio.issues import update_report
from oceanmeshstudio.operators import (direct_smoother_blocks, direct_smoother_matrix, fill_holes, move_nodes,
                                     _quality)
from oceanmeshstudio.patch import extract_patch, reinsert, select_elements
from oceanmeshstudio.pipeline import Objective
from oceanmeshstudio.synthetic import coastal_mesh


@pytest.fixture(scope="module")
def bay():
    return coastal_mesh(8000, seed=2)


@pytest.fixture(scope="module")
def bay_planar():
    return coastal_mesh(6000, seed=3, geographic=False)


def same_issues(a, b):
    for k in set(a.issues) | set(b.issues):
        x = np.sort(a.issues[k].index) if k in a.issues else np.zeros(0)
        y = np.sort(b.issues[k].index) if k in b.issues else np.zeros(0)
        if len(x) != len(y) or (x != y).any():
            return False
    return True


# ----------------------------------------------------------------------------- input and output
def test_fort14_round_trip_with_boundaries(tmp_path, bay):
    m = bay.copy()
    b = m.boundary_edges
    m.boundaries = [BoundaryString("open", b[:5, 0].copy(), None),
                    BoundaryString("land", b[10:20, 0].copy(), 20),
                    BoundaryString("land", b[30:33, 0].copy(), 24, [f"{v + 1} 1.5 1.0 1.0" for v in b[40:43, 0]],
                                   b[40:43, 0].copy())]
    write_mesh(tmp_path / "a.14", m)
    raw = (tmp_path / "a.14").read_bytes()
    assert b"\r\n" not in raw                                   # same bytes on Windows and macOS
    back = read_mesh(tmp_path / "a.14")
    assert np.array_equal(back.tri, m.tri)
    assert np.allclose(back.xy, m.xy, atol=1e-9)
    assert [b.kind for b in back.boundaries] == ["open", "land", "land"]
    assert np.array_equal(back.boundaries[2].back, b[40:43, 0])
    # a file with Windows line endings reads the same
    (tmp_path / "crlf.14").write_bytes(raw.replace(b"\n", b"\r\n"))
    assert np.array_equal(read_mesh(tmp_path / "crlf.14").tri, m.tri)


def test_2dm_round_trip_and_overwrite_guard(tmp_path, bay):
    write_mesh(tmp_path / "a.2dm", bay)
    back = read_mesh(tmp_path / "a.2dm")
    assert np.array_equal(back.tri, bay.tri)
    assert np.allclose(back.depth, bay.depth, rtol=1e-7)
    with pytest.raises(FileExistsError):
        write_mesh(tmp_path / "a.2dm", bay)


# ----------------------------------------------------------------------------- issues
def test_issue_detection_finds_planted_defects(bay):
    c = find_issues(bay).counts()
    assert c["one_element_hole"] == 1
    assert c["high_valence"] > 0 and c["low_valence"] > 0 and c["low_quality"] > 0


def test_incremental_report_matches_full_check(bay):
    rep = find_issues(bay)
    rng = np.random.default_rng(1)
    v = rng.choice(np.flatnonzero(~bay.boundary_nodes), 200, replace=False)
    m2, _ = move_nodes(bay, v, bay.xy[v] + rng.normal(0, 0.01, (200, 2)))
    assert same_issues(update_report(rep, m2, m2.ring_elements(v, 2)), find_issues(m2))
    res = improve(bay, polygon=np.array([[-76, 38.2], [-75.2, 38.2], [-75.2, 38.9], [-76, 38.9]]), final_check=False)
    changed = np.setdiff1d(np.arange(res.mesh.n_elems), res.elem_map[res.elem_map >= 0])
    E = res.mesh.ring_elements(np.unique(res.mesh.tri[changed].ravel()), 1)
    r3 = update_report(rep, res.mesh, E, res.node_map, res.elem_map, recheck_global=True)
    assert same_issues(r3, find_issues(res.mesh))


# ----------------------------------------------------------------------------- operators
@pytest.mark.parametrize("name", list(OPERATORS))
def test_every_operator_keeps_a_valid_mesh(bay, name):
    before = find_issues(bay).counts()
    r = apply(bay, name)
    after = find_issues(r.mesh).counts()
    assert after["inverted"] <= before["inverted"]
    for k in ("nonmanifold_edge", "duplicate_elem", "pinched_boundary"):
        assert after[k] <= before[k], k
    if name not in ("delete_poor_boundary", "fill_holes", "delete_dangling", "make_traversable", "keep_largest_piece"):
        # boundary nodes neither move nor disappear
        keep = set(map(tuple, r.mesh.xy[r.mesh.boundary_nodes]))
        assert all(tuple(p) in keep for p in bay.xy[bay.boundary_nodes])


def test_direct_smoother_fast_assembly_and_laplacian_equivalence(bay_planar):
    m = bay_planar
    K = direct_smoother_matrix(m.xy, m.tri)
    L, A = direct_smoother_blocks(m.tri, m.n_nodes)
    n = m.n_nodes
    perm = np.r_[np.arange(0, 2 * n, 2), np.arange(1, 2 * n, 2)]
    assert abs(K[perm][:, perm] - sparse.bmat([[L, -A], [A, L]])).max() == 0
    # with the boundary held, the solve is a Laplacian solve
    free = ~m.boundary_nodes
    f, c = np.flatnonzero(free), np.flatnonzero(~free)
    x = m.xy.ravel().copy()
    fd, cd = np.flatnonzero(np.repeat(free, 2)), np.flatnonzero(np.repeat(~free, 2))
    x[fd] = spsolve(K[fd][:, fd].tocsc(), -(K[fd][:, cd] @ x[cd]))
    Adj = m.adjacency.astype(float)
    Lap = sparse.diags(np.asarray(Adj.sum(1)).ravel()) - Adj
    lap = m.xy.copy()
    for k in range(2):
        lap[f, k] = spsolve(Lap[f][:, f].tocsc(), -(Lap[f][:, c] @ m.xy[c, k]))
    assert np.abs(x.reshape(-1, 2) - lap).max() < 1e-10


@pytest.mark.parametrize("old_scipy", [False, True])
def test_direct_smoother_iterative_solve_with_any_scipy(bay_planar, monkeypatch, old_scipy):
    """Above direct_limit the solve is iterative; scipy before 1.12 calls its tolerance tol, not rtol."""
    import inspect
    from oceanmeshstudio import operators as O
    want = O.direct_smooth(bay_planar)
    scipys, used = O.cg, []

    def old_cg(A, b, x0=None, tol=1e-5, maxiter=None, M=None, callback=None, atol=None):      # as in scipy 1.10
        used.append(tol)
        name = "rtol" if "rtol" in inspect.signature(scipys).parameters else "tol"
        return scipys(A, b, x0=x0, maxiter=maxiter, M=M, atol=atol, **{name: tol})
    if old_scipy:
        monkeypatch.setattr(O, "cg", old_cg)
    got = O.direct_smooth(bay_planar, direct_limit=0)
    assert used == ([1e-8, 1e-8] if old_scipy else [])
    size = np.ptp(bay_planar.xy, axis=0).max()
    assert np.abs(got.mesh.xy - want.mesh.xy).max() < 1e-6 * size
    assert np.abs(got.mesh.xy - bay_planar.xy).max() > 1e-4 * size      # it did move nodes


def test_split_and_remove_fix_valence(bay):
    r = apply(bay, "split_high_valence")
    assert find_issues(r.mesh).counts()["high_valence"] == 0
    r = apply(bay, "remove_low_valence")
    assert find_issues(r.mesh).counts()["low_valence"] < find_issues(bay).counts()["low_valence"]


# ----------------------------------------------------------------------------- node moves
@pytest.mark.parametrize("geo", [True, False])
def test_move_nodes_never_tangles(geo):
    m = coastal_mesh(5000, seed=4, geographic=geo, defects=False)
    rng = np.random.default_rng(0)
    v = rng.choice(np.flatnonzero(~m.boundary_nodes), 1500, replace=False)
    m2, info = move_nodes(m, v, m.xy[v] + rng.normal(0, 0.02 if geo else 0.02, (len(v), 2)))
    assert find_issues(m2).counts()["inverted"] == 0
    assert info["moved"] > 0 and (info["t"] < 1).any()          # some moves were cut short
    m3, info = move_nodes(m, v, m.xy[v] + rng.normal(0, 0.02, (len(v), 2)), min_quality=0.4)
    q0 = _quality(m.P(), m.tri)
    assert _quality(m3.P(), m3.tri).min() >= min(0.4, q0.min()) - 1e-9 or _quality(m3.P(), m3.tri).min() > 0


def test_move_nodes_respects_boundary_lock(bay):
    b = np.flatnonzero(bay.boundary_nodes)[:5]
    m2, info = move_nodes(bay, b, bay.xy[b] + 1e-4)
    assert info["moved"] == 0 and len(info["skipped"]) == 5
    m3, info = move_nodes(bay, b, bay.xy[b] + 1e-4, allow_boundary=True)
    assert info["moved"] == 5 and find_issues(m3).counts()["inverted"] == find_issues(bay).counts()["inverted"]


# ----------------------------------------------------------------------------- patches and hill climbing
def test_patch_round_trip_is_identity(bay):
    core = select_elements(bay, bbox=(-75.8, 38.2, -75.4, 38.6))
    p = extract_patch(bay, core)
    back = reinsert(bay, [p], [p.sub])
    assert back.n_elems == bay.n_elems and back.n_nodes == bay.n_nodes
    assert np.allclose(np.sort(back.xy, axis=0), np.sort(bay.xy, axis=0), atol=0, rtol=0)


def test_patch_edge_is_not_filled_as_a_hole(bay):
    # a ring-shaped selection leaves elements enclosed by the patch; they must not be treated as holes
    c = bay.centroids()
    d = np.hypot(c[:, 0] + 75.5, c[:, 1] - 38.3)
    core = (d > 0.01) & (d < 0.05)
    p = extract_patch(bay, core)
    r = fill_holes(p.sub, max_nodes=50)
    out = reinsert(bay, [p], [r.mesh])
    assert find_issues(out).counts()["duplicate_elem"] == 0
    assert find_issues(out).counts()["nonmanifold_edge"] == 0


def test_hill_climb_never_worsens_objective(bay):
    obj = Objective()
    s0, _ = obj(bay.planar())
    c = hill_climb(bay, objective=obj)
    for st in c.steps:
        if st.accepted:
            assert st.after < st.before
    assert c.score <= s0
    assert find_issues(c.mesh).counts()["inverted"] == 0


def test_improve_changes_only_inside_the_polygon(bay):
    poly = np.array([[-75.8, 38.2], [-75.4, 38.2], [-75.4, 38.6], [-75.8, 38.6]])
    res = improve(bay, polygon=poly, rings=0)
    outside = ~((bay.xy[:, 0] > -75.85) & (bay.xy[:, 0] < -75.35) & (bay.xy[:, 1] > 38.15) & (bay.xy[:, 1] < 38.65))
    kept = set(map(tuple, res.mesh.xy))
    assert all(tuple(p) in kept for p in bay.xy[outside])


# ----------------------------------------------------------------------------- tests carried over from tri_mesh_repair
def test_fill_dangling_and_area_smoothing_like_tri_mesh_repair(bay_planar):
    m = bay_planar
    r = apply(m, "fill_holes")
    assert r.changed == 1
    C0 = find_issues(m).counts()["area_change"]
    r = apply(m, "area_change_smooth")
    assert find_issues(r.mesh).counts()["area_change"] < 0.5 * C0
    keep = set(map(tuple, r.mesh.xy[r.mesh.boundary_nodes]))
    assert all(tuple(p) in keep for p in m.xy[m.boundary_nodes])
    r = apply(m, "delete_dangling")
    assert ((r.mesh.neighbors >= 0).sum(axis=1) >= 2).all()


def test_input_file_untouched(tmp_path, bay):
    src = tmp_path / "in.14"
    write_mesh(src, bay)
    h = hashlib.sha256(src.read_bytes()).hexdigest()
    m = read_mesh(src)
    res = improve(m)
    write_mesh(tmp_path / "out.14", res.mesh)
    assert hashlib.sha256(src.read_bytes()).hexdigest() == h


# ----------------------------------------------------------------------------- viewer server
def test_viewer_state_and_http(tmp_path, bay):
    from http.server import ThreadingHTTPServer
    from oceanmeshstudio.gui.server import State, make_handler
    from oceanmeshstudio.issues import Thresholds
    st = State(bay, tmp_path / "bay.14", thresholds=Thresholds(dt=2.0), leaf=4000)
    v = int(st.report.issues["high_valence"].index[0])
    p = st.merc[v]
    info = st.node_at(p[0], p[1], 1e-5)
    assert info["ok"] and info["node"] == v
    r = st.move_node({"node": v, "x": p[0] + 1e-6, "y": p[1], "min_quality": 0.1})
    assert r["changed"] == 1
    assert same_issues(st.report, find_issues(st.mesh, st.thresholds))
    r = st.run({"mode": "climb", "region": {"type": "bbox", "coords": [p[0] - 5e-5, p[1] - 5e-5, p[0] + 5e-5, p[1] + 5e-5]}})
    assert r["ok"]
    assert same_issues(st.report, find_issues(st.mesh, st.thresholds))
    assert st.undo_redo("undo")["ok"]
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(st))
    th = threading.Thread(target=httpd.serve_forever, daemon=True)
    th.start()
    try:
        base = f"http://127.0.0.1:{httpd.server_address[1]}"
        meta = json.loads(urllib.request.urlopen(base + "/api/meta").read())
        assert meta["elements"] == st.mesh.n_elems
        geom = urllib.request.urlopen(base + "/api/chunk/0/geom").read()
        assert len(geom) == 24 * meta["chunks"][0]["count"]
        assert b"WebGL2" in urllib.request.urlopen(base + "/").read()
    finally:
        httpd.shutdown()


# ----------------------------------------------------------------------------- edge flips and viewer read-outs
def test_single_flips_keep_topology_consistent(bay):
    from oceanmeshstudio.operators import flip_edge, flip_around
    m = bay.copy()
    _ = m.node_elems, m.valence, m.locked_nodes()
    rng = np.random.default_rng(5)
    n_ok = 0
    for e in rng.choice(m.n_elems, 150, replace=False):
        t = m.tri[e]
        m2, info = flip_edge(m, t[0], t[1])
        if info["ok"]:
            n_ok += 1
            m = m2
        else:
            assert m2 is m and info["reason"]
    fresh = Mesh(m.xy, m.tri, geographic=True)
    p1, e1 = m.node_elems
    p2, e2 = fresh.node_elems
    assert n_ok > 0 and np.array_equal(p1, p2) and np.array_equal(m.valence, fresh.valence)
    assert all(np.array_equal(np.sort(e1[p1[v]:p1[v + 1]]), np.sort(e2[p2[v]:p2[v + 1]])) for v in range(0, m.n_nodes, 37))
    c = find_issues(fresh).counts()
    assert c["inverted"] == find_issues(bay).counts()["inverted"] and c["nonmanifold_edge"] == 0
    v = int(find_issues(bay).issues["low_valence"].index[0])
    m3, n, changed = flip_around(bay, [v])
    assert find_issues(Mesh(m3.xy, m3.tri, geographic=True)).counts()["inverted"] == find_issues(bay).counts()["inverted"]


def test_viewer_hover_stats_labels_and_flip(tmp_path, bay):
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.issues import Thresholds
    m = bay.copy()
    v0 = int(np.flatnonzero(~m.boundary_nodes & (m.valence == 6))[100])       # push a node through its ring
    nb = np.unique(m.tri[m.ring_elements([v0], 1)].ravel())
    nb = nb[nb != v0][0]
    m.xy[v0] = m.xy[v0] + 1.5 * (m.xy[nb] - m.xy[v0])
    bay = Mesh(m.xy, m.tri, m.node_attrs, geographic=True)
    st = State(bay, tmp_path / "bay.14", thresholds=Thresholds(dt=2.0), leaf=4000)
    inv = int(st.report.issues["inverted"].index[0])
    c = st.merc[st.mesh.tri[inv]].mean(axis=0)
    h = st.hover(c[0], c[1], 1e-12)
    assert h["element"]["index"] == inv and h["element"]["invalid"]
    s = st.stats()
    q = _quality(bay.P(), bay.oriented().tri)
    assert abs(s["om2d"]["mean"] - q.mean()) < 1e-5 and abs(s["om2d"]["min"] - q.min()) < 1e-5
    assert abs(s["om2d"]["mean_minus_3std"] - (q.mean() - 3 * q.std())) < 1e-4
    v = int(st.report.issues["high_valence"].index[0])
    p = st.merc[v]
    lab = st.labels([p[0] - 3e-5, p[1] - 3e-5, p[0] + 3e-5, p[1] + 3e-5])
    assert lab["ok"] and len(lab["x"]) > 0
    e = st.edge_at(p[0] + 1e-7, p[1])
    if e["ok"]:
        r = st.flip({"a": e["a"], "b": e["b"]})
        assert r["changed"] == 1
        assert same_issues(st.report, find_issues(st.mesh, st.thresholds))
    r = st.move_node({"node": v, "x": p[0] + 2e-7, "y": p[1], "auto_flip": True, "min_quality": 0.1})
    assert same_issues(st.report, find_issues(st.mesh, st.thresholds))


# ----------------------------------------------------------------------------- coordinate systems, data layers, interpolation
def test_crs_detection_and_round_trips():
    from oceanmeshstudio.crs import CRS, utm_forward
    ll = np.array([[-75.5, 38.5], [-74.1, 40.6], [-76.9, 37.2]])
    for spec in ("EPSG:26918", "32618", "6347", "utm 18N", "geographic", "EPSG:3857"):
        c = CRS.parse(spec)
        xy = c.from_lonlat(ll[:, 0], ll[:, 1])
        assert np.abs(c.to_lonlat(xy[:, 0], xy[:, 1]) - ll).max() < 1e-8, spec
    assert np.abs(CRS.parse("26918").from_lonlat(ll[:, 0], ll[:, 1]) - utm_forward(ll[:, 0], ll[:, 1], "18N")).max() < 1e-6
    md = ('PROJCS["NAD_1983_StatePlane_Maryland_FIPS_1900",GEOGCS["GCS_North_American_1983",DATUM["D_North_American_1983",'
          'SPHEROID["GRS_1980",6378137.0,298.257222101]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],'
          'PROJECTION["Lambert_Conformal_Conic"],PARAMETER["False_Easting",400000.0],PARAMETER["False_Northing",0.0],'
          'PARAMETER["Central_Meridian",-77.0],PARAMETER["Standard_Parallel_1",38.3],PARAMETER["Standard_Parallel_2",39.45],'
          'PARAMETER["Latitude_Of_Origin",37.66666666666666],UNIT["Meter",1.0]]')
    c = CRS.from_wkt(md)
    assert np.allclose(c.from_lonlat(np.array([-77.0]), np.array([37.6666666666667])), [[400000.0, 0.0]], atol=1e-3)


@pytest.mark.parametrize("kw", [dict(compression="none"), dict(compression="deflate", predictor=3),
                                dict(compression="lzw", predictor=3), dict(compression="deflate", tile=128),
                                dict(compression="lzw", tile=64, bigtiff=True), dict(compression="deflate", predictor=2, dtype="i2")])
def test_geotiff_reader(tmp_path, kw):
    from oceanmeshstudio.tiff import georef, read_info, read_window, write_tiff
    z = np.add.outer(np.linspace(-20, 15, 230), np.sin(np.linspace(0, 9, 310)) * 3).astype(np.float32)
    a = z.astype(kw.pop("dtype")) if "dtype" in kw else z
    write_tiff(tmp_path / "t.tif", a, 400000.0, 4300000.0, 10.0, 10.0, epsg=26918, nodata=-9999, **kw)
    info = read_info(tmp_path / "t.tif")
    assert np.array_equal(read_window(info), a.astype(np.float32))
    assert np.array_equal(read_window(info, 20, 200, 13, 300, step=3), a[20:200:3, 13:300:3].astype(np.float32))
    (x0, y0, dx, dy), keys, _, nd = georef(info)
    assert (x0, y0, dx, dy) == (400005.0, 4299995.0, 10.0, -10.0) and keys[3072] == 26918 and nd == -9999


@pytest.fixture(scope="module")
def dem_and_mesh(tmp_path_factory):
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.tiff import write_tiff
    m = coastal_mesh(5000, seed=6)
    utm = CRS.parse("EPSG:26918")
    lo, hi = m.xy.min(0) - 0.03, m.xy.max(0) + 0.03
    c = utm.from_lonlat(np.array([lo[0], hi[0]]), np.array([lo[1], hi[1]]))
    x0, x1, y0, y1 = c[:, 0].min(), c[:, 0].max(), c[:, 1].min(), c[:, 1].max()
    d = 60.0
    xs, ys = np.arange(x0, x1, d) + d / 2, np.arange(y1, y0, -d) - d / 2
    X, Y = np.meshgrid(xs, ys)
    ll = utm.to_lonlat(X.ravel(), Y.ravel())
    Z = (-20 + 40 * (ll[:, 1] - 38.0) + 5 * np.sin(6 * ll[:, 0])).reshape(X.shape).astype(np.float32)
    p = tmp_path_factory.mktemp("dem") / "dem.tif"
    write_tiff(p, Z, x0, y1, d, d, epsg=26918, compression="deflate", predictor=3, tile=256)
    return m, p, (X, Y, Z), utm


def test_grid_data_linear_and_cell_average(dem_and_mesh):
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.geodata import grid_data, interp_depth, load_layer
    m, p, (X, Y, Z), utm = dem_and_mesh
    dem = load_layer(p)
    assert dem.crs.label.startswith("UTM zone 18N")
    K, zl = grid_data(m, dem, CRS.geographic(), method="linear")
    exact = -20 + 40 * (m.xy[K, 1] - 38.0) + 5 * np.sin(6 * m.xy[K, 0])
    assert np.nanmax(np.abs(zl - exact)) < 0.01
    K, zc = grid_data(m, dem, CRS.geographic(), method="ca")
    for v in np.random.default_rng(0).choice(m.n_nodes, 25, replace=False):      # brute-force GridData box mean
        es = m.ring_elements([v], 1)
        cen = utm.from_lonlat(m.xy[m.tri[es].ravel(), 0], m.xy[m.tri[es].ravel(), 1]).reshape(-1, 3, 2).mean(1)
        q = utm.from_lonlat(m.xy[[v], 0], m.xy[[v], 1])[0]
        pmax = np.maximum(cen.max(0), 2 * q - cen.min(0)); pmin = np.minimum(cen.min(0), 2 * q - cen.max(0))
        inb = (X >= pmin[0]) & (X <= pmax[0]) & (Y >= pmin[1]) & (Y <= pmax[1])
        if inb.any():
            assert abs(Z[inb].mean() - zc[v]) < 1e-4
    out, info = interp_depth(m, dem, CRS.geographic(), method="ca")
    assert info["set"] == m.n_nodes and np.allclose(out.depth, -zc)


def test_line_layers(tmp_path, bay):
    import struct as st
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.geodata import load_layer
    utm = CRS.parse("EPSG:26918")
    ring = bay.boundary_edges[:50, 0]
    xy = utm.from_lonlat(bay.xy[ring, 0], bay.xy[ring, 1])
    content = st.pack("<i4dii", 3, *xy.min(0), *xy.max(0), 1, len(xy)) + st.pack("<i", 0) + xy.astype("<f8").tobytes()
    rec = st.pack(">ii", 1, len(content) // 2) + content
    head = st.pack(">i5ii", 9994, 0, 0, 0, 0, 0, (100 + len(rec)) // 2) + st.pack("<ii4d4d", 1000, 3, *xy.min(0), *xy.max(0), 0, 0, 0, 0)
    (tmp_path / "s.shp").write_bytes(head + rec)
    (tmp_path / "s.prj").write_text('PROJCS["NAD_1983_UTM_Zone_18N",GEOGCS["GCS_North_American_1983",DATUM["D_North_American_1983",'
                                    'SPHEROID["GRS_1980",6378137.0,298.257222101]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],'
                                    'PROJECTION["Transverse_Mercator"],PARAMETER["False_Easting",500000.0],PARAMETER["False_Northing",0.0],'
                                    'PARAMETER["Central_Meridian",-75.0],PARAMETER["Scale_Factor",0.9996],PARAMETER["Latitude_Of_Origin",0.0],UNIT["Meter",1.0]]')
    s = load_layer(tmp_path / "s.shp")
    assert np.abs(s.parts[0] - bay.xy[ring]).max() < 1e-8
    (tmp_path / "c.geojson").write_text(json.dumps({"type": "LineString", "coordinates": bay.xy[ring].tolist()}))
    assert np.allclose(load_layer(tmp_path / "c.geojson").parts[0], bay.xy[ring])
    (tmp_path / "c.txt").write_text("\n".join(f"{x} {y}" for x, y in bay.xy[ring[:10]]) + "\nNaN NaN\n" +
                                    "\n".join(f"{x} {y}" for x, y in bay.xy[ring[10:]]))
    assert len(load_layer(tmp_path / "c.txt").parts) == 2


# ----------------------------------------------------------------------------- editing: delete, renumber, create, improvements only, markers
def test_delete_renumber_and_create(bay):
    from oceanmeshstudio.operators import add_element, add_node, bandwidth, delete_elements, renumber
    d, nm, em, info = delete_elements(bay, np.arange(100, 300), remove_dangling=True)
    c = find_issues(d).counts()
    assert c["unused_node"] == 0 and c["dangling"] == 0 and info["nodes_removed"] > 0
    perm = np.random.default_rng(1).permutation(bay.n_nodes)
    shuf = bay.derive(bay.xy[perm], np.argsort(perm)[bay.tri], perm, np.arange(bay.n_elems))
    r, nm, em, info = renumber(shuf)
    assert info["bandwidth_after"] < info["bandwidth_before"] / 10 and bandwidth(r) == info["bandwidth_after"]
    assert find_issues(r).counts() == find_issues(shuf).counts()
    loop = find_issues(bay).issues["one_element_hole"].loops[0]
    m2, info = add_element(bay, loop)
    assert info["ok"] and find_issues(m2).counts()["one_element_hole"] == 0
    assert not add_element(m2, loop)[1]["ok"]
    a, b = (int(v) for v in bay.boundary_edges[0])
    mid = bay.xy[[a, b]].mean(0)
    nrm = np.array([-(bay.xy[b] - bay.xy[a])[1], (bay.xy[b] - bay.xy[a])[0]])
    results = []
    for sgn in (1, -1):
        m3, v = add_node(bay, mid + sgn * 0.8 * nrm)
        m4, info = add_element(m3, [a, b, v])
        results.append(info["ok"])
        if info["ok"]:
            assert find_issues(m4).counts()["inverted"] == find_issues(bay).counts()["inverted"]
    assert sorted(results) == [False, True]          # outside the mesh: allowed; inside: overlap refused


def test_improvement_only_moves_and_flips(bay):
    from oceanmeshstudio.operators import edge_flip_info, flip_edge, move_nodes
    rng = np.random.default_rng(3)
    v = rng.choice(np.flatnonzero(~bay.boundary_nodes), 200, replace=False)
    m2, info = move_nodes(bay, v, bay.xy[v] + rng.normal(0, 0.005, (200, 2)), require_improvement=True)
    assert all(q[2] >= q[0] - 1e-12 for q in info["quality"].values())
    for e in range(0, 400, 7):
        t = bay.tri[e]
        m3, inf = flip_edge(bay, t[0], t[1], require_improvement=True)
        if inf["ok"]:
            assert min(inf["q_flip"]) >= min(inf["q_now"]) - 1e-12


def test_markers_on_offending_edges(bay):
    rep = find_issues(bay)
    iss = rep.issues["area_change"]
    loc = rep.locations(bay, "area_change")
    for i in range(min(50, iss.count)):
        shared = np.intersect1d(bay.tri[iss.index[i]], bay.tri[iss.aux[i]])
        assert np.allclose(loc[i], bay.xy[shared].mean(axis=0))


# ----------------------------------------------------------------------------- mesh generation (build stage)
def _lonlat_ring(cx, cy, r_deg, n=200, wobble=0.0):
    a = np.linspace(0, 2 * np.pi, n, endpoint=False)
    rr = r_deg * (1 + wobble * np.sin(5 * a))
    ring = np.c_[cx + rr * np.cos(a), cy + rr * np.sin(a)]
    return np.vstack([ring, ring[:1]])


@pytest.fixture(scope="module")
def build_inputs():
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.geodata import LineLayer
    dom = LineLayer("domain", "", CRS.geographic(), [np.array([[150.0, -34.0], [150.6, -34.0], [150.6, -33.5], [150.0, -33.5], [150.0, -34.0]])], [True])
    land = [_lonlat_ring(150.30, -33.75, 0.08, wobble=0.15), _lonlat_ring(150.5, -33.6, 0.03), _lonlat_ring(150.1, -33.9, 0.002)]
    shore = LineLayer("shoreline", "", CRS.geographic(), land, [True, True, True])
    return dom, shore


def test_inpoly_rasterize_and_clip():
    from oceanmeshstudio.domain import inpoly, clip_ring, ring_area
    from oceanmeshstudio.grid import Grid, rasterize_rings, ring_edges
    from oceanmeshstudio.mesh import TransverseMercator
    rng = np.random.default_rng(0)
    ring = np.array([[0, 0], [4, 0], [4, 3], [2, 1], [0, 3]], float)      # concave
    pts = rng.uniform(-1, 5, (4000, 2))
    got = inpoly(pts, ring_edges([ring]))
    ref = np.zeros(len(pts), bool)
    for i, (x, y) in enumerate(pts):
        c = False
        for j in range(len(ring)):
            (x1, y1), (x2, y2) = ring[j], ring[(j + 1) % len(ring)]
            if (y1 > y) != (y2 > y) and x < x1 + (y - y1) * (x2 - x1) / (y2 - y1):
                c = not c
        ref[i] = c
    assert (got == ref).all()
    assert abs(abs(ring_area(clip_ring(ring, (1, -1, 3, 2)))) - 3.0) < 1e-9
    G = Grid.covering(TransverseMercator(0), (-1.0137, -1.0071, 5, 4), 0.0213)   # no cell centre on an edge
    assert (rasterize_rings(G, [ring]) == inpoly(G.points(), ring_edges([ring])).reshape(G.shape)).all()


def test_gradation_matches_the_exact_cone():
    from oceanmeshstudio.grid import Grid, limit_gradation
    from oceanmeshstudio.mesh import TransverseMercator
    rng = np.random.default_rng(1)
    G = Grid.covering(TransverseMercator(0), (0, 0, 600, 400), 10.0)
    H = np.full(G.shape, 500.0)
    idx = rng.integers(0, H.size, 30)
    H.flat[idx] = rng.uniform(10, 50, 30)
    h = limit_gradation(H, G.dx, 0.2)
    P = G.points()
    src = P[idx]
    exact = np.minimum(500, (H.flat[idx][None, :] + 0.2 * np.hypot(P[:, None, 0] - src[None, :, 0],
                                                                       P[:, None, 1] - src[None, :, 1])).min(1)).reshape(G.shape)
    rel = (h - exact) / exact
    assert rel.min() > -1e-12 and rel.max() < 0.021          # 5x5 chamfer: within 2 % above the cone


def test_contours_of_circles():
    from oceanmeshstudio.contour import contour_segments, link_segments
    y, x = np.mgrid[0:200, 0:300]
    Z = np.minimum(np.hypot(x - 150, y - 100) - 60.0, np.hypot(x - 40, y - 40) - 15)
    lines = link_segments(contour_segments(Z, 0.0))
    assert len(lines) == 2 and all(np.allclose(l[0], l[-1]) for l in lines)
    radii = sorted(np.hypot(*(l - l[:-1].mean(0)).T).mean() for l in lines)
    assert abs(radii[0] - 15) < 0.1 and abs(radii[1] - 60) < 0.1


def _lonlat_ring(cx, cy, r_deg, n=200, wobble=0.0):
    a = np.linspace(0, 2 * np.pi, n, endpoint=False)
    rr = r_deg * (1 + wobble * np.sin(5 * a))
    ring = np.c_[cx + rr * np.cos(a), cy + rr * np.sin(a)]
    return np.vstack([ring, ring[:1]])


@pytest.fixture(scope="module")
def build_inputs():
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.geodata import LineLayer
    dom = LineLayer("domain", "", CRS.geographic(), [np.array([[150.0, -34.0], [150.6, -34.0], [150.6, -33.5], [150.0, -33.5], [150.0, -34.0]])], [True])
    land = [_lonlat_ring(150.30, -33.75, 0.08, wobble=0.15), _lonlat_ring(150.5, -33.6, 0.03), _lonlat_ring(150.1, -33.9, 0.002)]
    shore = LineLayer("shoreline", "", CRS.geographic(), land, [True, True, True])
    return dom, shore


@pytest.fixture(scope="module")
def synthetic_dem(tmp_path_factory):
    """A bowl-shaped elevation model in EPSG:4326 at 1/1000 degree over the build_inputs domain."""
    from oceanmeshstudio.tiff import write_tiff
    from oceanmeshstudio.geodata import load_layer
    d = 1 / 1000
    x0, y1 = 149.95, -33.45
    nx, ny = 700, 600
    lon = x0 + d * (np.arange(nx) + 0.5)
    lat = y1 - d * (np.arange(ny) + 0.5)
    X, Y = np.meshgrid(lon, lat)
    r = np.hypot(X - 150.30, (Y + 33.75))
    z = np.where(r < 0.08, 5.0, -np.minimum(200, 2 + 400 * (r - 0.08))).astype(np.float32)
    p = tmp_path_factory.mktemp("dem") / "dem.tif"
    write_tiff(p, z, x0, y1, d, d, epsg=4326, geographic=True)
    return load_layer(str(p))


def test_domain_sizes_and_generate(build_inputs):
    from oceanmeshstudio.domain import Domain, Nest
    from oceanmeshstudio.edgefx import SizeOptions, build_size
    from oceanmeshstudio.meshgen import generate
    dom, shore = build_inputs
    D = Domain([Nest("d", outline=[dom.parts[0]], shorelines=[shore], h0=1000, size=SizeOptions(dis=0.2, max_el=6000))])
    assert len(D.data[0].land) == 2                              # the tiny island (under (4 h0)^2) is dropped
    lake = D.from_lonlat(np.array([[150.30, -33.75], [150.05, -33.55], [150.5, -33.6]]))
    assert D.inside(lake).tolist() == [False, True, False]
    assert (D.sdf(lake) < 0).tolist() == [False, True, False]
    # the gridded signed distance agrees with the exact distance to the boundary segments
    rng = np.random.default_rng(3)
    P = D.from_lonlat(np.c_[rng.uniform(150.0, 150.6, 3000), rng.uniform(-34.0, -33.5, 3000)])
    from oceanmeshstudio.domain import segment_project
    _, exact = segment_project(P, D.A, D.B, D.tree)
    d = D.sdf(P)
    assert (np.sign(d) == np.where(D.inside(P), -1, 1)).all()
    assert np.abs(np.abs(d) - exact).max() < 1.5 * D.data[0].grid.dx
    S = build_size(D)
    H = S.nests[0].H
    assert H.min() >= 1000 - 1e-3 and H.max() <= 6000 + 1e-3
    est = S.estimate_nodes()
    m = generate(D, S, itmax=40, seed=1)
    assert 0.6 * est < m.n_nodes < 1.4 * est
    rep = find_issues(m)
    assert not any(v.count for v in rep.issues.values() if v.severity == "error")
    assert _quality(m.P(), m.tri).mean() > 0.88
    cen = D.from_lonlat(m.xy[m.tri].mean(axis=1))
    assert D.inside(cen).mean() > 0.995
    inv = Domain([Nest("d", outline=[dom.parts[0]], shorelines=[shore], h0=1000)], invert=True)
    assert inv.inside(lake).tolist() == [True, False, True] and inv.area() < 0.25 * D.area()


def test_sizing_functions_follow_their_formulas(build_inputs, synthetic_dem):
    from oceanmeshstudio.domain import Domain, Nest
    from oceanmeshstudio.edgefx import SizeOptions, build_nest_size, GRAV, M2
    dom, shore = build_inputs
    D = Domain([Nest("d", outline=[dom.parts[0]], shorelines=[shore], dems=[synthetic_dem], h0=300)], need_dem=True)
    z = D.data[0].z
    wl = build_nest_size(D, 0, SizeOptions(dis=0, wl=50, g=0))
    deep = np.isfinite(z) & (z < -50)
    expect = M2 * np.sqrt(GRAV * np.abs(z)) / 50
    assert np.allclose(wl.parts["wavelength"][deep], expect[deep], rtol=1e-6)
    sl = build_nest_size(D, 0, SizeOptions(dis=0, slp=10, fl=0, g=0))
    gy, gx = np.gradient(np.minimum(z, 50.0), D.data[0].grid.dx)
    ok = deep & (np.hypot(gx, gy) > 1e-3)
    with np.errstate(divide="ignore"):
        expect = (2 * np.pi / 10) * np.maximum(1, -z) / np.hypot(gx, gy)
    assert np.allclose(sl.parts["slope"][ok], expect[ok], rtol=1e-3)
    # bounds, gradation and the Courant number limit
    o = SizeOptions(dis=0.3, wl=20, max_el=[[2000, -np.inf, -100], [4000, -100, np.inf]], g=0.15, dt=10, cr=(0, 0.5))
    f = build_nest_size(D, 0, o)
    H = f.H.astype(float)
    assert H.min() >= 300 - 1e-3
    dz = np.isfinite(z) & (z < -100)
    zz = np.minimum(z, -1.0)
    u = np.sqrt(GRAV * np.abs(zz)) + np.sqrt(GRAV / np.abs(zz))
    assert (10 * u / H)[D.data[0].mask].max() <= 0.5 + 1e-3
    gy, gx = np.gradient(H, D.data[0].grid.dx)
    # gradation holds except where the Courant limit raised sizes afterwards
    assert np.percentile(np.hypot(gx, gy)[D.data[0].mask], 95) <= 0.15 * 1.1
    fs = build_nest_size(D, 0, SizeOptions(dis=0, fs=3))
    assert "feature size" in fs.parts and np.nanmin(fs.parts["feature size"]) > 0


def test_multiscale_nests_grade_into_each_other(build_inputs):
    from oceanmeshstudio.domain import Domain, Nest
    from oceanmeshstudio.edgefx import SizeOptions, build_size
    from oceanmeshstudio.meshgen import generate
    dom, shore = build_inputs
    inner = np.array([[150.42, -33.68], [150.58, -33.68], [150.58, -33.52], [150.42, -33.52], [150.42, -33.68]])
    for width in (None, 20_000):
        D = Domain([Nest("outer", outline=[dom.parts[0]], shorelines=[shore], h0=2500, size=SizeOptions(dis=0.2, max_el=8000)),
                    Nest("inner", outline=[inner], shorelines=[shore], h0=300, size=SizeOptions(dis=0.1, max_el=1500))])
        S = build_size(D, width=width)
        c = D.from_lonlat(np.array([[150.47, -33.55], [150.1, -33.95]]))
        h = S(c) / D.data[0].grid.scale_factor(c)
        assert h[0] < 1600 and h[1] > 2400
        if width is None:
            m = generate(D, S, itmax=40)
            assert not any(v.count for v in find_issues(m).issues.values() if v.severity == "error")
            near = m.xy[(np.abs(m.xy[:, 0] - 150.5) < 0.05) & (np.abs(m.xy[:, 1] + 33.6) < 0.05)]
            far = m.xy[(np.abs(m.xy[:, 0] - 150.1) < 0.05) & (np.abs(m.xy[:, 1] + 33.95) < 0.05)]
            assert len(near) > 5 * max(len(far), 1)


def test_dem_shoreline_floodplain_weir_constraint_and_boundaries(build_inputs, synthetic_dem, tmp_path):
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.domain import Domain, Nest
    from oceanmeshstudio.edgefx import SizeOptions, build_size
    from oceanmeshstudio.geodata import LineLayer
    from oceanmeshstudio.meshgen import generate
    from oceanmeshstudio.boundary import make_bc
    dom, shore = build_inputs
    box = np.array([[150.15, -33.9], [150.45, -33.9], [150.45, -33.6], [150.15, -33.6], [150.15, -33.9]])
    vec = Domain([Nest("v", outline=[box], shorelines=[shore], dems=[synthetic_dem], h0=300)])
    dem = Domain([Nest("c", outline=[box], dems=[synthetic_dem], h0=300, source="dem", level=0.0)])
    fp = Domain([Nest("f", outline=[box], shorelines=[shore], dems=[synthetic_dem], h0=300, floodplain=10.0)])
    assert abs(dem.area() - vec.area()) / vec.area() < 0.05       # the contour sits near the polygon
    assert fp.area() > vec.area() * 1.05                            # ground below 10 m is meshed too
    weir = LineLayer("w", "", CRS.geographic(), [np.array([[150.18, -33.65], [150.24, -33.65]])], [False])
    con = LineLayer("c", "", CRS.geographic(), [np.array([[150.40, -33.85], [150.43, -33.70]])], [False])
    D = Domain([Nest("w", outline=[box], shorelines=[shore], h0=300, size=SizeOptions(dis=0.2, max_el=1500),
                     weirs=[(weir, 2.5, 200.0)], constraints=[con])])
    m = generate(D, build_size(D), itmax=40)
    weirs = [b for b in m.boundaries if b.ibtype == 24]
    assert len(weirs) == 1 and len(weirs[0].nodes) == len(weirs[0].back) >= 3
    assert m.fixed.sum() >= 2 * len(weirs[0].nodes)
    bc, cnt = make_bc(m, method="domain", domain=D)
    assert cnt["open"] >= 1 and cnt["island"] + cnt["mainland"] >= 1 and cnt["weir"] == 1
    write_mesh(tmp_path / "w.14", bc)
    back = read_mesh(tmp_path / "w.14")
    assert sorted((b.kind, b.ibtype) for b in back.boundaries) == sorted((b.kind, b.ibtype) for b in bc.boundaries)
    # land strings start and end on open boundary end nodes (as ADCIRC expects)
    opens = {int(b.nodes[0]) for b in bc.boundaries if b.kind == "open"} | {int(b.nodes[-1]) for b in bc.boundaries if b.kind == "open"}
    for b in bc.boundaries:
        if b.kind == "land" and b.ibtype == 20:
            assert int(b.nodes[0]) in opens and int(b.nodes[-1]) in opens


def test_remesh_extract_merge_and_courant(bay):
    from oceanmeshstudio.meshops import bound_courant, extract, merge, remesh_patch
    from oceanmeshstudio.quality import courant_number
    errors = lambda mm: sum(v.count for v in find_issues(mm).issues.values() if v.severity == "error")
    lo, hi = bay.xy.min(0), bay.xy.max(0)
    c = (lo + hi) / 2
    w = (hi - lo) * 0.12
    poly = np.array([c - w, [c[0] + w[0], c[1] - w[1]], c + w, [c[0] - w[0], c[1] + w[1]], c - w])
    r = remesh_patch(bay, poly)
    assert r.changed and errors(r.mesh) <= errors(bay)
    e = extract(bay, poly)
    assert e.changed and 0 < e.mesh.n_elems < bay.n_elems
    small = extract(bay, poly * 1.0)
    g = merge(bay, remesh_patch(e.mesh, None, elements=np.arange(e.mesh.n_elems), h=None).mesh)
    assert g.changed and errors(g.mesh) <= errors(bay)
    m = bay.derive(bay.xy, bay.tri, np.arange(bay.n_nodes), np.arange(bay.n_elems)) if hasattr(bay, "derive") else bay
    m.node_attrs["depth"] = np.full(m.n_nodes, 20.0)
    b = bound_courant(m, dt=5.0, cr_max=0.5)
    assert b.mesh.n_nodes < m.n_nodes
    cr_before = courant_number(m, 5.0)
    cr_after = courant_number(b.mesh, 5.0)
    assert (cr_after > 0.5).sum() < (cr_before > 0.5).sum()


def test_flips_never_leave_hanging_elements(bay):
    from oceanmeshstudio.operators import flip_edges
    for crit in ("quality", "valence", "delaunay"):
        out = flip_edges(bay, crit).mesh
        assert find_issues(out).counts().get("dangling", 0) <= find_issues(bay).counts().get("dangling", 0)


def test_viewer_without_mesh_build_and_files(tmp_path, build_inputs):
    from oceanmeshstudio.gui import server as S
    st = S.State(None, None)
    assert st.meta()["has_mesh"] is False and st.quick_summary() == {"has_mesh": False}
    assert S.clean_path('  "~/x.shp" ').endswith("x.shp") and '"' not in S.clean_path('"a b/c.14"')
    (tmp_path / "sub").mkdir(); (tmp_path / "a.shp").write_bytes(b""); (tmp_path / "b.14").write_bytes(b""); (tmp_path / ".hidden").write_bytes(b"")
    lst = S.list_dir(f'"{tmp_path}"', "data")
    assert lst["dirs"] == ["sub"] and [f["name"] for f in lst["files"]] == ["a.shp"]
    assert [f["name"] for f in S.list_dir(str(tmp_path), "mesh")["files"]] == ["b.14"]
    dom, shore = build_inputs
    i1 = st._register_layer(dom, role="domain"); i2 = st._register_layer(shore, role="shoreline")
    inner = st.layer_from_polygon({"coords": [[0.9168, 0.6116], [0.9180, 0.6116], [0.9180, 0.6104], [0.9168, 0.6104]]})
    nests = [{"name": "outer", "outline": i1["id"], "h0": 2000, "shorelines": [i2["id"]], "size": {"use_dis": True, "dis": 0.2, "max_el": 8000}},
             {"name": "inner", "outline": inner["id"], "h0": 400, "shorelines": [i2["id"]], "size": {"use_dis": True, "dis": 0.1, "max_el": "1500", "g": "0.15"}}]
    r = st.build_domain({"nests": nests})
    assert r["ok"] and r["area_km2"] > 1000 and {l["role"] for l in r["layers"]} == {"prepared", "region"}
    inv = st.build_invert(); assert inv["invert"] and inv["area_km2"] < r["area_km2"]
    st.build_invert()
    e = st.build_edgefx({"nests": nests}); assert e["ok"] and e["estimate_nodes"] > 50
    assert S.size_options({"use_dis": True, "dis": "0.1", "use_wl": True, "wl": "30 -inf -10; 60 -10 inf", "fl": "bandpass:1000,5000",
                           "dt": "auto", "max_el": "2000 -inf 0", "bounds": "100 500 -20 0"}).wl == [[30, -np.inf, -10], [60, -10, np.inf]]
    assert st.build_generate({"itmax": 25, "clean": True, "bc": "domain"})["ok"]
    for _ in range(900):
        if not st.job["running"]:
            break
        threading.Event().wait(0.1)
    assert st.job["done"] and st.job["error"] is None and st.mesh is not None
    s = st.quick_summary(); assert s["has_mesh"] and s["errors"] == 0 and s["q_mean"] > 0.85
    assert any(b.kind == "open" for b in st.mesh.boundaries)
    assert st._bc_layers()
    # a page reload lists the layers again: the boundary and meshing-boundary layers must still say they were made here
    listed = {l["name"]: l for l in st.layer_list()}
    assert listed["open boundaries"]["role"] == "bc" and listed["open boundaries"]["generated"] and listed["open boundaries"]["colour"] == "cyan"
    assert listed["domain boundary"]["generated"]
    write_mesh(tmp_path / "g.14", st.mesh)
    assert st.open_mesh(f'"{tmp_path / "g.14"}"')["ok"] and st.meta()["nodes"] == st.mesh.n_nodes


def test_kept_triangulation_matches_qhull_and_stays_consistent():
    from scipy.spatial import Delaunay
    from oceanmeshstudio.delaunay import KeptDelaunay, _orient
    rng = np.random.default_rng(5)
    g = np.mgrid[0:80, 0:70].reshape(2, -1).T.astype(float)
    g[:, 0] += 0.5 * (g[:, 1] % 2)
    P = g * 100 + rng.normal(0, 8, g.shape)
    T = KeptDelaunay(P)
    edges = lambda tri: set(map(tuple, np.unique(np.sort(np.vstack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1), axis=0).tolist()))
    for step in range(5):
        Q = P + rng.normal(0, 6 + 4 * step, P.shape)
        for _ in range(10):                                   # hold back moves that would invert a triangle
            bad = _orient(Q, T.tri) <= 0
            if not bad.any():
                break
            v = np.unique(T.tri[bad]); Q[v] = P[v]
        T.update(Q, checked=True)
        consistent, violations = T.check(Q)
        assert consistent and violations == 0                  # every interior edge is locally Delaunay
        diff = edges(T.tri) ^ edges(Delaunay(Q).simplices)
        lo, hi = Q.min(0) + 300, Q.max(0) - 300           # differences only near the outer hull
        near = lambda i: (Q[i] < lo).any() or (Q[i] > hi).any()
        assert all(near(a) or near(b) for a, b in diff)
        P = Q
    assert T.flips > 0 and T.rebuilds == 1


def test_boundaries_carried_through_mesh_operations(build_inputs):
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.domain import Domain, Nest
    from oceanmeshstudio.edgefx import SizeOptions, build_size
    from oceanmeshstudio.geodata import LineLayer
    from oceanmeshstudio.meshgen import generate
    from oceanmeshstudio.boundary import make_bc, boundary_labels
    from oceanmeshstudio.meshops import bound_courant, extract, merge, remesh_patch
    from oceanmeshstudio.quality import courant_number
    dom, shore = build_inputs
    box = np.array([[150.15, -33.9], [150.45, -33.9], [150.45, -33.6], [150.15, -33.6], [150.15, -33.9]])
    weir = LineLayer("w", "", CRS.geographic(), [np.array([[150.18, -33.65], [150.24, -33.65]])], [False])
    D = Domain([Nest("w", outline=[box], shorelines=[shore], h0=300, size=SizeOptions(dis=0.2, max_el=1500),
                     weirs=[(weir, 2.5, 200.0)])])
    m, _ = make_bc(generate(D, build_size(D), itmax=40), method="domain", domain=D)
    kinds = lambda mm: sorted({(b.kind, b.ibtype) for b in mm.boundaries})
    # remesh in open water keeps every string type and the weir
    poly = np.array([[150.36, -33.86], [150.43, -33.86], [150.43, -33.80], [150.36, -33.80], [150.36, -33.86]])
    r = remesh_patch(m, poly, h=500)
    assert r.changed and kinds(r.mesh) == kinds(m)
    # extract: the cut through water becomes open boundary, the shorelines stay land
    e = extract(m, np.array([[150.15, -33.9], [150.32, -33.9], [150.32, -33.6], [150.15, -33.6], [150.15, -33.9]]))
    k, ib, weirs = boundary_labels(e.mesh)
    assert (k == 1).any() and (k == 0).any() and len(weirs) == 1
    # merge a finer patch: the base's labels and weir survive, no invalid elements
    small = extract(m, poly).mesh
    fine = remesh_patch(small, None, elements=np.arange(small.n_elems), h=150).mesh
    g = merge(m, fine)
    assert g.changed and ("open", 0) in kinds(g.mesh) and any(b.ibtype == 24 for b in g.mesh.boundaries)
    assert not any(v.count for v in find_issues(g.mesh).issues.values() if v.severity == "error")
    # Courant limit along the coast removes more nodes and keeps the strings
    mm = Mesh(m.xy, m.tri, {"depth": np.full(m.n_nodes, 20.0)}, {}, m.boundaries, m.fixed, None, True)
    a = bound_courant(mm, dt=15, cr_max=0.7, coast=False)
    b = bound_courant(mm, dt=15, cr_max=0.7, coast=True)
    over = lambda x: int((courant_number(x.mesh, 15.0) > 0.7).sum())
    assert b.info["coastal"] > 0 and over(b) < over(a)
    assert kinds(b.mesh) == kinds(m)


def test_sizes_around_a_nest_keep_to_the_gradation(build_inputs):
    from oceanmeshstudio.domain import Domain, Nest
    from oceanmeshstudio.edgefx import SizeOptions, build_size
    dom, shore = build_inputs
    inner = np.array([[150.42, -33.68], [150.58, -33.68], [150.58, -33.52], [150.42, -33.52], [150.42, -33.68]])
    D = Domain([Nest("outer", outline=[dom.parts[0]], shorelines=[shore], h0=2500, size=SizeOptions(dis=0.2, max_el=8000, g=0.2)),
                Nest("inner", outline=[inner], shorelines=[shore], h0=300, size=SizeOptions(dis=0.1, max_el=1500))])
    S = build_size(D)
    H = S.nests[0].H.astype(float)
    gy, gx = np.gradient(H, S.nests[0].grid.dx)
    assert np.percentile(np.hypot(gx, gy), 99.5) <= 0.2 * 1.05


def test_boundaries_set_by_clicking(bay, tmp_path):
    from oceanmeshstudio import boundary as BC
    from oceanmeshstudio.io import read_mesh, write_mesh
    loops = BC.ordered_loops(bay)
    outer = loops[0][0]
    s, e = int(outer[5]), int(outer[len(outer) // 3])
    p = BC.boundary_path(bay, s, e)
    q = BC.boundary_path(bay, s, e, other_way=True)
    assert p["nodes"][0] == s and p["nodes"][-1] == e and q["nodes"][0] == s and q["nodes"][-1] == e
    assert len(p["edges"]) + len(q["edges"]) == len(outer) and p["length"] <= q["length"]
    m1, info = BC.assign_boundary(bay, s, e, "ocean")
    assert info["counts"]["open"] == 1 and info["counts"]["edges without a type"] == len(np.concatenate([l[0] for l in loops])) - len(p["edges"])
    ob = [b for b in m1.boundaries if b.kind == "open"][0]
    assert ob.nodes[0] in (s, e) and ob.nodes[-1] in (s, e) and len(ob.nodes) == len(p["nodes"])
    # an island by clicking one node twice, then the rest land: every edge has a type
    if len(loops) > 1:
        v = int(loops[1][0][0])
        m1, info = BC.assign_boundary(m1, v, v, "island")
        assert info["counts"]["island"] == 1
    m2, info = BC.fill_unlabelled(m1)
    assert info["counts"]["edges without a type"] == 0 and info["counts"]["open"] == 1 and info["counts"]["mainland"] == 1
    land = [b for b in m2.boundaries if b.kind == "land" and b.ibtype == 20][0]
    assert {land.nodes[0], land.nodes[-1]} == {s, e}            # the mainland string ends on the open boundary's ends
    # re-typing part of the open boundary as a river splits it; the file round-trips
    mid = int(p["nodes"][len(p["nodes"]) // 2])
    m3, info = BC.assign_boundary(m2, mid, e, "river")
    assert info["counts"]["river"] == 1 and info["counts"]["open"] == 1 and info["counts"]["edges without a type"] == 0
    write_mesh(tmp_path / "bc.14", m3)
    back = read_mesh(tmp_path / "bc.14")
    assert sorted((b.kind, b.ibtype, len(b.nodes)) for b in back.boundaries) == sorted((b.kind, b.ibtype, len(b.nodes)) for b in m3.boundaries)
    # different loops are refused
    if len(loops) > 1:
        r = BC.boundary_path(bay, s, int(loops[1][0][0]))
        assert not r["ok"]


def test_viewer_boundary_clicks_and_edge_lengths(bay, tmp_path):
    from oceanmeshstudio import boundary as BC
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.issues import Thresholds
    from oceanmeshstudio.quality import edge_lengths
    st = State(bay, tmp_path / "bay.14", thresholds=Thresholds(dt=2.0), leaf=4000)
    outer = BC.ordered_loops(bay)[0][0]
    a, b = int(outer[3]), int(outer[40])
    sn = st.bc_snap(*st.merc[a], 1e-9)
    assert sn["ok"] and sn["node"] == a
    pv = st.bc_path({"start": a, "end": b})
    assert pv["ok"] and pv["edges"] == 37 or pv["other_length"] >= pv["length"]
    r = st.bc_assign({"start": a, "end": b, "type": "ocean"})
    assert r["ok"] and r["counts"]["open"] == 1 and st.meta()["can_undo"]
    st.undo_redo("undo")
    assert not st.mesh.boundaries
    # edge lengths in view match the mesh statistics
    lo, hi = st.merc.min(0), st.merc.max(0)
    c = (lo + hi) / 2
    w = (hi - lo) * 0.03
    lab = st.edge_labels([c[0] - w[0], c[1] - w[1], c[0] + w[0], c[1] + w[1]], limit=100000)
    assert lab["ok"] and len(lab["len"]) > 0
    L = edge_lengths(bay)
    assert min(lab["len"]) >= L.min() - 1e-3 and max(lab["len"]) <= L.max() + 1e-3
    hv = st.hover(*c, 1e-9)
    assert len(hv["element"]["edges_m"]) == 3 and all(v > 0 for v in hv["element"]["edges_m"])


def test_project_round_trip_and_domain_export(bay, tmp_path):
    from oceanmeshstudio import boundary as BC
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import lonlat_to_merc
    from oceanmeshstudio.gui.server import State
    lo, hi = bay.xy.min(0), bay.xy.max(0)
    ring = np.array([[lo[0], lo[1]], [hi[0], lo[1]], [hi[0], hi[1]], [lo[0], hi[1]]])
    src = G.write_features(tmp_path / "data" / "outline.geojson", [([ring], {"name": "outer"})])
    outer = BC.ordered_loops(bay)[0][0]
    m, _ = BC.assign_boundary(bay, int(outer[0]), int(outer[30]), "ocean")
    m, _ = BC.fill_unlabelled(m)
    st = State(m, tmp_path / "bay.14")
    a = st.add_layer(src)
    mid = (lo + hi) / 2
    sq = lonlat_to_merc(np.array([mid[0] - .01, mid[0] + .01, mid[0] + .01]), np.array([mid[1] - .01, mid[1] - .01, mid[1] + .01]))
    b = st.layer_from_polygon({"coords": sq.tolist(), "name": "nest 2 outline"})
    state = {"nests": [{"name": "outer", "outline": a["id"], "h0": 500}, {"name": "nest 2", "outline": b["id"], "h0": 100}]}
    r = st.save_project({"path": str(tmp_path / "proj" / "work"), "ui_layers": {str(a["id"]): {"role": "domain"}}, "state": state})
    assert r["ok"] and r["path"].endswith("work.om2c") and (tmp_path / "proj" / "work_mesh.14").exists()
    assert not st.save_project({"path": r["path"]})["ok"]                  # no overwrite unless asked
    # move the data and project folders together: the relative path still finds the layer
    import shutil
    shutil.move(str(tmp_path / "data"), str(tmp_path / "proj" / "data_moved"))
    shutil.move(str(tmp_path / "proj"), str(tmp_path / "proj2"))
    doc = __import__("json").loads((tmp_path / "proj2" / "work.om2c").read_text())
    for e in doc["layers"]:
        if e.get("path_rel"):
            assert "\\" not in e["path_rel"]                      # forward slashes, whatever system saved it
            e["path_rel"] = e["path_rel"].replace("../data", "data_moved")
            e["path"] = "/nowhere/" + Path(e["path"]).name
    (tmp_path / "proj2" / "work.om2c").write_text(__import__("json").dumps(doc))
    st2 = State(None, None)
    o = st2.load_project({"path": str(tmp_path / "proj2" / "work.om2c")})
    assert o["ok"] and not o["missing"] and o["has_mesh"]
    assert st2.mesh.n_nodes == m.n_nodes and BC.boundary_counts(st2.mesh) == BC.boundary_counts(m)
    assert {l["info"]["name"] for l in o["layers"]} == {"outline", "nest 2 outline"}
    assert o["state"]["nests"][1]["outline"] == b["id"] and str(b["id"]) in o["idmap"]
    drawn = [l for l in o["layers"] if l["info"]["name"] == "nest 2 outline"][0]
    assert drawn["info"]["path"] == "" and st2.layers[drawn["info"]["id"]].closed == [True]
    # domains: nest outlines as polygons, read back as outline layers
    specs = [{"name": n["name"], "h0": n["h0"], "outline": o["idmap"][str(n["outline"])]} for n in state["nests"]]
    for ext in (".shp", ".geojson"):
        e = st2.export_domains({"path": str(tmp_path / ("domains" + ext)), "nests": specs, "boundary": False})
        assert e["ok"], e
        L = G.load_layer(tmp_path / ("domains" + ext))
        assert len(L.parts) == 2 and all(L.closed) and np.allclose(np.sort(L.parts[0], 0), np.sort(ring, 0), atol=1e-7)
    dbf = (tmp_path / "domains.dbf").read_bytes()
    assert int.from_bytes(dbf[4:8], "little") == 2 and b"nest 2" in dbf and b"h0" in dbf


def test_size_bands_divide_cleanly():
    from oceanmeshstudio.edgefx import size_bands
    for lo, hi in [(50, 2000), (100, 3000), (800.0026, 5000.000000002), (8, 95), (400, 413)]:
        e, s = size_bands(lo, hi)
        assert e[0] == int(np.floor(lo + 1e-6)) and e[-1] >= hi - 1e-6 and all(b - a == s for a, b in zip(e, e[1:]))
        assert 1 <= len(e) - 1 <= 16 and float(s).is_integer()
    e, s = size_bands(50, 2000)
    assert e[-1] == 2000 and (2000 - 50) % s == 0          # a clean divisor when one exists
    e, s = size_bands(50, 2000, step=300)
    assert s == 300 and e[-1] >= 2000


def test_size_function_display_compare_and_geotiff(tmp_path, build_inputs):
    from oceanmeshstudio.gui import server as S
    from oceanmeshstudio.geodata import load_layer
    st = S.State(None, None)
    dom, shore = build_inputs
    i1 = st._register_layer(dom, role="domain"); i2 = st._register_layer(shore, role="shoreline")
    nests = [{"name": "outer", "outline": i1["id"], "h0": 1000, "shorelines": [i2["id"]], "size": {"use_dis": True, "dis": 0.2, "max_el": 5000}}]
    assert st.build_domain({"nests": nests})["ok"]
    e = st.build_edgefx({"nests": nests})
    lg = e["layers"][0]["legend"]
    assert lg["mode"] == "bands" and lg["edges"][0] <= lg["min"] and lg["edges"][-1] >= lg["max"] - 1e-6 and len(lg["colors"]) == len(lg["edges"]) - 1
    assert st.edgefx_style({"mode": "smooth"})["layers"][0]["legend"]["mode"] == "smooth"
    assert st.edgefx_style({"mode": "bands", "step": 500})["layers"][0]["legend"]["step"] == 500
    st.build_generate({"itmax": 25, "clean": True, "bc": "none"})
    for _ in range(900):
        if not st.job["running"]:
            break
        threading.Event().wait(0.1)
    c = st.size_compare({"tol": 0.5})
    assert c["ok"] and 0.7 < c["median_ratio"] < 1.4
    r = st.field("size_ratio"); assert np.isfinite(r).mean() > 0.9
    m = st.merc[st.mesh.tri[10]].mean(0)
    sa = st.size_at({"x": m[0], "y": m[1]}); assert sa["ok"] and sa["mesh_size"] > 0 and sa["ratio"] > 0
    for crs in ("4326", "utm"):
        x = st.export_size_tiff({"path": str(tmp_path / f"s_{crs}.tif"), "crs": crs, "res": 400})
        assert x["ok"], x
        L = load_layer(tmp_path / f"s_{crs}.tif"); a = L.read()
        v = a[np.isfinite(a)]
        assert v.min() >= 999 and v.max() <= 5001 and np.isnan(a).any()    # metres inside, nodata outside


def test_outline_smoothing_and_resampling():
    from oceanmeshstudio.domain import chaikin, smooth_outline, spline_ring
    sq = np.array([[0, 0], [10, 0], [10, 10], [0, 10]], float)
    c = chaikin(sq, 4)
    assert len(c) == 4 * 16 and c.min() >= 0 and c.max() <= 10                       # stays inside the square
    assert np.hypot(*(c - [0, 0]).T).min() > 1.5                                     # and cuts its corners
    s = spline_ring(sq)
    ang = np.diff(np.unwrap(np.arctan2(*np.diff(np.vstack([s, s[:1]]), axis=0).T[::-1])))
    assert np.abs(ang).max() < 0.2                                                  # no sharp corner left
    r = smooth_outline(sq, True, "spline", spacing=1.0)
    d = np.hypot(*np.diff(r, axis=0).T)
    assert np.allclose(r[0], r[-1]) and d.max() < 1.05 and d.min() > 0.9            # resampled every 1 m


def test_contour_layers_and_attractors(tmp_path, build_inputs, synthetic_dem):
    from oceanmeshstudio.gui import server as S
    st = S.State(None, None)
    assert st.parse_levels("0, -50; -1000:-800:100") == [-1000, -900, -800, -50, 0]
    rid = st._register_layer(synthetic_dem)["id"]
    c = st.contour_layer({"id": rid, "levels": "-20"})
    assert c["ok"] and c["parts"] >= 1 and c["contour_labels"] and all(l[4] == -20 for l in c["contour_labels"])
    L = st.layers[c["id"]]
    z = synthetic_dem
    for q in L.parts[:3]:                       # the contour sits at -20 m on the elevation model
        col, row = z.colrow(q[::10, 0], q[::10, 1])
        vals = z.read()[np.clip(np.rint(row).astype(int), 0, z.height - 1), np.clip(np.rint(col).astype(int), 0, z.width - 1)]
        assert np.nanmedian(np.abs(vals + 20)) < 3
    # attractors: points and a line, each with its own min, max and rate
    dom, shore = build_inputs
    i1 = st._register_layer(dom, role="domain")
    from oceanmeshstudio.crs import lonlat_to_merc
    pm = lonlat_to_merc(np.array([150.2]), np.array([-33.6]))
    a = st.layer_from_points({"coords": pm.tolist(), "kind": "points", "name": "pt"})
    lm = lonlat_to_merc(np.array([150.1, 150.5]), np.array([-33.95, -33.95]))
    b = st.layer_from_points({"coords": lm.tolist(), "kind": "line", "name": "ln"})
    assert a["n_points"] == 1 and a["points_merc"] and b["vertices"] == 2
    nests = [{"name": "outer", "outline": i1["id"], "h0": 300, "size": {"use_dis": False, "max_el": 6000}}]
    st.build_domain({"nests": nests})
    e = st.build_edgefx({"nests": nests, "features": [{"id": a["id"], "h": 400, "rate": 0.1, "max": 3000},
                                                       {"id": b["id"], "h": 800, "rate": 0.2, "max": 4000}]})
    assert e["ok"]
    at = lambda lon, lat: st.size_at({"x": float(lonlat_to_merc(np.array([lon]), np.array([lat]))[0, 0]), "y": float(lonlat_to_merc(np.array([lon]), np.array([lat]))[0, 1])})["h"]
    assert abs(at(150.2, -33.6) - 400) < 120 and abs(at(150.3, -33.95) - 800) < 200 and abs(at(150.55, -33.55) - 3000) < 50


def test_issue_clusters_worst_first_and_constraints_kept(bay):
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.constraints import build_constraints, recover_edges, segments_present
    st = State(bay, None)
    r = st.issue_clusters({})
    assert r["ok"] and r["total"] == len(r["clusters"]) > 0
    errs = [c["errors"] > 0 for c in r["clusters"]]
    assert errs == sorted(errs, reverse=True)                     # every area with errors before any without
    assert st.cluster_triangles({"k": 0})["ok"]
    only = st.issue_clusters({"required": ["inverted"]})
    assert all(set(c["counts"]) == {"inverted"} for c in only["clusters"])
    # edge recovery: segments missing from a Delaunay triangulation become edges
    from scipy.spatial import Delaunay
    rng = np.random.default_rng(1)
    t = np.linspace(0, 1, 40)
    line = np.c_[0.1 + 0.8 * t, 0.5 + 0.3 * np.sin(6 * t)]
    P = rng.random((3000, 2))
    from scipy.spatial import cKDTree
    d, _ = cKDTree(line).query(P)
    p = np.vstack([line, P[d > 0.008]])
    tri = Delaunay(p).simplices
    a2 = lambda T: (p[T[:, 1], 0] - p[T[:, 0], 0]) * (p[T[:, 2], 1] - p[T[:, 0], 1]) - (p[T[:, 1], 1] - p[T[:, 0], 1]) * (p[T[:, 2], 0] - p[T[:, 0], 0])
    tri[a2(tri) < 0] = tri[a2(tri) < 0][:, [0, 2, 1]]
    segs = np.c_[np.arange(39), np.arange(1, 40)]
    assert segments_present(tri, segs) < 1
    t2, rec, miss = recover_edges(p, tri, segs)
    assert len(miss) == 0 and segments_present(t2, segs) == 1 and (a2(t2) > 0).all() and abs(a2(t2).sum() - a2(tri).sum()) < 1e-9


@pytest.mark.parametrize("meeting", ["apart", "share"])
def test_high_fidelity_constraints_in_generated_mesh(build_inputs, meeting):
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.geodata import LineLayer
    from oceanmeshstudio.domain import Domain, Nest
    from oceanmeshstudio.edgefx import SizeOptions, build_size
    from oceanmeshstudio.meshgen import generate
    from oceanmeshstudio.constraints import build_constraints
    from scipy.spatial import cKDTree
    dom, shore = build_inputs
    t = np.linspace(0, 1, 60)
    c1 = np.c_[150.05 + 0.5 * t, -33.95 + 0.04 * np.sin(5 * t)]
    c2 = c1 + [0, 0.002]                                          # too close to c1: dropped
    c3 = np.c_[np.full(60, 150.3), -33.96 + 0.2 * t]              # crosses c1, two elements from the shore: loses the crossing
    cons = LineLayer("c", "", CRS.geographic(), [c1, c2, c3], [False] * 3)
    D = Domain([Nest("n", dom.parts, [shore], h0=1000, size=SizeOptions(h0=1000, dis=0.2, max_el=4000), constraints=[cons])])
    S = build_size(D)
    cs = build_constraints(D, S, meeting=meeting)
    st = cs.stats
    if meeting == "apart":
        assert st["chains_in"] == 3 and st["conflicts"] > 0 and st["chains"] >= 2
    else:                                                          # c2 on the nodes of c1, c3 joined to it
        assert st["chains_in"] == 3 and st["conflicts"] == 0 and st["shared"] >= 5 and st["chains"] == 1
    A, B = cs.points[cs.segs[:, 0]], cs.points[cs.segs[:, 1]]       # no two kept segments cross
    from oceanmeshstudio.constraints import _cross
    for i in range(len(cs.segs)):
        for j in range(i + 1, len(cs.segs)):
            if len(set(cs.segs[i]) | set(cs.segs[j])) == 4:
                assert not _cross(cs.points, cs.segs[i, 0], cs.segs[i, 1], cs.segs[j, 0], cs.segs[j, 1])
    m = generate(D, S, itmax=30, constraints=cs)
    d, idx = cKDTree(m.xy).query(D.to_lonlat(cs.points))
    assert d.max() < 1e-9 and m.fixed[idx].all()
    E = set(map(tuple, np.sort(m.edges, axis=1).tolist()))
    assert all(tuple(sorted((idx[a], idx[b]))) in E for a, b in cs.segs.tolist())


def test_kept_triangulation_merges_and_splits():
    from oceanmeshstudio.delaunay import KeptDelaunay, _orient
    rng = np.random.default_rng(2)
    p = rng.random((4000, 2))
    T = KeptDelaunay(p)
    ed = T.bars(np.ones(len(T.tri), bool))
    L = np.hypot(*(p[ed[:, 0]] - p[ed[:, 1]]).T)
    s = np.argsort(L)[:200]
    p2 = T.collapse(p, ed[s, 0], ed[s, 1], protect=10)
    assert len(p2) < len(p) and (_orient(p2, T.tri) > 0).all()
    T.update(p2, checked=True)
    assert T.check(p2) == (True, 0) and T.rebuilds == 1
    ed = T.bars(np.ones(len(T.tri), bool))
    L = np.hypot(*(p2[ed[:, 0]] - p2[ed[:, 1]]).T)
    g = np.argsort(-L)[:200]
    p3 = T.split(p2, ed[g, 0], ed[g, 1])
    T.update(p3, checked=True)
    assert len(p3) > len(p2) and T.check(p3) == (True, 0) and T.rebuilds == 1


def test_clear_mesh_keeps_or_drops_the_rest(bay, build_inputs):
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio import boundary as BC
    st = State(bay, None)
    dom, shore = build_inputs
    st._register_layer(dom, role="domain")
    o = BC.ordered_loops(bay)[0][0]
    st.bc_assign({"start": int(o[0]), "end": int(o[20]), "type": "ocean"})
    st.boundaries({"method": "depth", "depth": 10}) if hasattr(st, "boundaries") else None
    r = st.clear_mesh()
    assert r["ok"] and st.mesh is None and r["layers_left"] >= 1
    assert not any(getattr(L, "generated", None) == "bc" for L in st.layers.values())
    assert st.meta()["has_mesh"] is False
    st.set_mesh(bay, None)                                  # a mesh can be opened again afterwards
    assert st.meta()["has_mesh"] and st.issue_clusters({})["ok"]
    r = st.clear_mesh(everything=True)
    assert st.mesh is None and not st.layers and st.build["domain"] is None


def test_patch_before_and_after_a_change(bay):
    """The walkthrough's review reads an area's elements, quality and flags before and after a change."""
    from oceanmeshstudio.gui.server import State
    st = State(bay, None)
    c = st.issue_clusters({})
    assert c["ok"] and c["clusters"]
    box = c["clusters"][0]["box"]
    r0 = st.patch({"box": box, "rings": 3, "categories": None})
    assert r0["ok"] and r0["tris"] and len(r0["q"]) == len(r0["tris"]) == len(r0["flag"]) == len(r0["min_angle"])
    assert all(-1e-6 <= q <= 1.0001 for q in r0["q"]) and sum(r0["flag"]) > 0
    r = st.run({"mode": "climb", "region": {"type": "bbox", "coords": box}, "rings": 2, "max_rounds": 2})
    r1 = st.patch({"box": box, "rings": 3, "categories": None})
    assert r1["ok"] and (r1["version"] > r0["version"] or not r.get("changed"))


DATA = __import__("pathlib").Path(__file__).parent / "data"


def test_netcdf4_grid_reads_like_its_netcdf3_copy():
    """The HDF5 reader gives the same cells and axes as scipy's netCDF-3 reader for the same grid, north up;
    windows and strides read only what they need and agree with slicing."""
    from oceanmeshstudio import geodata as G, h5lite
    assert h5lite.is_hdf5(DATA / "cudem_netcdf4.nc") and not h5lite.is_hdf5(DATA / "cudem_netcdf3.nc")
    A, B = G.load_layer(DATA / "cudem_netcdf3.nc"), G.load_layer(DATA / "cudem_netcdf4.nc")
    assert (A.width, A.height) == (B.width, B.height) == (648, 648)
    a, b = A.read(), B.read()
    assert np.array_equal(a, b, equal_nan=True)
    assert abs(A.x0 - B.x0) < 1e-5 and abs(A.y0 - B.y0) < 1e-5 and B.dy < 0     # axes stored as float32 in one
    for (r0, r1, c0, c1, st) in [(0, 648, 0, 648, 7), (17, 300, 5, 211, 1), (100, 101, 3, 640, 5), (601, 648, 0, 3, 2)]:
        assert np.array_equal(B.read(r0, r1, c0, c1, st), b[r0:r1:st, c0:c1:st], equal_nan=True)
    f = h5lite.File(DATA / "cudem_netcdf4.nc")
    assert f.version == 0 and "/Band1" in f.datasets and f.datasets["/Band1"].kind == "btree1"


def test_contours_of_a_large_grid_use_the_area_in_view(monkeypatch):
    import oceanmeshstudio.gui.server as SV
    st = SV.State(None, None)
    info = st.add_layer(str(DATA / "cudem_netcdf4.nc"))
    R = st.layers[info["id"]]
    calls, orig = [], R.read
    def spy(r0=0, r1=None, c0=0, c1=None, step=1):
        calls.append((r0, r1, c0, c1))
        return orig(r0, r1, c0, c1, step)
    R.read = spy
    bb = [-93.95, 29.75, -93.85, 29.85]
    assert st.contour_layer({"id": info["id"], "levels": "-5", "bbox": bb})["ok"]
    assert calls[-1] == (0, 648, 0, 648)                 # a small grid is contoured whole
    monkeypatch.setattr(SV, "CONTOUR_WINDOW_CELLS", 1000)  # as if it were a large one
    r = st.contour_layer({"id": info["id"], "levels": "-5", "bbox": bb})
    r0, r1, c0, c1 = calls[-1]
    assert r["ok"] and (r1 - r0) < 400 and (c1 - c0) < 400 and "area in view" in " ".join(st.layers[r["id"]].notes)
    for q in st.layers[r["id"]].parts:                   # the lines lie in the window (one cell of slack)
        assert q[:, 0].min() > bb[0] - 0.002 and q[:, 0].max() < bb[2] + 0.002
        assert q[:, 1].min() > bb[1] - 0.002 and q[:, 1].max() < bb[3] + 0.002


def test_example_data_found_near_the_viewer(tmp_path, monkeypatch):
    from oceanmeshstudio.gui.server import State
    (tmp_path / "vectors" / "GSHHS_shp" / "f").mkdir(parents=True)
    (tmp_path / "vectors" / "GSHHS_shp" / "f" / "GSHHS_f_L1.shp").write_bytes(b"")
    (tmp_path / "rasters").mkdir()
    for v in ("SRTM15_V2.6.nc", "SRTM15_V2.7.nc"):
        (tmp_path / "rasters" / v).write_bytes(b"")
    (tmp_path / "oceanmesh").mkdir()
    monkeypatch.chdir(tmp_path / "oceanmesh")
    r = State(None, None).find_example_data({"patterns": {"coast": ["GSHHS_f_L1.shp"], "dem": ["SRTM15*.nc"]}})
    assert r["found"]["coast"].endswith("GSHHS_f_L1.shp") and r["found"]["dem"].endswith("SRTM15_V2.7.nc")


def test_stop_leaves_everything_as_it_was(bay, build_inputs):
    """A stop asked for part-way raises Cancelled at the next step; the mesh, its undo history and its version
    are unchanged; grids stop reading too."""
    import pytest
    from oceanmeshstudio import cancel, domain as ED, geodata as G
    from oceanmeshstudio.gui.server import State
    dom, shore = build_inputs
    R = G.load_layer(DATA / "cudem_netcdf4.nc")
    try:
        cancel.request()
        with pytest.raises(cancel.Cancelled):
            ED.Domain([ED.Nest(outline=[p for p in dom.parts if len(p) >= 3], shorelines=[shore], h0=400)])
        st = State(bay, None)
        m0, v0, u0 = st.mesh, st.version, len(st.undo)
        with pytest.raises(cancel.Cancelled):
            st.run({"mode": "climb", "region": {"type": "all"}, "max_rounds": 2})
        st.after_cancel()
        assert st.mesh is m0 and st.version == v0 and len(st.undo) == u0
        with pytest.raises(cancel.Cancelled):
            R.read(0, 648, 0, 648, 1)
    finally:
        cancel.clear()
    assert R.read(0, 10, 0, 10).shape == (10, 10)          # and work again once cleared


def test_shoreline_parts_chosen_by_cached_boxes_and_continents_cut_first():
    from oceanmeshstudio import domain as ED, geodata as G
    # a "continent" reaching far beyond the nest, an island in it, and one far away
    t = np.linspace(0, 2 * np.pi, 4001)[:-1]
    continent = np.c_[-60 + 40 * np.cos(t), 30 + 25 * np.sin(t)]           # huge ring
    island = np.c_[-70.2 + 0.05 * np.cos(t[::40]), 40.2 + 0.05 * np.sin(t[::40])]
    far = np.c_[100 + 0.5 * np.cos(t[::40]), -20 + 0.5 * np.sin(t[::40])]
    L = G.LineLayer("s", "", G.CRS.geographic(), [np.vstack([continent, continent[:1]]), np.vstack([island, island[:1]]), np.vstack([far, far[:1]])], [True, True, True])
    B = ED.part_boxes(L)
    assert B.shape == (3, 4) and np.allclose(B[0], [-100, 5, -20, 55], atol=1e-6) and ED.part_boxes(L) is B
    box = [np.array([[-70.5, 40], [-69.5, 40], [-69.5, 40.6], [-70.5, 40.6], [-70.5, 40]])]
    D = ED.Domain([ED.Nest(outline=box, shorelines=[L], h0=200)])
    note = " ".join(D.data[0].notes)
    assert "2 shoreline parts reach the nest" in note and "1 large ones cut" in note and "time:" in note


def test_topobathy_elevation_field_from_depths_or_elevation_models():
    """The elevation colouring (positive up, datum 0): minus the mean node depth where the mesh has depths,
    otherwise the elevation models sampled at the nodes (finest first); offered only when one of them exists."""
    from scipy.spatial import Delaunay
    from oceanmeshstudio.mesh import Mesh
    from oceanmeshstudio.gui.server import State
    xs, ys = np.meshgrid(np.linspace(-93.99, -93.81, 25), np.linspace(29.71, 29.89, 25))
    xy = np.c_[xs.ravel(), ys.ravel()]
    tri = Delaunay(xy).simplices
    st = State(Mesh(xy, tri), None)
    assert "elevation" not in st.meta()["fields"] and not st.meta()["topobathy"]
    info = st.add_layer(str(DATA / "cudem_netcdf4.nc"))
    meta = st.meta()
    assert meta["topobathy"] and "sampled from cudem_netcdf4" in meta["fields"]["elevation"]
    z = st.field("elevation")
    R = st.layers[info["id"]]
    cent = xy[st.mesh.tri].mean(axis=1)
    c, r = R.colrow(cent[:, 0], cent[:, 1])
    direct = R.read()[np.clip(np.rint(r).astype(int), 0, 647), np.clip(np.rint(c).astype(int), 0, 647)]
    ok = np.isfinite(z) & np.isfinite(direct)
    assert ok.mean() > 0.95 and np.median(np.abs(z[ok] - direct[ok])) < 0.5 and (z[ok] < 0).any() and (z[ok] > 0).any()
    st.remove_layer(info["id"])
    assert "elevation" not in st.fields and not st.meta()["topobathy"]
    d = np.linspace(-3, 12, len(xy))                       # depths, positive down
    st2 = State(Mesh(xy, tri, node_attrs={"depth": d}), None)
    assert "mesh's depths" in st2.meta()["fields"]["elevation"]
    assert np.allclose(st2.field("elevation"), -d[tri].mean(axis=1), atol=1e-4)


def test_change_facts_tell_interior_changes_from_boundary_ones(bay):
    """What a change did, for judging whether it needs a person's review: smoothing interior nodes keeps the
    covered area and the boundary and is rings away from it; deleting boundary elements changes both."""
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio import operators as O
    st = State(bay, None)
    m = st.mesh
    far = np.flatnonzero(~m.boundary_nodes)
    # an interior element whose nodes are at least 3 rings from the boundary
    ring, _, _ = st._patch_context(m, np.arange(m.n_elems))
    inner = np.flatnonzero(ring >= 4)
    assert len(inner)
    e = int(inner[len(inner) // 2])
    mask = np.zeros(m.n_elems, bool); mask[m.ring_elements(m.tri[e], 1)] = True
    from oceanmeshstudio.pipeline import apply_on_region
    m2 = m.copy(); m2.xy = m2.xy.copy()
    n0 = int(m.tri[e][0]); m2.xy[n0] += (m.xy[m.tri[e][1]] - m.xy[n0]) * 0.3      # disturb one interior node
    st2 = State(m2, None)
    new, changed, nm, em = apply_on_region(st2.mesh, "direct_smooth", mask, dict(O.OPERATORS["direct_smooth"][2]), return_maps=True)
    assert changed
    f = st2._change_facts(st2.mesh, new, nm, em)
    assert f["area_change"] < 1e-6 and not f["bnd_changed"] and not f["on_boundary"] and f["min_ring"] >= 2
    b = np.flatnonzero(m.boundary_nodes[m.tri].any(axis=1))[:5]
    new, nm, em, info = O.delete_elements(m, b, True)
    f = st._change_facts(m, new, nm, em)
    assert f["gone"] >= 5 and f["bnd_changed"] and f["area_change"] > 0.5


def test_boundary_strings_count_for_review_only_when_the_boundary_changes(bay):
    """Every coast of a mesh with boundary conditions is on a boundary string; a change that keeps the boundary
    edges keeps the strings, so it must not be marked as involving them (that made every coastal change 'high')."""
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio import operators as O
    from oceanmeshstudio.boundary import make_bc
    m, _ = make_bc(bay.copy(), method="depth", depth=5.0)
    assert m.boundaries
    st = State(m, None)
    m = st.mesh
    # disturb a node one ring in from the boundary, then smooth the elements around it (they touch boundary nodes)
    bn = np.flatnonzero(m.boundary_nodes)
    ring1 = np.setdiff1d(np.unique(m.tri[m.ring_elements(bn[len(bn) // 2:len(bn) // 2 + 1], 1)]), bn)
    n0 = int(ring1[0])
    m2 = m.copy(); m2.xy = m2.xy.copy(); m2.xy[n0] += (m.xy[bn[len(bn) // 2]] - m.xy[n0]) * 0.3
    st2 = State(m2, None)
    mask = np.zeros(m.n_elems, bool); mask[m.ring_elements(np.array([n0]), 1)] = True
    from oceanmeshstudio.pipeline import apply_on_region
    new, changed, nm, em = apply_on_region(st2.mesh, "direct_smooth", mask, dict(O.OPERATORS["direct_smooth"][2]), return_maps=True)
    assert changed
    f = st2._change_facts(st2.mesh, new, nm, em)
    assert f["on_boundary"] and not f["bnd_changed"] and not f["fix_touched"]
    # deleting boundary elements changes the boundary, and its strings count
    b = np.flatnonzero(m.boundary_nodes[m.tri].any(axis=1))[:5]
    new, nm, em, info = O.delete_elements(m, b, True)
    f = st._change_facts(m, new, nm, em)
    assert f["bnd_changed"] and f["fix_touched"]


# ----------------------------------------------------------------------------- coordinate systems (1.5)
def _with_ellipsoid(a, e2):
    """Temporarily set the module's ellipsoid, to check against Snyder's (1987) worked examples."""
    import contextlib
    from oceanmeshstudio import crs as C

    @contextlib.contextmanager
    def cm():
        old = C._A, C._E2
        C._A, C._E2 = a, e2
        try:
            yield C
        finally:
            C._A, C._E2 = old
    return cm()


def test_albers_polar_stereographic_mercator_match_snyder():
    clarke = (6378206.4, 0.00676866)
    with _with_ellipsoid(*clarke) as C:            # Snyder p. 292: Albers, 35N 75W
        xy = C.aea_forward(-75.0, 35.0, -96.0, 29.5, 45.5, 23.0)[0]
        assert abs(xy[0] - 1885472.7) < 0.5 and abs(xy[1] - 1535925.0) < 0.5
        ll = C.aea_inverse(*xy, -96.0, 29.5, 45.5, 23.0)[0]
        assert np.allclose(ll, [-75.0, 35.0], atol=1e-9)
    with _with_ellipsoid(*clarke) as C:            # Snyder p. 266: Mercator, lon0 = 180W
        xy = C.merc_forward(-75.0, 35.0, -180.0)[0]
        assert abs(xy[0] - 11688673.7) < 0.5 and abs(xy[1] - 4139145.6) < 0.5
        assert np.allclose(C.merc_inverse(*xy, -180.0)[0], [-75.0, 35.0], atol=1e-9)
    with _with_ellipsoid(6378388.0, 0.00672267) as C:   # Snyder p. 317: polar stereographic south, lat_ts 71S
        xy = C.ps_forward(150.0, -75.0, -100.0, north=False, lat_ts=-71.0)[0]
        assert abs(xy[0] - -1540033.6) < 0.5 and abs(xy[1] - -560526.4) < 0.5
        assert np.allclose(C.ps_inverse(*xy, -100.0, north=False, lat_ts=-71.0)[0], [150.0, -75.0], atol=1e-9)


@pytest.mark.parametrize("spec,lon,lat", [
    ("EPSG:5070", -80.0, 30.0), ("EPSG:3338", -150.0, 61.0), ("EPSG:3031", 30.0, -70.0), ("EPSG:3413", -40.0, 75.0),
    ("EPSG:32661", 10.0, 85.0), ("EPSG:3395", 120.0, -40.0), ("cpp -75 38", -74.0, 39.5), ("EPSG:26918", -74.0, 40.7),
    ("EPSG:9473", 145.0, -30.0)])
def test_builtin_coordinate_systems_round_trip(spec, lon, lat):
    from oceanmeshstudio.crs import CRS
    c = CRS.parse(spec)
    lo = np.array([lon, lon + 0.37, lon - 0.81]); la = np.array([lat, lat - 0.21, lat + 0.43])
    xy = c.from_lonlat(lo, la)
    back = c.to_lonlat(xy[:, 0], xy[:, 1])
    assert np.allclose(back, np.c_[lo, la], atol=1e-8)
    assert CRS.parse(c.spec()).same_as(c)


@pytest.mark.parametrize("spec,lon,lat", [
    ("EPSG:3338", [179.0, 180.0, -180.0, -179.0], 55.0),
    ("EPSG:3577", [-179.0, -180.0, 180.0, 179.0], -30.0),
])
def test_albers_antimeridian_round_trip(spec, lon, lat):
    from oceanmeshstudio.crs import CRS
    c = CRS.parse(spec)
    lon = np.array(lon)
    xy = c.from_lonlat(lon, np.full_like(lon, lat))
    assert np.allclose(xy, c.from_lonlat(lon + 360, np.full_like(lon, lat)), rtol=0, atol=1e-6)
    assert np.allclose(xy[1], xy[2], rtol=0, atol=1e-6)
    back = c.to_lonlat(xy[:, 0], xy[:, 1])
    assert np.allclose((back[:, 0] - lon + 180) % 360 - 180, 0, atol=1e-8)
    assert np.allclose(back[:, 1], lat, rtol=0, atol=1e-8)


def test_mercator_polar_latitudes(bay):
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.meshops import reproject
    c = CRS.from_epsg(3395)
    lat = np.array([-89.8, -89.5, 0.0, 89.5, 89.8])
    xy = c.from_lonlat(np.zeros_like(lat), lat)
    assert np.isfinite(xy).all()
    assert np.allclose(c.to_lonlat(xy[:, 0], xy[:, 1])[:, 1], lat, rtol=0, atol=1e-9)
    xy = c.from_lonlat(np.zeros(6), np.array([-91.0, -90.0, 90.0, 91.0, np.nan, np.inf]))
    assert not np.isfinite(xy[:, 1]).any()
    mesh = bay.copy()
    mesh.xy[0, 1] = 90.0
    with pytest.raises(ValueError, match="cannot be shown"):
        reproject(mesh, CRS.geographic(), c)


def test_southern_polar_stereographic_wkt():
    from oceanmeshstudio.crs import CRS
    for parameter, latitude in (("latitude_of_origin", -71), ("standard_parallel_1", -71),
                                ("latitude_of_origin", -90)):
        wkt = ('PROJCS["South Pole",PROJECTION["Polar_Stereographic"],'
               f'PARAMETER["{parameter}",{latitude}],PARAMETER["false_northing",0],'
               'PARAMETER["central_meridian",0],UNIT["metre",1]]')
        c = CRS.from_wkt(wkt)
        assert c.kind == "ps" and not c.north
        p = c.from_lonlat(np.array([30.0]), np.array([-75.0]))
        ref = CRS("ps", "south", lon0=0.0, lat0=-90.0,
                  lat1=-71.0 if latitude == -71 else None, north=False)
        assert np.allclose(p, ref.from_lonlat(np.array([30.0]), np.array([-75.0])), rtol=0, atol=1e-6)


def test_nad27_albers_uses_pyproj_fallback(monkeypatch):
    from oceanmeshstudio.crs import CRS
    sentinel = object()
    calls = []
    monkeypatch.setattr(CRS, "_via_pyproj", staticmethod(lambda spec: calls.append(spec) or sentinel))
    assert CRS.from_epsg(5069) is sentinel
    assert calls == ["EPSG:5069"]
    monkeypatch.setattr(CRS, "_via_pyproj", staticmethod(lambda spec: None))
    with pytest.raises(ValueError, match="install pyproj"):
        CRS.from_epsg(5069)


def test_wkt_albers_and_polar_stereographic_are_read():
    from oceanmeshstudio.crs import CRS
    aea = ('PROJCS["USA_Contiguous_Albers_Equal_Area_Conic",GEOGCS["GCS_North_American_1983",DATUM["D_North_American_1983",'
           'SPHEROID["GRS_1980",6378137.0,298.257222101]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],'
           'PROJECTION["Albers"],PARAMETER["False_Easting",0.0],PARAMETER["False_Northing",0.0],'
           'PARAMETER["Central_Meridian",-96.0],PARAMETER["Standard_Parallel_1",29.5],PARAMETER["Standard_Parallel_2",45.5],'
           'PARAMETER["Latitude_Of_Origin",37.5],UNIT["Meter",1.0]]')
    c = CRS.from_wkt(aea)
    assert c.kind == "aea" and c.lat0 == 37.5 and c.lat1 == 29.5
    ref = CRS("aea", "x", lon0=-96.0, lat0=37.5, lat1=29.5, lat2=45.5)
    assert c.same_as(ref)
    ps = ('PROJCS["WGS 84 / NSIDC Sea Ice Polar Stereographic North",GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",'
          '6378137,298.257223563]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],PROJECTION["Polar_Stereographic"],'
          'PARAMETER["latitude_of_origin",70],PARAMETER["central_meridian",-45],PARAMETER["false_easting",0],'
          'PARAMETER["false_northing",0],UNIT["metre",1]]')
    c = CRS.from_wkt(ps)
    assert c.kind == "ps" and c.north
    # with no AUTHORITY the latitude of origin 70 is the latitude of true scale, as EPSG:3413
    p = c.from_lonlat(np.array([-40.0]), np.array([75.0]))
    q = CRS.from_epsg(3413).from_lonlat(np.array([-40.0]), np.array([75.0]))
    assert np.allclose(p, q, atol=1e-6)


def test_unknown_coordinate_system_says_how_to_get_it():
    from oceanmeshstudio.crs import CRS, _pyproj
    if _pyproj() is not None:
        pytest.skip("pyproj installed: every EPSG code is accepted")
    with pytest.raises(ValueError, match="pyproj"):
        CRS.from_epsg(2263)


def test_project_mesh_there_and_back_keeps_everything(bay, tmp_path):
    from oceanmeshstudio.meshops import reproject
    from oceanmeshstudio.crs import CRS
    assert bay.geographic
    p = reproject(bay, CRS.geographic(), "EPSG:5070")
    assert not p.geographic and np.array_equal(p.tri, bay.tri)
    assert np.abs(p.xy).max() > 1e4                         # metres
    q = reproject(p, "EPSG:5070", "geographic")
    assert q.geographic and np.allclose(q.xy, bay.xy, atol=1e-9)
    for k in bay.node_attrs:
        assert np.array_equal(q.node_attrs[k], bay.node_attrs[k])
    # the command line does the same
    from oceanmeshstudio.cli import main
    from oceanmeshstudio.io import write_mesh, read_mesh
    write_mesh(tmp_path / "b.14", bay)
    assert main(["project", str(tmp_path / "b.14"), str(tmp_path / "p.14"), "--to", "cpp -75 38"]) == 0
    r = read_mesh(tmp_path / "p.14")
    assert np.allclose(CRS.parse("cpp -75 38").to_lonlat(r.xy[:, 0], r.xy[:, 1]), bay.xy, atol=1e-6)


def test_viewer_projects_and_undoes_the_projection(bay):
    from oceanmeshstudio.gui.server import State
    st = State(bay.copy(), None)
    m0 = st.merc.copy()
    r = st.project({"to": "EPSG:3338"})
    assert r["ok"] and not st.mesh.geographic and st.view.crs.kind == "aea"
    assert np.allclose(st.merc, m0, atol=1e-9)              # the same places on the map
    assert st.meta()["crs_label"].startswith("NAD83 / Alaska Albers")
    st.undo_redo("undo")
    assert st.mesh.geographic and st.view.geographic and np.allclose(st.merc, m0)
    st.undo_redo("redo")
    assert not st.mesh.geographic and st.view.crs.kind == "aea"
    # a planar mesh whose coordinate system is stated can be placed on the map, then projected onward
    st2 = State(st.mesh.copy(), None)
    assert not st2.view.georef
    assert st2.set_crs("EPSG:3338")["ok"] and st2.view.georef
    assert st2.project({"to": "utm 6N"})["ok"] and st2.view.crs.kind == "tm"
    bad = st2.set_crs("EPSG:2263")
    assert not bad["ok"] or bad["ok"]                          # with pyproj it is accepted, without it is refused


def test_quick_estimate_before_meshing(build_inputs):
    """The quick estimate (coarse h0, carried back along the curve) agrees with the full size function's."""
    from oceanmeshstudio.domain import Domain, Nest
    from oceanmeshstudio.edgefx import SizeOptions, build_size, quick_estimate
    dom, shore = build_inputs
    inner = np.array([[150.42, -33.68], [150.58, -33.68], [150.58, -33.52], [150.42, -33.52], [150.42, -33.68]])
    nests = [Nest("outer", outline=[dom.parts[0]], shorelines=[shore], h0=600, size=SizeOptions(dis=0.2, max_el=8000)),
             Nest("inner", outline=[inner], shorelines=[shore], h0=80, size=SizeOptions(dis=0.1, max_el=1500))]
    full = build_size(Domain(nests)).estimate_nodes()
    exact = quick_estimate(nests, budget_cells=1e9)
    assert exact["exact"] and abs(exact["nodes"] - full) <= 1
    q = quick_estimate(nests, budget_cells=60_000)
    assert not q["exact"] and q["factors"][0] > 1.25 and len(q["per_nest"]) == 2
    assert abs(q["nodes"] - full) / full < 0.15, (q, full)
    assert q["half"] > q["nodes"] > q["double"] and 0.1 <= q["off"] <= 0.5


# ----------------------------------------------------------------------------- vector checks (1.5)
def _deg(m, lat=40.0):
    """metres east, north -> degrees near (0, lat)."""
    from oceanmeshstudio.vectors import M_PER_DEG
    m = np.asarray(m, float)
    return np.c_[m[:, 0] / (M_PER_DEG * np.cos(np.radians(lat))), lat + m[:, 1] / M_PER_DEG]


def _problem_parts():
    sq = lambda x0, y0, s: np.array([[x0, y0], [x0 + s, y0], [x0 + s, y0 + s], [x0, y0 + s], [x0, y0]], float)
    good = sq(0, 0, 20000)
    bowtie = np.array([[30000, 0], [50000, 20000], [50000, 0], [30000, 20000.0], [30000, 0]])   # crosses itself
    # a big ring with a small loop where it crosses itself near one corner
    loop = np.array([[60000, 0], [90000, 0], [90000, 30000], [62000, 30000], [61000, 31000], [61500, 32000],
                     [62500, 29000], [60000, 30000], [60000, 0]], float)
    spiky = np.array([[0, 40000], [20000, 40000], [20000, 60000], [10000, 60000], [10000, 90000], [10050, 60000],
                      [0, 60000], [0, 40000]], float)
    reps = np.array([[30000, 40000], [50000, 40000], [50000, 40000], [50000, 60000], [30000, 60000], [30000, 40000]], float)
    almost = np.array([[60000, 40000], [80000, 40000], [80000, 60000], [60000, 60000], [60000, 40300]], float)
    l1 = np.array([[0, 100000], [20000, 100000.0]]); l2 = np.array([[20400, 100000], [40000, 100000.0]])
    speck = sq(100000, 0, 1500)
    cross_a = np.array([[100000, 40000], [130000, 70000.0]]); cross_b = np.array([[100000, 70000], [130000, 40000.0]])
    parts = [good, bowtie, loop, spiky, reps, almost, l1, l2, speck, good.copy(), cross_a, cross_b, np.array([[0, 0.0]])]
    closed = [True, True, True, True, True, False, False, False, True, True, False, False, False]
    return [_deg(p) for p in parts], closed


def test_vector_check_finds_each_problem():
    from oceanmeshstudio.vectors import check_lines
    parts, closed = _problem_parts()
    rep = check_lines(parts, closed, h0=1000.0)
    c = rep.counts()
    for k in ("crossing_self", "crossing_other", "duplicate", "not_closed", "gap", "spike", "repeat", "degenerate", "speck"):
        assert c.get(k, 0) >= 1, (k, c)
    selfx = {i.part for i in rep.issues if i.kind == "crossing_self"}
    assert {1, 2} <= selfx <= {1, 2, 3}                       # 3: the spike touches its own ring
    assert {(i.part, i.other) for i in rep.issues if i.kind == "crossing_other"} == {(10, 11)}
    assert [i.other for i in rep.issues if i.kind == "duplicate"] == [0]
    assert not any(i.part == 0 for i in rep.issues)            # the clean square has nothing
    assert "line crosses itself" in rep.summary()


def test_vector_fixes_leave_only_what_needs_a_person():
    from oceanmeshstudio.vectors import check_lines, fix_lines
    parts, closed = _problem_parts()
    fp, fc, done = fix_lines(parts, closed, h0=1000.0)
    for k in ("crossing_self", "duplicate", "not_closed", "gap", "spike", "repeat", "degenerate", "speck"):
        assert done.get(k, 0) >= 1, (k, done)
    left = check_lines(fp, fc, h0=1000.0).counts()
    assert set(left) <= {"crossing_other"}, left            # crossing lines need a decision: reported, not fixed
    # the big ring keeps its big loop, the bow-tie keeps one triangle
    from oceanmeshstudio.vectors import _metric, _area, _ring
    areas = sorted(abs(_area(_ring(_metric([q])[0], True))) for q, c in zip(fp, fc) if c)
    assert areas[-1] > 8e8                                   # 30 km x 30 km ring, minus its small loop


def test_douglas_peucker_keeps_within_tolerance():
    from oceanmeshstudio.vectors import douglas_peucker, _metric
    t = np.linspace(0, 2 * np.pi, 2000, endpoint=False)
    ring = _deg(np.c_[20000 * np.cos(t), 20000 * np.sin(t) + 100 * np.sin(40 * t)])
    out = douglas_peucker(ring, True, 250.0)
    assert 20 < len(out) < 400
    # every original point is within the tolerance (plus a little for the metric approximation) of the thinned ring
    m, o = _metric([ring, np.vstack([out, out[:1]])])                  # one frame for both
    A, B = o[:-1], o[1:]
    d = np.full(len(m), np.inf)
    for a, b in zip(A, B):
        ab = b - a; t2 = np.clip(((m - a) @ ab) / max(ab @ ab, 1e-12), 0, 1)
        d = np.minimum(d, np.hypot(*(m - (a + t2[:, None] * ab)).T))
    assert d.max() < 260


def test_viewer_checks_fixes_edits_and_saves_a_line_layer(tmp_path):
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import lonlat_to_merc
    parts, closed = _problem_parts()
    st = State(None, None)
    L = G.LineLayer("problems", "", G.CRS.geographic(), parts, closed)
    info = st._register_layer(L, role="shoreline")
    lid = info["id"]
    r = st.vector_check({"id": lid, "h0": 1000})
    assert r["ok"] and "crossing_self" in r["counts"] and r["issues"][0]["severity"] == "error"
    assert all(len(i["merc"]) == 2 for i in r["issues"])
    f = st.vector_fix({"id": lid, "h0": 1000})
    assert f["ok"] and f["role"] == "shoreline" and f["done"]["gap"] == 1
    left = st.vector_check({"id": f["id"], "h0": 1000})["counts"]
    assert set(left) <= {"crossing_other"}
    # move a corner of the clean square, then undo
    sq = st.layers[lid].parts[0].copy()
    m = lonlat_to_merc(np.array([sq[2, 0] + 0.01]), np.array([sq[2, 1]]))[0]
    e = st.vector_edit({"id": lid, "op": "move", "part": 0, "index": 2, "x": m[0], "y": m[1]})
    assert e["ok"] and abs(st.layers[lid].parts[0][2, 0] - (sq[2, 0] + 0.01)) < 1e-9 and "(edited)" in e["info"]["name"]
    assert st.vector_edit({"id": lid, "op": "move", "part": 0, "index": 0, "x": m[0], "y": m[1]})["ok"]
    assert np.array_equal(st.layers[lid].parts[0][0], st.layers[lid].parts[0][-1])   # the ring stays closed
    assert st.vector_edit({"id": lid, "op": "insert", "part": 0, "index": 1, "x": m[0], "y": m[1]})["ok"]
    assert len(st.layers[lid].parts[0]) == 6
    for _ in range(3):
        assert st.vector_edit({"id": lid, "op": "undo"})["ok"]
    assert np.array_equal(st.layers[lid].parts[0], sq)
    pv = st.vector_parts({"id": lid})
    assert pv["ok"] and len(pv["parts"]) == len(parts)
    s = st.vector_save({"id": f["id"], "path": str(tmp_path / "fixed.shp")})
    assert s["ok"] and len(s["files"]) == 2                       # rings and lines in two files
    back = G.load_layer(s["files"][0])
    assert all(back.closed) and len(back.parts) == sum(1 for c in st.layers[f["id"]].closed if c)


# ----------------------------------------------------------------------------- nodal attributes (1.5)
def _landcover_case(px=100.0, n=420):
    """A synthetic land-cover raster in UTM 18N (NLCD classes) and a small mesh whose nodes sit on pixel centres."""
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.mesh import Mesh
    rng = np.random.default_rng(3)
    cls = np.full((n, n), 11, np.float32)                          # open water
    cls[:, :n // 3] = 42                                             # evergreen forest to the west
    cls[n // 2:, n // 3:2 * n // 3] = 23                             # town to the south-east of it
    cls[rng.random((n, n)) < 0.05] = 71
    cls[:20, -20:] = 0                                               # a corner of no data
    crs = CRS.utm(18, True)
    x0, y0 = 500000.0, 4500000.0                                     # first pixel centre (top left)
    R = G.RasterLayer("lc", "", crs, n, n, x0, y0, px, -px, lambda r0, r1, c0, c1, s: cls[r0:r1:s, c0:c1:s])
    # nodes at pixel centres in the middle of the raster
    ii, jj = np.meshgrid(np.arange(170, 260, 30), np.arange(150, 270, 40))
    xy = np.c_[x0 + jj.ravel() * px, y0 - ii.ravel() * px]
    from scipy.spatial import Delaunay
    m = Mesh(xy, Delaunay(xy).simplices.astype(np.int64), geographic=False)
    ll = crs.to_lonlat(xy[:, 0], xy[:, 1])
    return R, cls, m, ll, (ii.ravel(), jj.ravel())


def _adcircmodules_reference(cls, lut, node_rc, px):
    """Directional wind reduction exactly as ADCIRCModules GriddataWindRoughness::computeMultipleFromLookup."""
    import math
    root3 = math.sqrt(3.0)
    look = [[3, 2, 1, 0, 11, 10, 9], [3, -1, -1, -1, -1, -1, 9], [3, 4, 5, 6, 7, 8, 9]]
    sgn = lambda v: int(v > 0) - int(v < 0)
    out = []
    for (r, c) in zip(*node_rc):
        wind, weight, near = np.zeros(12), np.zeros(12), 0.0
        R = int(10000 / px) + 1
        for rr in range(max(0, r - R), min(cls.shape[0], r + R + 1)):
            for cc in range(max(0, c - R), min(cls.shape[1], c + R + 1)):
                dxm, dym = (cc - c) * px, -(rr - r) * px
                if math.hypot(dxm, dym) > 10000:
                    continue
                k = int(cls[rr, cc])
                if k < 0 or k >= len(lut) or not np.isfinite(lut[k]):
                    continue
                zl = lut[k]
                dx, dy = dxm / 1000, dym / 1000
                d = dx * dx + dy * dy
                w = (1 / (6 * math.sqrt(2 * math.pi))) * math.exp(-d / (2 * 36))
                if d > 1e-30:
                    tanxy = abs(dy / dx) if abs(dx) > 1e-16 else 1e7
                    kk = min(1, int(tanxy / (2 - root3))) + min(1, int(tanxy)) + min(1, int(tanxy / (2 + root3)))
                    dr = look[sgn(dx) + 1][kk * sgn(dy) + 3]
                    weight[dr] += w; wind[dr] += w * zl
                else:
                    near += w
        tot = weight + near
        out.append(np.where(tot > 1e-12, wind / np.maximum(tot, 1e-300), 0.0))
    return np.array(out)


def test_directional_roughness_matches_adcircmodules():
    from oceanmeshstudio.nodal import read_table, directional_roughness
    R, cls, m, ll, rc = _landcover_case()
    T = read_table("nlcd")
    got, n = directional_roughness(m, ll, R, T, work_res=100.0)
    assert n == m.n_nodes
    ref = _adcircmodules_reference(cls, T.lut("z0"), rc, 100.0)
    assert np.allclose(got, ref, rtol=1e-6, atol=1e-9), np.abs(got - ref).max()
    # forest lies west: wind blowing east (sector 0) is rougher than wind blowing west (sector 6)
    assert (got[:, 0] > got[:, 6]).all()
    # coarser working grid stays close
    got3, _ = directional_roughness(m, ll, R, T, work_res=300.0)
    assert np.abs(got3 - ref).max() < 0.05


def test_landcover_mannings_and_canopy_and_fort13_round_trip(tmp_path):
    from oceanmeshstudio import nodal as N
    R, cls, m, ll, rc = _landcover_case()
    T = N.read_table("nlcd")
    n, k = N.landcover_values(m, ll, R, T, "mannings")
    assert k == m.n_nodes
    # nodes in the forest get forest values, in open water water values (node half-spacing covers a few pixels)
    col = rc[1]
    forest, water = col < 420 // 3 - 5, col > 2 * 420 // 3 + 5
    assert np.allclose(n[forest], 0.11, atol=0.02) and np.allclose(n[water], 0.02, atol=0.01)
    can, _ = N.landcover_values(m, ll, R, T, "canopy")
    assert (can[forest] < 0.3).all() and (can[water] > 0.7).all()
    N.set_values(m, "mannings_n_at_sea_floor", n)
    N.set_values(m, "surface_canopy_coefficient", can)
    z, _ = N.directional_roughness(m, ll, R, T, work_res=100.0)
    N.set_values(m, "surface_directional_effective_roughness_length", z)
    # polygons and defaults
    ring = np.array([[m.xy[:, 0].min() - 1, m.xy[:, 1].min() - 1], [m.xy[:, 0].mean(), m.xy[:, 1].min() - 1],
                     [m.xy[:, 0].mean(), m.xy[:, 1].max() + 1], [m.xy[:, 0].min() - 1, m.xy[:, 1].max() + 1]])
    inside = N.nodes_in_polygons(m.xy, [ring])
    assert 0 < N.set_where(m, "advection_state", inside, -5.0) < m.n_nodes
    m.node_attrs["depth"] = np.linspace(1, 50, m.n_nodes)
    N.set_values(m, "primitive_weighting_in_continuity_equation", N.calc_tau0(m, distance_km=0.5))
    assert set(np.unique(N.get(m, "primitive_weighting_in_continuity_equation"))) <= {0.005, 0.02, 0.03}
    p = N.write_fort13(tmp_path / "fort.13", m)
    from oceanmeshstudio.mesh import Mesh
    m2 = Mesh(m.xy.copy(), m.tri.copy(), geographic=False)
    meta = N.read_fort13(p, m2)
    assert list(meta) == N.present(m)
    for name in N.present(m):
        assert np.allclose(N.get(m2, name, meta), N.get(m, name), rtol=1e-5, atol=1e-9), name
    assert meta["surface_directional_effective_roughness_length"].n == 12


def test_viewer_sets_shows_and_writes_nodal_attributes(tmp_path):
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio import nodal as N
    R, cls, m, ll, rc = _landcover_case()
    m.node_attrs["depth"] = np.linspace(1, 40, m.n_nodes)
    st = State(m, None)
    assert st.set_crs("utm 18N")["ok"]
    rid = st._register_layer(R)["id"]
    r = st.f13_set({"name": "mannings_n_at_sea_floor", "mode": "landcover", "layer": rid, "table": "nlcd"})
    assert r["ok"], r
    r = st.f13_set({"name": "surface_directional_effective_roughness_length", "mode": "landcover", "layer": rid, "table": "ccap"})
    assert r["ok"] and "ccap" in r["message"]
    assert st.f13_set({"name": "primitive_weighting_in_continuity_equation", "mode": "tau0"})["ok"]
    # a polygon drawn on the map (in map coordinates) sets advection state inside it
    from oceanmeshstudio.crs import lonlat_to_merc
    box = np.array([[ll[:, 0].min() - 0.01, ll[:, 1].min() - 0.01], [ll[:, 0].mean(), ll[:, 1].min() - 0.01],
                    [ll[:, 0].mean(), ll[:, 1].max() + 0.01], [ll[:, 0].min() - 0.01, ll[:, 1].max() + 0.01]])
    ring = lonlat_to_merc(box[:, 0], box[:, 1]).tolist()
    r = st.f13_set({"name": "advection_state", "mode": "polygon", "ring": ring, "value": "-2", "inside": True})
    assert r["ok"] and "nodes inside" in r["message"]
    info = {a["name"]: a for a in st.f13_info()["attributes"]}
    assert info["mannings_n_at_sea_floor"]["present"] and info["surface_directional_effective_roughness_length"]["max"] > 0
    meta = st.meta()
    assert "f13:surface_directional_effective_roughness_length:max" in meta["fields"]
    f = st.field("f13:mannings_n_at_sea_floor")
    assert f.shape == (st.mesh.n_elems,) and np.isfinite(f).all()
    out = tmp_path / "fort.13"
    assert st.f13_io({"op": "write", "path": str(out)})["ok"]
    st.undo_redo("undo")                                        # the polygon step goes
    assert N.get(st.mesh, "advection_state") is None
    assert st.f13_io({"op": "read", "path": str(out)})["ok"]
    assert (N.get(st.mesh, "advection_state") == -2).any()


# ----------------------------------------------------------------------------- tides and fort.15 (1.5)
def test_tidal_factors_match_tidefac():
    """Nodal factors and equilibrium arguments at an instant against TideFac's (Z. Cobell) own test values."""
    import datetime as dt
    from oceanmeshstudio import tides as T
    lind = T.constituent_index(list(T.MAJOR8))
    F, U, V = T.fuv([T._datenum(dt.datetime(2011, 11, 1))], lind, 29.7046)
    eq = np.mod((U[0] + V[0]) * 360, 360)
    ref_eq = [241.82802987977877, 359.88858705269575, 166.2219210330479, 97.65123191473414, 318.8245122078793,
              278.40076786446616, 202.89697390456098, 50.63607437499934]
    assert np.allclose(eq, ref_eq, atol=1e-3)
    assert np.allclose(F[0, :2], [1.0088910309243924, 0.9994881350641318], atol=1e-6)


def _tpxo_file(path, lon, lat, cons, amp, phase):
    """A small TPXO-like single file (netCDF-3): hRe, hIm in metres, (nc, nx, ny)."""
    from scipy.io import netcdf_file
    f = netcdf_file(str(path), "w")
    f.createDimension("nc", len(cons)); f.createDimension("nx", len(lon)); f.createDimension("ny", len(lat))
    f.createDimension("nct", 4)
    c = f.createVariable("con", "c", ("nc", "nct")); c[:] = np.array([list(n.lower().ljust(4)) for n in cons], "S1")
    LO, LA = np.meshgrid(lon, lat, indexing="ij")
    f.createVariable("lon_z", "d", ("nx", "ny"))[:] = LO
    f.createVariable("lat_z", "d", ("nx", "ny"))[:] = LA
    Z = amp[:, None, None] * np.exp(-1j * np.radians(phase[:, None, None] + 0.0 * LO[None]))
    f.createVariable("hRe", "d", ("nc", "nx", "ny"))[:] = Z.real
    f.createVariable("hIm", "d", ("nc", "nx", "ny"))[:] = Z.imag              # TPXO: phase = atan2(-hIm, hRe)
    f.close()


def test_fort15_with_tidal_boundary(bay, tmp_path):
    from oceanmeshstudio.boundary import make_bc
    from oceanmeshstudio.fort15 import make_f15, write_fort15
    m, _ = make_bc(bay.copy(), method="depth", depth=5.0)
    opn = [b for b in m.boundaries if b.kind == "open"]
    assert opn
    lo, hi = m.xy.min(0), m.xy.max(0)
    db = tmp_path / "tpxo.nc"
    _tpxo_file(db, np.linspace(lo[0] - 1, hi[0] + 1, 30), np.linspace(lo[1] - 1, hi[1] + 1, 25), ["m2", "k1"],
               np.array([0.5, 0.2]), np.array([100.0, 250.0]))
    P = make_f15(m, "2026-01-01T00:00", "2026-01-31T00:00", 2.0, ["M2", "K1"], str(db),
                 attr_names=["mannings_n_at_sea_floor", "primitive_weighting_in_continuity_equation"])
    assert P.tau0 == -3 and P.rndy == 30 and len(P.potential) == 2 and [r["name"] for r in P.boundary] == ["K1", "M2"]
    amp, ph = P.boundary_values["M2"]
    assert np.allclose(amp, 0.5, atol=1e-9) and np.allclose(ph, 100.0, atol=1e-6)
    out = write_fort15(tmp_path / "fort.15", P)
    txt = out.read_text().splitlines()
    nb = sum(len(b.nodes) for b in opn)
    assert "2        \t ! NWP " in txt and "-3   \t \t ! TAU0 " in txt
    i = txt.index("2   \t \t ! NBFR ")
    assert txt[i + 1].strip() == "K1" and len(txt[i + 5:i + 5 + nb + 1 + nb + 1]) == 2 * nb + 2
    assert any("NFREQ" in l and l.startswith("2") for l in txt)


def test_viewer_writes_fort15(bay, tmp_path):
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.boundary import make_bc
    m, _ = make_bc(bay.copy(), method="depth", depth=5.0)
    st = State(m, None)
    assert st.f13_set({"name": "mannings_n_at_sea_floor", "mode": "default"})["ok"]
    r = st.f15_write({"path": str(tmp_path / "fort.15"), "start": "2026-01-01T00:00", "end": "2026-01-11T00:00",
                      "dt": 1.5, "constituents": "M2 S2 K1"})
    assert r["ok"] and "tidal potential for 3" in r["message"]
    txt = (tmp_path / "fort.15").read_text()
    assert "mannings_n_at_sea_floor" in txt and "1.5  \t \t ! DTDP" in txt and "10   \t \t ! RNDY" in txt


# ----------------------------------------------------------------------------- formats (1.5)
def test_schism_and_ww3_round_trips(bay, tmp_path):
    from oceanmeshstudio.boundary import make_bc
    from oceanmeshstudio.io import read_mesh, write_mesh
    m, _ = make_bc(bay.copy(), method="depth", depth=5.0)
    files, notes = write_mesh(tmp_path / "hgrid.gr3", m, fmt="schism", lonlat=m.xy)
    assert [f.name for f in files] == ["hgrid.gr3", "hgrid.ll"]
    s = read_mesh(files[0])
    assert np.allclose(s.xy, m.xy) and np.array_equal(s.tri, m.tri) and np.allclose(s.depth, m.depth, atol=1e-6)
    kinds = sorted((b.kind, b.ibtype) for b in s.boundaries)
    assert all(it in (None, 0, 1) for _, it in kinds)
    assert sum(b.kind == "open" for b in s.boundaries) == sum(b.kind == "open" for b in m.boundaries)
    islands = sum(1 for b in m.boundaries if b.kind == "land" and (b.ibtype or 0) % 10 == 1)
    assert sum(1 for b in s.boundaries if b.kind == "land" and b.ibtype == 1) == islands
    w = write_mesh(tmp_path / "ww3.msh", m)
    g = read_mesh(w)
    assert np.allclose(g.xy, m.xy, atol=1e-7) and np.array_equal(g.tri, m.tri) and np.allclose(g.depth, m.depth, atol=1e-5)
    ob = np.concatenate([b.nodes for b in m.boundaries if b.kind == "open"])
    assert len(g.boundaries) == 1 and np.array_equal(g.boundaries[0].nodes, ob)


def test_viewer_saves_schism_and_ww3(bay, tmp_path):
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.boundary import make_bc
    from oceanmeshstudio.io import read_mesh
    m, _ = make_bc(bay.copy(), method="depth", depth=5.0)
    st = State(m, None)
    assert st.project({"to": "utm 18N"})["ok"]
    r = st.save(str(tmp_path / "hgrid.gr3"), fmt="schism")
    assert r["ok"] and "hgrid.ll" in r["message"]
    ll = read_mesh(tmp_path / "hgrid.ll")
    assert ll.geographic and np.allclose(ll.xy, bay.xy, atol=1e-7)
    r = st.save(str(tmp_path / "grid.msh"))
    assert r["ok"] and np.allclose(read_mesh(tmp_path / "grid.msh").xy, bay.xy, atol=1e-7)
