"""Ordinary domains of any size and anywhere: large ones, across 180 degrees, round a pole.  What is drawn is what is meshed
(change improve-boundaries-..., part K)."""
import numpy as np
import pytest

from oceanmeshstudio import geodata as G
from oceanmeshstudio import globe as GL
from oceanmeshstudio.crs import CRS, lonlat_to_merc
from oceanmeshstudio.domain import Nest, inpoly, ring_edges
from oceanmeshstudio.edgefx import SizeOptions, build_size
from oceanmeshstudio.mesh import Stereographic, TransverseMercator
from oceanmeshstudio.meshgen import generate
from test_globe import world

R = 6371.0088
RINGS = {                                                      # name: outline, smallest and largest size (m), the plane it needs
    "small": ([[-45, 20], [-38, 19], [-36, 26], [-44, 27]], 2e4, 8e4, TransverseMercator),
    "large": ([[-60, -45], [10, -50], [-5, 25], [-30, 40], [-60, 20]], 8e4, 4e5, Stereographic),
    "ocean across 180": ([[150, -50], [230, -55], [260, 0], [220, 40], [160, 30]], 1e5, 5e5, Stereographic),
    "across 180": ([[172, 45], [195, 47], [192, 58], [174, 57]], 1.5e4, 6e4, Stereographic),
    "across 180, cut there": ([[172, 45], [-165, 47], [-168, 58], [174, 57]], 1.5e4, 6e4, Stereographic),
    "round the pole": ([[-170, 68], [-100, 70], [-30, 66], [40, 72], [110, 69]], 8e4, 3e5, Stereographic),
}


def unit(ll):
    a, b = np.radians(ll[:, 0]), np.radians(ll[:, 1])
    return np.c_[np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)]


def ball_area(ring):
    """Area on the sphere (km2) of what a dense ring holds (the smaller side)."""
    lon = np.unwrap(np.radians(np.r_[ring[:, 0], ring[0, 0]]))
    s = np.sin(np.radians(np.r_[ring[:, 1], ring[0, 1]]))
    if abs(lon[-1] - lon[0]) > np.pi:                          # round a pole: from the pole down to the ring
        return abs(float((np.diff(lon) * (1 - 0.5 * (s[1:] + s[:-1]))).sum())) * R * R
    return abs(float((np.diff(lon) * 0.5 * (s[1:] + s[:-1])).sum())) * R * R


def triangles(m):
    T = unit(m.xy)[m.tri]
    n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    a = 0.5 * np.linalg.norm(n, axis=1)
    q = 4 * np.sqrt(3) * a / sum(((T[:, (i + 1) % 3] - T[:, i]) ** 2).sum(1) for i in range(3))
    return a * R * R, q, (n * T.mean(axis=1)).sum(axis=1) > 0


def build(ring, h0, most, land=(), itmax=40, **kw):
    n = Nest("n", outline=[np.array(ring, float)], shorelines=list(land), h0=h0, size=SizeOptions(dis=0.25, max_el=most, g=0.25, **kw))
    D = GL.make_domain([n])
    S = build_size(D)
    return D, S, generate(D, S, itmax=itmax, init="lattice")


@pytest.mark.parametrize("name", list(RINGS))
def test_the_mesh_fills_what_was_drawn(name):
    ring, h0, most, plane = RINGS[name]
    D, S, m = build(ring, h0, most)
    drawn = GL.as_drawn(np.array(ring, float), 0.25)
    a, q, up = triangles(m)
    assert isinstance(D.proj, plane) and up.all() and q.mean() > 0.9 and np.percentile(q, 1) > 0.4
    assert abs(a.sum() / ball_area(drawn) - 1) < 0.02 and abs(D.area() / 1e6 / ball_area(drawn) - 1) < 0.02
    e = np.sort(m.tri[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1)
    e, c = np.unique(e, axis=0, return_counts=True)
    rim = np.unique(e[c == 1])
    far = 2 * np.arcsin(np.linalg.norm(unit(m.xy[rim])[:, None] - unit(drawn)[None], axis=2).min(axis=1) / 2) * R * 1e3
    assert np.quantile(far, 0.9) < 0.1 * h0 + 14e3 and far.max() < 0.3 * most + 14e3        # the mesh ends on the line that was drawn (its points are up to 28 km apart)
    side = np.sqrt(4 * a / np.sqrt(3)) * 1e3
    assert np.percentile(side, 95) < 1.5 * most and np.median(side) > h0


def test_land_is_left_out_wherever_it_is():
    """The coasts of a domain across 180 degrees and round the pole, from polygons cut at 180 or not: the same sea."""
    got = []
    for split in (True, False):
        for name in ("ocean across 180", "round the pole"):
            ring, h0, most, _ = RINGS[name]
            D, S, m = build(ring, h0, most, [world(split)], itmax=15)
            a, q, up = triangles(m)
            full = ball_area(GL.as_drawn(np.array(ring, float), 0.25))
            assert up.all() and 0.3 < a.sum() / full < 0.999
            T = m.xy[m.tri]                                    # longitudes run on evenly but for a domain round a pole
            c = T[np.ptp(T[:, :, 0], axis=1) < 90].mean(axis=1)
            c[:, 0] = (c[:, 0] + 180) % 360 - 180
            on = np.any([inpoly(c, ring_edges([p])) for p in world(True).parts[:-1]], axis=0)
            assert on.mean() < 0.03
            got.append(a.sum())
    assert got[0] == pytest.approx(got[2], rel=0.01) and got[1] == pytest.approx(got[3], rel=0.01)


def test_a_drawn_side_goes_the_way_it_was_drawn():
    r = GL.as_drawn([[170, 0], [-170, 0], [-170, 10], [170, 10]])
    assert np.ptp(r[:, 0]) == pytest.approx(20)                                  # the short way
    r = GL.as_drawn([[-180, -20], [180, -20], [180, 20], [-180, 20]])
    assert np.ptp(r[:, 0]) == pytest.approx(360) and r[:, 0].max() <= 180        # a box over the whole map
    r = GL.as_drawn([[-110, 0], [0, 0], [110, 0], [110, 20], [0, 20], [-110, 20]])
    assert np.ptp(r[:, 0]) == pytest.approx(220)                                  # as the viewer keeps long sides: with points on them
    r = GL.as_drawn([[-60, 0], [60, 60], [0, -30]])                                # straight on the web map, not in degrees
    p = lonlat_to_merc(r[:, 0], r[:, 1])
    a, b = lonlat_to_merc(np.array([-60.0, 60.0]), np.array([0.0, 60.0]))
    on = np.abs(np.cross(np.r_[b - a, 0], np.c_[p - a, np.zeros(len(p))])[:, 2]) < 1e-9
    assert on.sum() > 100


def test_too_wide_is_said_with_a_way_on():
    with pytest.raises(GL.TooWide, match="no outline of its own.*make it the whole globe"):
        GL.make_domain([Nest("sea", shorelines=[world()], h0=1e5, size=SizeOptions(dis=0.2, max_el=5e5))])
    with pytest.raises(GL.TooWide, match="whole-globe nest"):
        GL.make_domain([Nest("sea", outline=[np.array([[-170, -60], [0, -60], [170, -60], [170, 70], [0, 70], [-170, 70.0]])], h0=1e5, size=SizeOptions(dis=0.2, max_el=5e5))])


def test_depths_past_180(tmp_path):
    """An elevation model from -180 to 180 under a domain that runs past 180: its sizes and depths have no gap."""
    from oceanmeshstudio import tiff
    lon, lat = -180 + 0.5 * (np.arange(720) + 0.5), 90 - 0.5 * (np.arange(360) + 0.5)
    f = lambda x, y: -300 + 200 * np.cos(np.radians(2 * x)) * np.cos(np.radians(y))
    tiff.write_tiff(tmp_path / "z.tif", f(*np.meshgrid(lon, lat)).astype(np.float32), -180, 90, 0.5, 0.5, epsg=4326, geographic=True)
    L = G.read_geotiff(tmp_path / "z.tif")
    ring, h0, most, _ = RINGS["across 180"]
    n = Nest("n", outline=[np.array(ring, float)], h0=h0, dems=[L], size=SizeOptions(dis=None, wl=30, max_el=most, g=0.25))
    D = GL.make_domain([n], need_dem=True)
    S = build_size(D)
    m = generate(D, S, itmax=20, init="lattice")
    _, z = G.grid_data(m, L, CRS.geographic(), method="linear")
    assert np.isfinite(z).all() and np.abs(z - f(m.xy[:, 0], m.xy[:, 1])).max() < 10
    east = m.xy[:, 0] % 360 > 180
    h = S(D.proj.forward(m.xy[:, 0], m.xy[:, 1]))
    assert np.isfinite(h).all() and 0.7 < np.median(h[east]) / np.median(h[~east]) < 1.4


def test_the_viewer_shows_the_domain_where_it_is(tmp_path):
    from oceanmeshstudio.gui.server import State
    s = State(None, None)
    s._register_layer(world(), role="shoreline")
    shore = max(s.layers)
    size = {"use_dis": True, "dis": 0.25, "max_el": 4e5, "g": 0.25}
    r = s.build_domain({"nests": [{"name": "a", "outline": "extent", "h0": 1e5, "size": size, "shorelines": [shore]}]})
    assert not r["ok"] and r["too_wide"] and "no outline" in r["message"]
    for name in ("large", "ocean across 180"):
        ring = np.array(RINGS[name][0], float)
        L = s.layer_from_polygon({"coords": lonlat_to_merc(ring[:, 0], ring[:, 1]).tolist()})
        r = s.build_domain({"nests": [{"name": "a", "outline": L["id"], "h0": 1e5, "size": size, "shorelines": [shore]}]})
        assert r["ok"], r
        line, area = (next(i for i in r["layers"] if i["role"] == k) for k in ("prepared", "region"))
        assert np.allclose(line["merc_bbox"], area["merc_bbox"], atol=0.02)       # the shading and the boundary agree
        box = lonlat_to_merc(ring[:, 0], ring[:, 1])
        assert line["merc_bbox"][0] >= box[:, 0].min() - 0.01 and line["merc_bbox"][2] <= box[:, 0].max() + 0.01
        assert s.build_edgefx({"nests": []}).get("ok", True)


def test_smoothing_an_outline_anywhere():
    from oceanmeshstudio.crs import merc_to_lonlat
    from oceanmeshstudio.gui.server import State
    s = State(None, None)
    for name, (ring, *_) in RINGS.items():
        ring = np.array(ring, float)
        L = s.layer_from_polygon({"coords": lonlat_to_merc(ring[:, 0], ring[:, 1]).tolist()})
        for how in ("spline", "none"):
            r = s.smooth_layer({"id": L["id"], "method": how, "spacing": 5e4, "preview": True})
            assert r["ok"], r
            p = np.array(r["parts"][0])
            got = ball_area(merc_to_lonlat(p[:, 0], p[:, 1])[:-1])
            assert got == pytest.approx(ball_area(GL.as_drawn(ring, 0.25)), rel=0.6 if how == "spline" else 0.01), (name, how)


def test_long_jumps_are_drawn_the_short_way():
    L = G.LineLayer("a", "", CRS.geographic(), [np.array([[-170, 66], [-60, 60], [30, 70], [140, 70.0]]), np.array([[-180, -60], [180, -60], [180, 60], [-180, 60.0]])], [True, True])
    s = GL.short_ways(L)
    assert np.abs(s[:4, 1, 0] - s[:4, 0, 0]).max() < 111 and s[3, 1, 0] == 190
    assert np.abs(s[4:, 1, 0] - s[4:, 0, 0]).max() == 360                         # a box over the whole map stays one
