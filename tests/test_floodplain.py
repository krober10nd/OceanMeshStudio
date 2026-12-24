"""Over land: only what water reaches, a floodplain drawn already, sizes that go by the shoreline and not by the edge of the mesh, and the largest size over land."""
import numpy as np
import pytest

import oceanmeshstudio as oms
from oceanmeshstudio import geodata as G
from oceanmeshstudio.crs import CRS
from oceanmeshstudio.domain import Domain, Nest
from oceanmeshstudio.edgefx import SizeOptions, build_size, check_options
from oceanmeshstudio.quality import element_size

M = np.pi * 6371000.0 / 180
ll = lambda *q: np.asarray(q, float) / M
BOX = [ll((-6000, -4000), (6000, -4000), (6000, 6000), (-6000, 6000))]


def ground(x, y):
    """Sea south of y = 0; land rises 1 m in 400 m to the north.  A valley at x = -3000 stays low; a pit round (2500, 4000) is 2 m, in ground of 10 m."""
    z = np.where(y < 0, np.maximum(y / 200, -15), y / 400)
    z = np.where((y > 0) & (np.abs(x + 3000) < 300), np.minimum(z, 1.5), z)
    z = np.where(np.hypot(x - 2500, y - 4000) < 900, 2.0, z)
    return z


def dem(fn=ground, half=9000.0, cell=50.0):
    n = int(2 * half / cell)
    p = -half + (np.arange(n) + 0.5) * cell
    X, Y = np.meshgrid(p, -p)
    z = np.asarray(fn(X, Y), np.float32)
    return G.RasterLayer("dem", "", CRS.geographic(), n, n, p[0] / M, -p[0] / M, cell / M, -cell / M, lambda r0, r1, c0, c1, s: z[r0:r1:s, c0:c1:s])


def land(*holes):
    return G.LineLayer("shore", "", CRS.geographic(), [ll((-9000, 0), (9000, 0), (9000, 9000), (-9000, 9000)), *holes], [True] * (1 + len(holes)))


def nest(**k):
    return Nest(**{"name": "n", "outline": BOX, "shorelines": [land()], "dems": [dem()], "h0": 200, "size": SizeOptions(dis=0.2, g=0.2, max_el=1000), **k})


wet = lambda D, *q: D.inside(D.from_lonlat(ll(*q))).tolist()
SEA, SHORE_LAND, VALLEY, HIGH, PIT = (0, -1000), (0, 800), (-3000, 4500), (0, 4000), (2500, 4000)


def test_only_ground_that_water_reaches():
    D = Domain([nest(floodplain=5.0)])
    assert wet(D, SEA, SHORE_LAND, VALLEY, HIGH, PIT) == [True, True, True, False, False]
    assert any("not connected to it left out" in t for t in D.data[0].notes)
    m = oms.generate(D, build_size(D), itmax=15)
    m = getattr(m, "mesh", m)
    assert np.hypot(*(m.xy * M - PIT).T).min() > 900                                       # nothing is meshed there
    D = Domain([nest(floodplain=5.0, seeds=[ll(PIT)[0]])])                                  # a seed adds to the open water
    assert wet(D, SEA, SHORE_LAND, VALLEY, HIGH, PIT) == [True, True, True, False, True]
    D = Domain([nest(floodplain=5.0, seeds=[ll(HIGH)[0]])])
    assert wet(D, HIGH, PIT) == [False, False] and any("above 5 m" in t for t in D.data[0].notes)


def test_a_lake_is_left_out_and_without_a_floodplain_nothing_changes():
    lake = ll((-600, 3400), (600, 3400), (600, 4600), (-600, 4600))
    assert wet(Domain([nest(shorelines=[land(lake)])]), (0, 4000), SEA) == [True, True]
    assert wet(Domain([nest(shorelines=[land(lake)], floodplain=5.0)]), (0, 4000), SEA) == [False, True]


def test_a_finer_nest_is_filled_from_the_coarser_one():
    """The inner nest holds the pit and the upper valley, but no sea: the valley is wet through the outer nest."""
    inner = nest(name="inner", h0=100, floodplain=5.0, outline=[ll((-4200, 2500), (4200, 2500), (4200, 5500), (-4200, 5500))])
    D = Domain([nest(floodplain=5.0), inner])
    assert wet(D, VALLEY, PIT, HIGH, SEA) == [True, False, False, True]


def test_both_sides_of_a_weir_are_flooded():
    line = G.LineLayer("levee", "", CRS.geographic(), [ll((1900, 4000), (3100, 4000))], [False])
    assert wet(Domain([nest(floodplain=5.0, weirs=[(line, 4.0, 60, 200)])]), (2500, 4500), (2500, 3500)) == [True, True]


def test_sizes_go_by_the_shoreline():
    """At the 5 m contour, 2000 m from the shoreline, elements are as large as the distance asks for, or as the limit over land allows."""
    for size, want in ((SizeOptions(dis=0.2, g=0.3, max_el=1000), 580), (SizeOptions(dis=0.2, g=0.3, max_el=1000, max_el_land=300), 300),
                       (SizeOptions(dis=0, fs=3, g=0.3, max_el=1000, max_el_land=300), 300)):
        D = Domain([nest(floodplain=5.0, size=size)])
        F = build_size(D)
        at = lambda *q: F(D.from_lonlat(ll(*q)))
        assert np.allclose(at((0, 1900), (4500, 1900)), want, rtol=0.07), want
        assert at((0, 0))[0] < 260 and at((0, -3500))[0] > 600
    D = Domain([nest(floodplain=5.0, size=SizeOptions(dis=0.2, g=0.3, max_el=1000, max_el_land=300, land_from=3.0))])       # only from 3 m up
    F = build_size(D)
    assert F(D.from_lonlat(ll((0, 1700))))[0] <= 301 and F(D.from_lonlat(ll((0, 800))))[0] == pytest.approx(360, rel=0.05)


def test_a_floodplain_drawn_already():
    """No elevation model: the mesh goes to the drawn line, and the sizes still go by the shoreline."""
    area = lambda parts, closed: G.LineLayer("flood", "", CRS.geographic(), parts, closed)
    ring = ll((-5000, -500), (5000, -500), (5000, 3000), (-5000, 3000))
    hole = ll((-1000, 1000), (1000, 1000), (1000, 2000), (-1000, 2000))
    n = nest(dems=[], flood_area=[area([ring, hole], [True, True])], size=SizeOptions(dis=0.2, g=0.3, max_el=1000, max_el_land=300))
    D = Domain([n])
    assert wet(D, SEA, (3000, 2500), (0, 1500), (0, 3500)) == [True, True, False, False]
    F = build_size(D)
    assert F(D.from_lonlat(ll((3000, 2900))))[0] == pytest.approx(300, rel=0.03) and F(D.from_lonlat(ll((3000, 0))))[0] < 260
    m = oms.generate(D, F, itmax=15)
    m = getattr(m, "mesh", m)
    up = m.xy[:, 1] * M
    assert 2950 < up.max() < 3050 and element_size(m)[up[m.tri].min(axis=1) > 2000].mean() > 230
    m, _ = oms.make_bc(m, method="domain", domain=D)
    b = [q for q in m.boundaries if q.kind == "land"]
    assert b and any((m.xy[q.nodes, 1] * M > 2900).sum() > 10 for q in b)                    # the floodplain's edge is land
    # an open line: joined over the water, or refused
    over = ll((-5000, -500), (-5000, 3000), (5000, 3000), (5000, -500))
    assert wet(Domain([nest(dems=[], flood_area=[area([over], [False])])]), (3000, 2500), (0, 3500)) == [True, False]
    with pytest.raises(ValueError, match="open line"):
        Domain([nest(dems=[], flood_area=[area([ll((-5000, 500), (-4000, 3000), (5000, 3000), (5000, 500))], [False])])])


def test_settings_that_cannot_work():
    say = lambda **k: [(c["level"], c["field"]) for c in check_options(200, SizeOptions(**k))]
    assert say(max_el_land=100) == [("error", "max_el_land")] and say(max_el=500, max_el_land=600) == [("warning", "max_el_land")] and say(max_el=500, max_el_land=300) == []


def test_the_sample_leaves_its_hollow_out(tmp_path):
    from oceanmeshstudio import sample
    D = Domain(sample.nests(sample.write(tmp_path)))
    x, y, _ = sample._HOLLOW
    assert D.inside(D.from_lonlat(sample._to_lonlat([(x, y), (-2200, 7900), (0, 4000)]))).tolist() == [False, True, True]
    F = build_size(D)
    edge = D.from_lonlat(sample._to_lonlat([(-2200, 8900), (8000, 2700)]))
    assert (F(edge) > 130).all() and (F(edge) <= 151).all()
