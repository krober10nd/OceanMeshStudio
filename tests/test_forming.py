"""The mesh as it forms: the points handed over while a mesh is generated, and the pictures made of them."""
from base64 import b64decode

import numpy as np
import pytest
from test_front import bay, star

from oceanmeshstudio import meshgen as MG
from oceanmeshstudio import parallel as par
from oceanmeshstudio.crs import lonlat_to_merc
from oceanmeshstudio.edgefx import build_size
from oceanmeshstudio.gui import forming as F

read = lambda r, k, t: np.frombuffer(b64decode(r[k]), t)


@pytest.fixture(scope="module")
def run():
    D = bay([star()], h0=400)
    S = build_size(D)
    f, seen = F.Forming(D, S), []

    def take(p, laying):
        f.take(p, laying)
        seen.append((p, p.copy(), laying))
    return D, S, f, seen, MG.generate(D, S, on_points=take)


def around(lon0, lat0, lon1, lat1):
    a, b = lonlat_to_merc(np.array([lon0, lon1]), np.array([lat1, lat0]))
    return [a[0], a[1], b[0], b[1]]


ALL = around(-70.7, 39.5, -69.3, 40.5)


def test_the_mesh_is_the_same_and_the_points_are_let_be(run):
    D, S, f, seen, m = run
    other = MG.generate(D, S)
    assert np.array_equal(m.xy, other.xy) and np.array_equal(m.tri, other.tri)
    assert all(np.array_equal(p, was) for p, was, _ in seen)                            # nobody changes them afterwards
    laying = [s for _, _, s in seen]
    rows = sum(laying)
    assert rows > 1 and laying == [True] * rows + [False] * (len(laying) - rows) and len(laying) > rows
    n = [len(p) for p, _, s in seen if s]
    assert n == sorted(n) and f.now[0] == len(seen)


def test_in_tiles_too(monkeypatch):
    monkeypatch.setattr(MG, "TILE", 1500)
    D = bay([star()], h0=300)
    S, seen = build_size(D), []
    with par.using(2):
        m = MG.generate(D, S, on_points=lambda p, laying: seen.append((len(p), laying)))
        assert np.array_equal(m.xy, MG.generate(D, S).xy)
    assert len(seen) > 2 and seen[0][1] and not seen[-1][1]


def test_rows_as_they_come(run):
    D, S, _, seen, _ = run
    f = F.Forming(D, S)
    assert f.picture(ALL)["same"]                                                        # nothing yet
    f.take(seen[0][0], True)
    a = f.picture(ALL)
    assert a["laying"] and a["points"] == len(seen[0][0]) and read(a, "new", "u1").all()
    f.take(seen[1][0], True)
    b = f.picture(ALL, a["round"])
    new = read(b, "new", "u1")
    assert not b.get("same") and 0 < new.sum() < len(new) and f.picture(ALL, b["round"])["same"]
    # no triangle where the rows have not been, and none over land
    at = read(b, "at", "<u2").reshape(-1, 2) / 65535
    tri = read(b, "tri", "<u2").reshape(-1, 3)
    assert 0 < len(tri) < len(read(f_all(D, S, seen[-1][0]), "tri", "<u2")) / 3 and tri.max() < len(at)
    box = np.array(b["box"])
    m = box[:2] + at * (box[2:] - box[:2])
    want = lonlat_to_merc(*D.to_lonlat(seen[1][0]).T)
    from scipy.spatial import cKDTree
    assert len(at) == len(want) and cKDTree(want).query(m)[0].max() < 2e-5 * (box[2] - box[0])


def f_all(D, S, p):
    f = F.Forming(D, S)
    f.take(p)
    return f.picture(ALL)


def test_many_points_are_thinned_and_few_are_not(run):
    D, S, _, _, _ = run
    r = np.random.default_rng(0)
    ll = np.c_[r.uniform(-70.6, -69.4, 1_000_000), r.uniform(39.6, 40.4, 1_000_000)]
    f = F.Forming(D, S)
    f.take(D.from_lonlat(ll))
    a = f.picture(ALL)
    assert a["points"] == 1_000_000 and 10_000 < a["shown"] <= F.PLACES[0] * F.PLACES[1] and a["tri"] == ""
    near = around(-70.58, 39.61, -70.53, 39.65)
    b = f.picture(near)
    x = near[2] - near[0], near[3] - near[1]
    box = [near[0] - F.MARGIN * x[0], near[1] - F.MARGIN * x[1], near[2] + F.MARGIN * x[0], near[3] + F.MARGIN * x[1]]
    m = lonlat_to_merc(*ll.T)
    inside = ((m >= box[:2]) & (m <= box[2:])).all(axis=1).sum()
    assert b["shown"] == inside <= F.CLOSE and b["tri"]
    # a map that has gone round the globe once more, one that shows none of it, and one of the whole world
    assert f.picture([near[0] + 1, near[1], near[2] + 1, near[3]])["shown"] == b["shown"]
    assert f.picture(around(10, 50, 11, 51))["shown"] == 0
    assert f.picture([-0.2, 0, 1.2, 1])["shown"] > 0
    assert not f.picture([0.5, 0.5, 0.5, 0.5])["ok"]


def test_the_server_answers_without_a_run():
    from oceanmeshstudio.gui.server import QUICK_PATHS, State
    assert State(None, None).forming is None and "/api/build/forming" in QUICK_PATHS
