"""Opening, checking and saving large meshes: the quick ways give exactly what the plain ones do, on any number of cores."""
import numpy as np
import pytest

from oceanmeshstudio import cancel
from oceanmeshstudio import io as IO
from oceanmeshstudio import numtext as NT
from oceanmeshstudio import parallel as par
from oceanmeshstudio import quality as Q
from oceanmeshstudio.issues import Thresholds, find_issues
from oceanmeshstudio.mesh import Mesh


@pytest.fixture(autouse=True)
def small_pieces(monkeypatch):
    monkeypatch.setattr(NT, "PIECE", 3000)
    monkeypatch.setattr(par, "GRAIN", 500)
    yield
    cancel.clear()


def rough(n=9000, seed=0):
    """A mesh with every kind of trouble."""
    from scipy.spatial import Delaunay
    rng = np.random.default_rng(seed)
    x = rng.random((n, 2)) * [3, 2] + [-75, 38]
    t = Delaunay(x).simplices
    t = t[rng.random(len(t)) > 0.06]
    t = np.vstack([t, t[:3], t[5:7][:, [1, 0, 2]], rng.integers(0, n, (4, 3))])
    x[7] = x[8] + 1e-10                                          # two nodes in one place
    return Mesh(x, t[(t[:, 0] != t[:, 1]) & (t[:, 1] != t[:, 2]) & (t[:, 0] != t[:, 2])], {"depth": rng.random(n) * 50})


def block(text):
    return np.frombuffer(text.encode(), np.uint8)


def test_numbers_are_those_of_python():
    rng = np.random.default_rng(1)
    rows = []
    for i in range(3000):
        a = rng.normal() * 10.0 ** rng.integers(-6, 7)
        rows.append([str(i + 1), "%.10f" % a, "%.*f" % (int(rng.integers(0, 9)), -a), ["-0.000", "5.", ".25", "-180", "%.16f" % (a % 1)][i % 5]])
    want = np.array([[float(v) for v in r] for r in rows])
    for end, gap in (("\n", " "), ("\r\n", "   "), ("\n", "\t")):
        text = end.join((" " if i % 7 == 0 else "") + gap.join(r) for i, r in enumerate(rows)) + end
        for t in (text, text.rstrip()):
            got = NT.table(block(t), 3000, 4)
            assert got.tobytes() == want.tobytes()                # to the last bit, and the sign of zero
    rows[1500][2] = "1.5e-3"                                      # left to numpy's reader
    want[1500, 2] = 1.5e-3
    assert np.array_equal(NT.table(block("\n".join(map(" ".join, rows))), 3000, 4), want)


@pytest.mark.parametrize("bad", ["12 3 4", "12 3 4 5 6", "12 3 x 5", "12 3 4-5 6", "1.2.3 4 5 6", "", "- 1 2 3"])
def test_other_lines_are_not_guessed(bad):
    lines = ["1 2 3 4"] * 1000
    lines[600] = bad
    assert NT.table(block("\n".join(lines)), 1000, 4) is None


def test_written_as_python_writes(tmp_path):
    rng = np.random.default_rng(2)
    n = 4000
    x = rng.normal(size=n) * 10.0 ** rng.integers(-8, 8, n)
    x[:9] = [0.0, -0.0, 0.5, 1.5, -2.5, 0.99999999999, -1e-12, 123456.0000005, 0.125]
    x[9:400] = rng.integers(-4000, 4000, 391) / 64                # many exact halves
    k = rng.integers(0, 10 ** 7, n)
    for places in (0, 2, 5, 6, 10):
        with open(tmp_path / "a", "w", newline="\n") as fh:
            fh.write("head\n")
            IO._rows(fh, [k, x], ["%d", f"%.{places}f"])
            fh.write("tail\n")
        assert (tmp_path / "a").read_text() == "head\n" + "".join("%d %.*f\n" % (a, places, b) for a, b in zip(k.tolist(), x.tolist())) + "tail\n"
    x[17] = np.nan
    with open(tmp_path / "a", "w", newline="\n") as fh:
        IO._rows(fh, [k, x], ["%d", "%.3f"])
    assert (tmp_path / "a").read_text().splitlines()[17] == f"{k[17]} nan"


def test_a_file_comes_back_with_its_boundaries(tmp_path):
    from oceanmeshstudio.mesh import BoundaryString
    m = rough(3000)
    m.boundaries = [BoundaryString("open", np.arange(5), None), BoundaryString("land", np.arange(9, 30), 20)]
    IO.write_fort14(tmp_path / "a.14", m)
    a = IO.read_fort14(tmp_path / "a.14")
    text = (tmp_path / "a.14").read_text().replace("\n", "\r\n")
    (tmp_path / "b.14").write_text(text, newline="")
    (tmp_path / "c.14").write_text(text.replace("\r\n", " \n").replace("1 ", "1e0 ", 1), newline="")
    for b in (IO.read_fort14(tmp_path / "b.14"), a):
        assert np.array_equal(b.tri, m.tri) and np.allclose(b.xy, m.xy, atol=6e-11) and b.title == m.title
        assert [(q.kind, q.ibtype, q.nodes.tolist()) for q in b.boundaries] == [(q.kind, q.ibtype, q.nodes.tolist()) for q in m.boundaries]
    lines = (tmp_path / "a.14").read_text().split("\n")
    lines[1500] += " 9 9"                                         # a line with more: read one by one, as before
    (tmp_path / "d.14").write_text("\n".join(lines))
    assert np.array_equal(IO.read_fort14(tmp_path / "d.14").xy, a.xy)


def test_edge_tables_against_sorting():
    m = rough()
    t, M, n = m.tri, m.n_elems, m.n_nodes
    he = np.concatenate([t[:, [1, 2]], t[:, [2, 0]], t[:, [0, 1]]])
    uk, inv, count = np.unique(he.min(axis=1) * n + he.max(axis=1), return_inverse=True, return_counts=True)
    assert np.array_equal(m.edges, np.c_[uk // n, uk % n]) and np.array_equal(m.elem_edge, inv.reshape(3, M).T) and np.array_equal(m.edge_count, count)
    for e in np.r_[np.arange(50), np.flatnonzero(count > 2)[:20]]:
        on = np.flatnonzero((inv.reshape(3, M) == e).any(axis=0))
        assert set(m.edge_elems[e].tolist()) - {-1} <= set(on.tolist()) and (m.edge_elems[e] >= 0).sum() == min(len(on), 2)
    ptr, el = m.node_elems
    for v in (0, 7, n - 1):
        assert el[ptr[v]:ptr[v + 1]].tolist() == np.flatnonzero((t == v).any(axis=1)).tolist()
    r = find_issues(m)
    s = np.sort(t, axis=1)
    _, i, c = np.unique(s, axis=0, return_inverse=True, return_counts=True)
    c = c[np.ravel(i)]
    assert r.issues["duplicate_elem"].index.tolist() == np.flatnonzero(c > 1).tolist() and r.issues["duplicate_elem"].count >= 10
    assert r.issues["duplicate_node"].index.tolist() == [8]


def test_order_by_counting():
    k = np.random.default_rng(3).integers(0, 700, 30_000)
    o, first = par.order(k, 700)
    assert np.array_equal(o, np.argsort(k, kind="stable")) and np.array_equal(np.diff(first), np.bincount(k, minlength=700))


def test_the_same_on_any_number_of_cores():
    from oceanmeshstudio.gui.server import State
    th, got = Thresholds(dt=20.0, max_slope=0.01), []
    for c in (1, 2, 5):
        with par.using(c):
            m = rough()
            r = find_issues(m, th)
            s = State(m, "a.14", leaf=700)
            assert np.array_equal(s.chunk_of, s.tree.assign(s._tri_merc(m.tri).mean(axis=1)))        # the tree's own answer
            got.append([(k, v.index.tobytes(), v.value.tobytes()) for k, v in r.issues.items()] + [Q.element_field(m, f, dt=2.0).tobytes() for f in Q.ELEMENT_FIELDS]
                       + [m.neighbors.tobytes(), s.chunk_box, s.tree.value, [e.tolist() for e in s.chunk_elems]])
            assert sum(v.count > 0 for v in r.issues.values()) > 12
    assert got[0] == got[1] == got[2]


def test_stop_does_not_break_into_putting_things_in_place(tmp_path):
    """A mesh is shown, or a file written, wholly or not at all."""
    from oceanmeshstudio.gui.server import State
    m = rough()
    cancel.request()
    with par.using(2):
        s = State(m, "a.14")
        IO.write_fort14(tmp_path / "a.14", m)
        with pytest.raises(cancel.Cancelled):
            IO.read_fort14(tmp_path / "a.14")                     # reading may be stopped
    cancel.clear()
    assert s.report.total() == find_issues(rough()).total() and IO.read_fort14(tmp_path / "a.14").n_elems == m.n_elems


def test_cell_averages_at_all_nodes_and_at_some():
    from oceanmeshstudio import geodata as G
    from test_oceanmeshstudio import DATA
    L = G.load_layer(DATA / "cudem_netcdf4.nc")
    b = L.lonlat_bbox()
    x = np.random.default_rng(4).random((3000, 2)) * [b[2] - b[0], b[3] - b[1]] + [b[0], b[1]]
    from scipy.spatial import Delaunay
    m = Mesh(x, Delaunay(x).simplices, geographic=True)
    K, z = G.grid_data(m, L, G.CRS.geographic(), method="ca")
    some = np.arange(5, 3000, 7)
    K2, z2 = G.grid_data(m, L, G.CRS.geographic(), nodes=some, method="ca")
    assert np.isfinite(z).mean() > 0.5 and np.array_equal(z[some], z2, equal_nan=True) and np.array_equal(K2, some)
