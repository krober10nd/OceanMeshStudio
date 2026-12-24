"""The sample harbor: its files agree with each other, are never written over when changed, and mesh from Python."""
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import breadth_first_order, minimum_spanning_tree
from scipy.spatial import cKDTree

import oceanmeshstudio as oms
from oceanmeshstudio import sample
from oceanmeshstudio.geodata import load_layer


def test_elevation_is_zero_along_the_shoreline(tmp_path):
    f = sample.write(tmp_path / "s")
    shore, dem = load_layer(f["shoreline"]), load_layer(f["elevation"])
    assert len(shore.parts) == 3 and all(shore.closed)
    line = load_layer(f["waterline"])                            # the same coast, without the far sides that close the mainland
    assert len(line.parts) == 3 and set(map(tuple, line.parts[0].tolist())) <= set(map(tuple, shore.parts[0].tolist())) and line.parts[0][:, 1].max() < shore.parts[0][:, 1].max()
    p = np.vstack(shore.parts)
    lo, hi = np.array(sample._to_lonlat([sample.BOX[:2]])[0]), np.array(sample._to_lonlat([sample.BOX[2:]])[0])
    p = p[((p > lo + 0.001) & (p < hi - 0.001)).all(axis=1)]
    c, r = dem.colrow(p[:, 0], p[:, 1])
    z, i, j = dem.read(), np.floor(r).astype(int), np.floor(c).astype(int)
    a, b = r - i, c - j                                          # bilinear between the four cells round a point of the shoreline
    v = (z[i, j] * (1 - a) + z[i + 1, j] * a) * (1 - b) + (z[i, j + 1] * (1 - a) + z[i + 1, j + 1] * a) * b
    assert np.abs(v).max() < 0.5 and np.sqrt(np.mean(v ** 2)) < 0.1
    assert z.min() < -20 and 20 < z.max() < 80 and np.isfinite(z).all()


def test_in_the_open_ocean():
    lo, hi = sample._to_lonlat([(sample.BOX[0], sample.BOX[1])])[0], sample._to_lonlat([(sample.BOX[2], sample.BOX[3])])[0]
    assert -61 < lo[0] < hi[0] < -59 and 34 < lo[1] < hi[1] < 36


def test_same_files_used_again_changed_ones_kept(tmp_path):
    a = sample.write(tmp_path / "s")
    before = Path(a["elevation"]).stat().st_mtime_ns
    assert sample.write(tmp_path / "s") == a and Path(a["elevation"]).stat().st_mtime_ns == before
    Path(a["shoreline"]).write_text('{"mine": 1}')
    b = sample.write(tmp_path / "s")
    assert Path(a["shoreline"]).read_text() == '{"mine": 1}' and Path(b["folder"]).name == "s 2"
    Path(b["elevation"]).unlink()                                # a missing file is made again in place
    assert sample.write(tmp_path / "s") == b and Path(b["elevation"]).exists()


def test_meshes_from_python(tmp_path):
    n = sample.nests(sample.write(tmp_path / "s"))
    D = oms.Domain(n)
    m = oms.generate(D, oms.build_size(D))
    m = getattr(m, "mesh", m)
    assert 9000 < m.n_nodes < 18000 and oms.find_issues(m).counts()["inverted"] == 0
    # over the land up to the contour, with every piece of the shoreline an element edge
    m, _ = oms.interp_depth(m, n[0].dems[0], n[0].dems[0].crs)
    land = m.depth < 0
    assert 0.2 < land.mean() < 0.8 and -1.35 * sample.FLOODPLAIN < m.depth.min() < -0.8 * sample.FLOODPLAIN
    assert len(m.constraints) > 500 and m.constraint_edges_present().all()
    w = [b for b in m.boundaries if b.back is not None and len(b.back)]
    levee = m.xy[np.r_[w[0].nodes, w[0].back]]
    c = m.constraints[cKDTree(levee).query(m.xy[m.constraints].mean(axis=1))[0] > 0.0008]      # the edges that are not the levee's
    assert len(c) > 800
    z = m.depth[np.unique(c)]
    assert np.abs(z).max() < 1.0 and np.sqrt(np.mean(z ** 2)) < 0.25
    # the levee: one weir, higher than the ground on both sides, and nothing gets round its ends below its crest
    assert len(w) == 1 and len(w[0].nodes) > 80 and oms.weirs.check_weirs(D) == []
    ground = -m.depth[np.r_[w[0].nodes, w[0].back]]
    assert ground.max() < sample.CREST + 0.15 and np.median(ground) < sample.CREST - 1
    sea, low = (int(np.argmin(np.hypot(*(m.xy - sample._to_lonlat([q])[0]).T))) for q in ((0, 4000), (-2200, 7900)))
    assert m.depth[sea] > 3 and -1.5 < m.depth[low] < 0
    assert sample.CREST < _way_round(m, sea, low) < sample.FLOODPLAIN


def _way_round(m, a, b):
    """The lowest level at which water at node a reaches node b over the elements, weirs standing."""
    z, t = -m.depth, m.tri
    e = np.unique(np.sort(np.vstack([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1), axis=0)
    tree = minimum_spanning_tree(coo_matrix((np.maximum(z[e[:, 0]], z[e[:, 1]]) + 100, e.T), (m.n_nodes,) * 2))
    up, level = breadth_first_order(tree + tree.T, a, directed=False)[1], z[b]
    while b != a:
        b = up[b]
        level = max(level, z[b])
    return level


def test_route_and_command_line(tmp_path, capsys):
    from oceanmeshstudio.cli import main
    from oceanmeshstudio.gui.server import State
    r = State(None, None).sample({})
    assert r["ok"] and Path(r["folder"]) == Path.home() / sample.FOLDER and [x["h0"] for x in r["nests"]] == [200, 50]
    assert all(len(x["outline"]) == 4 for x in r["nests"])
    assert main(["sample", str(tmp_path / "c")]) == 0
    assert all((tmp_path / "c" / f).exists() for f in sample.FILES.values()) and "made-up" in capsys.readouterr().out


def test_home_that_cannot_be_written(tmp_path, monkeypatch):
    from oceanmeshstudio.debuglog import cache_dir
    from oceanmeshstudio.gui.server import State
    f = tmp_path / "file"
    f.write_text("")
    monkeypatch.setattr(Path, "home", lambda: f)
    r = State(None, None).sample({})
    assert r["ok"] and Path(r["folder"]).is_relative_to(cache_dir())
