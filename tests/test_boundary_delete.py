"""Listing and deleting labelled boundaries, and the river layer (change improve-boundaries-..., part A)."""
import numpy as np
import pytest

from oceanmeshstudio import boundary as BC
from oceanmeshstudio.gui.server import State
from oceanmeshstudio.io import read_mesh, write_mesh
from oceanmeshstudio.mesh import BoundaryString, Mesh


def plate(n=13, holes=((3, 3), (3, 8), (8, 3))):
    """A square of right triangles with square holes, its outer edge open, river and mainland, each hole an island."""
    x, y = np.meshgrid(np.linspace(-75, -74.9, n), np.linspace(38, 38.1, n))
    tri = []
    for i in range(n - 1):
        for j in range(n - 1):
            if any(a <= i < a + 2 and b <= j < b + 2 for a, b in holes):
                continue
            k = i * n + j
            tri += [[k, k + 1, k + n + 1], [k, k + n + 1, k + n]]
    tri = np.array(tri)
    used = np.zeros(n * n, bool)
    used[tri] = True
    m = Mesh(np.c_[x.ravel(), y.ravel()][used], (np.cumsum(used) - 1)[tri], {"depth": np.full(used.sum(), 5.0)}, geographic=True).oriented()
    outer = BC.ordered_loops(m)[0][0]
    m, _ = BC.assign_boundary(m, int(outer[0]), int(outer[8]), "ocean")
    m, _ = BC.assign_boundary(m, int(outer[15]), int(outer[20]), "river")
    return BC.fill_unlabelled(m)[0]


def with_weir(m):
    inner = np.flatnonzero(~m.boundary_nodes)[:4]
    m.boundaries.append(BoundaryString("land", inner[:2], 24, [f"{b + 1} 2.5 1 1" for b in inner[2:]], inner[2:]))
    return m


def types(m):
    return sorted(BC.string_type(b) for b in m.boundaries)


def test_list_and_delete_one():
    m = plate()
    rows = BC.list_strings(m)
    assert [r["index"] for r in rows] == list(range(len(m.boundaries)))
    isl = [r for r in rows if r["type"] == "island"]
    assert len(isl) == 3 and isl[0]["nodes"] == 9 and 6000 < isl[0]["length"] < 8000
    new, gone = BC.delete_strings(m, [isl[1]["index"]])
    assert gone == {"island": 1} and types(new).count("island") == 2 and len(new.boundaries) == len(m.boundaries) - 1
    assert new.xy is m.xy or np.array_equal(new.xy, m.xy)
    assert np.array_equal(new.tri, m.tri) and types(m).count("island") == 3       # the original is untouched


def test_delete_type_and_all_keeps_weirs():
    m = with_weir(plate())
    new, gone = BC.delete_strings(m, "island")
    assert gone == {"island": 3} and "island" not in types(new)
    new, _ = BC.delete_strings(m, "all")
    assert types(new) == ["weir"] and new.boundaries[0].extra == m.boundaries[-1].extra
    new, gone = BC.delete_strings(m, "all", weirs=True)
    assert new.boundaries == [] and gone["weir"] == 1
    with pytest.raises(ValueError):
        BC.delete_strings(m, "coast")
    with pytest.raises(ValueError):
        BC.delete_strings(m, [99])


def test_string_off_the_mesh_edge(tmp_path):
    m = plate()
    inner = np.flatnonzero(~m.boundary_nodes)[[0, 1, 2]]
    m.boundaries.append(BoundaryString("land", inner, 20))
    write_mesh(tmp_path / "a.14", m)
    b = read_mesh(tmp_path / "a.14")
    i = next(k for k, s in enumerate(b.boundaries) if set(s.nodes) == set(inner))
    new, _ = BC.delete_strings(b, [i])
    write_mesh(tmp_path / "b.14", new)
    assert len(read_mesh(tmp_path / "b.14").boundaries) == len(m.boundaries) - 1


def test_state_list_delete_undo_and_river_layer(tmp_path):
    st = State(with_weir(plate()), tmp_path / "a.14")
    lay = {L["name"]: L["colour"] for L in st._bc_layers()}
    assert lay["river boundaries"] == "#2f6fd6" and lay["mainland boundaries"] == "orange"
    r = st.bc_list({})
    assert r["counts"] == {"open": 1, "mainland": 2, "island": 3, "river": 1, "weir": 1}
    row = next(x for x in r["rows"] if x["type"] == "river")
    line = st.bc_list({"index": row["index"], "version": r["version"]})
    assert line["ok"] and len(line["lines"][0]) == row["nodes"]
    p = np.mean(line["lines"][0][2:4], axis=0)
    at = st.bc_at({"x": p[0], "y": p[1], "r": 1e-7})
    assert at["ok"] and at["index"] == row["index"] and at["type"] == "river"
    assert not st.bc_at({"x": 0.9, "y": 0.9, "r": 1e-7})["ok"]
    d = st.bc_delete({"index": row["index"], "version": r["version"]})
    assert d["ok"] and d["deleted"] == {"river": 1} and "river boundaries" not in {L["name"] for L in d["layers"]}
    # an index from an older list is refused, not applied to another boundary
    old = st.bc_delete({"index": 0, "version": r["version"]})
    assert not old["ok"] and old["changed_since"] and len(st.mesh.boundaries) == 7
    st.undo_redo("undo")
    assert "river" in types(st.mesh)
    assert st.bc_delete({"type": "all"})["ok"] and types(st.mesh) == ["weir"]
    assert not st.bc_delete({"type": "island"})["ok"]
    st.undo_redo("undo")
    assert len(st.mesh.boundaries) == 8


def test_command_line(tmp_path, capsys):
    from oceanmeshstudio.cli import main
    write_mesh(tmp_path / "a.14", plate())
    main(["bc-delete", str(tmp_path / "a.14")])
    assert "river" in capsys.readouterr().out
    main(["bc-delete", str(tmp_path / "a.14"), str(tmp_path / "b.14"), "--type", "island"])
    assert "island" not in types(read_mesh(tmp_path / "b.14"))
