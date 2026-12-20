"""Editing imported shorelines: deleting sections, saving in the layer's own format and coordinate system with its
attributes, projects keeping unsaved edits (change add-patches-shoreline-edits-and-cleanup, part D).

Author: Keith Roberts.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

UTM18_PRJ = ('PROJCS["NAD_1983_UTM_Zone_18N",GEOGCS["GCS_North_American_1983",DATUM["D_North_American_1983",'
             'SPHEROID["GRS_1980",6378137.0,298.257222101]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],'
             'PROJECTION["Transverse_Mercator"],PARAMETER["False_Easting",500000.0],PARAMETER["False_Northing",0.0],'
             'PARAMETER["Central_Meridian",-75.0],PARAMETER["Scale_Factor",0.9996],PARAMETER["Latitude_Of_Origin",0.0],UNIT["Meter",1.0]]')


def _lines_state(parts, closed):
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.gui.server import State
    st = State(None, None)
    lid = st._register_layer(G.LineLayer("coast", "", CRS.geographic(), [np.asarray(p, float) for p in parts], list(closed)),
                             role="shoreline")["id"]
    return st, lid


def _merc(ll):
    from oceanmeshstudio.crs import lonlat_to_merc
    ll = np.asarray(ll, float)
    return lonlat_to_merc(ll[:, 0], ll[:, 1])


def test_delete_a_section_of_an_open_line_splits_it_and_undo_joins_it():
    line = np.c_[np.linspace(-75, -74, 60), np.full(60, 38.5)]
    st, lid = _lines_state([line], [False])
    r = st.vector_edit({"id": lid, "op": "delete_range", "part": 0, "index": 10, "index2": 50})
    L = st.layers[lid]
    assert r["ok"] and r["message"] == "deleted 39 points"
    assert [len(q) for q in L.parts] == [11, 10] and L.closed == [False, False]
    assert np.array_equal(L.parts[0][-1], line[10]) and np.array_equal(L.parts[1][0], line[50])
    assert L.info["edited"] and L.info["name"].endswith("(edited)")
    st.vector_edit({"id": lid, "op": "undo"})
    assert len(L.parts) == 1 and np.array_equal(L.parts[0], line)


def test_delete_a_section_of_a_ring_opens_it_the_short_or_long_way():
    t = np.linspace(0, 2 * np.pi, 20, endpoint=False)
    ring = np.c_[-75 + 0.1 * np.cos(t), 38 + 0.1 * np.sin(t)]
    st, lid = _lines_state([ring], [True])
    L = st.layers[lid]
    st.vector_edit({"id": lid, "op": "delete_range", "part": 0, "index": 2, "index2": 5})
    assert len(L.parts) == 1 and not L.closed[0] and len(L.parts[0]) == 18
    assert np.array_equal(L.parts[0][0], ring[5]) and np.array_equal(L.parts[0][-1], ring[2])
    st.vector_edit({"id": lid, "op": "undo"})
    st.vector_edit({"id": lid, "op": "delete_range", "part": 0, "index": 2, "index2": 5, "way": "long"})
    assert len(L.parts[0]) == 4 and np.array_equal(L.parts[0], ring[[2, 3, 4, 5]])
    # a ring stored with its first point repeated behaves the same
    st2, lid2 = _lines_state([np.vstack([ring, ring[:1]])], [True])
    st2.vector_edit({"id": lid2, "op": "delete_range", "part": 0, "index": 2, "index2": 5})
    assert len(st2.layers[lid2].parts[0]) == 18


def test_delete_in_an_area_on_a_million_point_layer():
    rng = np.random.default_rng(3)
    t = np.linspace(0, 2 * np.pi, 1000, endpoint=False)
    cx, cy = rng.uniform(-80, -70, 1000), rng.uniform(30, 40, 1000)
    rings = [np.c_[x + 0.05 * np.cos(t), y + 0.05 * np.sin(t)] for x, y in zip(cx, cy)]
    st, lid = _lines_state(rings, [True] * len(rings))
    L = st.layers[lid]
    assert L.n_vertices == 1_000_000
    box = np.array([[-76, 34], [-74, 34], [-74, 36], [-76, 36]], float)
    t0 = time.time()
    r = st.vector_edit({"id": lid, "op": "delete_area", "polygon": _merc(box).tolist()})
    dt = time.time() - t0
    assert r["ok"] and dt < 20, dt
    allp = np.vstack(L.parts)
    inside = (allp[:, 0] > -76) & (allp[:, 0] < -74) & (allp[:, 1] > 34) & (allp[:, 1] < 36)
    assert not inside.any()
    hit = sum(1 for x, y in zip(cx, cy) if -76.05 < x < -73.95 and 33.95 < y < 36.05)
    assert hit > 0 and L.n_vertices < 1_000_000
    assert any(not c for c in L.closed)                  # rings the box cut are now open lines
    st.vector_edit({"id": lid, "op": "undo"})
    assert L.n_vertices == 1_000_000 and all(L.closed)


def _utm_shapefile(tmp_path):
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    utm = CRS.from_wkt(UTM18_PRJ)
    a = np.c_[np.linspace(400000, 420000, 50), np.linspace(4250000, 4260000, 50)]
    b = np.c_[[430000, 431000, 431000, 430000], [4270000, 4270000, 4271000, 4271000]]
    ll = lambda q: utm.to_lonlat(q[:, 0], q[:, 1])
    p = tmp_path / "coast.shp"
    G.write_features(p, [([ll(a)], {"NAME": "north shore", "LEVEL": 1})], polygons=False, crs=utm, prj=UTM18_PRJ)
    G.write_features(tmp_path / "isle.shp", [([ll(b)], {"NAME": "isle", "LEVEL": 2})], polygons=True, crs=utm, prj=UTM18_PRJ)
    return p, a, utm


def test_save_beside_keeps_format_coordinates_and_attributes(tmp_path):
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.gui.server import State
    p, a, utm = _utm_shapefile(tmp_path)
    st = State(None, None)
    info = st.add_layer(str(p))
    lid = info["id"]
    assert st.layers[lid].records == [{"NAME": "north shore", "LEVEL": 1}]
    st.vector_edit({"id": lid, "op": "delete_range", "part": 0, "index": 20, "index2": 30})
    r = st.vector_save({"id": lid, "mode": "beside"})
    assert r["ok"] and r["files"] == [str(tmp_path / "coast_edited.shp")] and "UTM" in r["message"].upper()
    assert (tmp_path / "coast_edited.prj").read_text() == UTM18_PRJ
    back = G.load_layer(tmp_path / "coast_edited.shp")
    raw = G.read_shapefile(tmp_path / "coast_edited.shp", crs=None)
    native = [utm.from_lonlat(q[:, 0], q[:, 1]) for q in raw.parts]
    assert len(native) == 2 and np.abs(native[0] - a[:21]).max() < 1e-3 and np.abs(native[1] - a[30:]).max() < 1e-3
    # the two pieces stay one feature with the original attributes (each piece carries them)
    assert [back.records[k] for k in back.rec_of] == [{"NAME": "north shore", "LEVEL": 1}] * 2
    L = st.layers[lid]
    assert L.info["path"] == str(tmp_path / "coast_edited.shp") and not L.info["edited"] and "(edited)" not in L.info["name"]
    # a later Save writes to the same file
    st.vector_edit({"id": lid, "op": "delete_part", "part": 1})
    assert st.vector_save({"id": lid, "mode": "beside"})["files"] == [str(tmp_path / "coast_edited.shp")]
    assert len(G.load_layer(tmp_path / "coast_edited.shp").parts) == 1


def test_save_over_keeps_one_backup(tmp_path):
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.gui.server import State
    p, a, utm = _utm_shapefile(tmp_path)
    st = State(None, None)
    lid = st.add_layer(str(p))["id"]
    st.vector_edit({"id": lid, "op": "delete_range", "part": 0, "index": 5, "index2": 10})
    r = st.vector_save({"id": lid, "mode": "over"})
    assert r["ok"] and "copied once" in r["message"]
    for ext in (".shp", ".shx", ".dbf", ".prj"):
        assert (tmp_path / f"coast.original{ext}").exists()
    st.vector_edit({"id": lid, "op": "delete_range", "part": 0, "index": 0, "index2": 3})
    r2 = st.vector_save({"id": lid, "mode": "over"})
    assert r2["ok"] and "copied once" not in r2["message"]
    assert G.load_layer(tmp_path / "coast.original.shp").n_vertices == 50        # the file as first loaded
    assert G.load_layer(tmp_path / "coast.shp").n_vertices < 50


def test_geojson_properties_kept(tmp_path):
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.gui.server import State
    p = tmp_path / "c.geojson"
    p.write_text(json.dumps({"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {"name": "spit"}, "geometry": {"type": "LineString",
                                                                        "coordinates": [[-75 + 0.01 * k, 38] for k in range(20)]}}]}))
    st = State(None, None)
    lid = st.add_layer(str(p))["id"]
    st.vector_edit({"id": lid, "op": "delete_range", "part": 0, "index": 5, "index2": 9})
    r = st.vector_save({"id": lid, "mode": "beside"})
    assert r["files"] == [str(tmp_path / "c_edited.geojson")]
    back = G.load_layer(r["files"][0])
    assert len(back.parts) == 2 and [back.records[k] for k in back.rec_of] == [{"name": "spit"}] * 2


def test_project_keeps_unsaved_edits(tmp_path):
    from oceanmeshstudio.gui.server import State
    p, a, utm = _utm_shapefile(tmp_path)
    st = State(None, None)
    lid = st.add_layer(str(p))["id"]
    st.vector_edit({"id": lid, "op": "delete_range", "part": 0, "index": 20, "index2": 30})
    want = [q.copy() for q in st.layers[lid].parts]
    pj = tmp_path / "work.om2c"
    assert st.save_project({"path": str(pj), "state": {}})["ok"]
    st2 = State(None, None)
    r = st2.load_project({"path": str(pj)})
    assert r["ok"]
    L = next(L for L in st2.layers.values() if L.name.startswith("coast"))
    assert [len(q) for q in L.parts] == [len(q) for q in want] and np.allclose(np.vstack(L.parts), np.vstack(want))
    assert L.info["edited"] and L.info["edited_from"] == str(p) and L.records[0]["NAME"] == "north shore"
    assert "edited, not saved to a file" in L.notes
    s = st2.vector_save({"id": L.info["id"], "mode": "beside"})
    assert s["ok"] and s["files"] == [str(tmp_path / "coast_edited.shp")]


def test_edits_mark_the_steps_that_used_the_layer():
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.crs import CRS
    from oceanmeshstudio.gui.server import State
    from test_nest_shorelines import COARSE, OUTER, lines
    st = State(None, None)
    dom = st._register_layer(lines("domain", OUTER[:-1]), role="domain")["id"]
    sh = st._register_layer(G.LineLayer("coast", "", CRS.geographic(), [q.copy() for q in COARSE.parts], list(COARSE.closed)),
                            role="shoreline")["id"]
    t = np.linspace(0, 1, 60)
    con = st._register_layer(G.LineLayer("levee", "", CRS.geographic(), [np.c_[-75.9 + 0.45 * t, 38.55 + 0.08 * np.sin(4 * t)]], [False]),
                             role="constraint")["id"]
    req = {"nests": [{"name": "n", "outline": dom, "h0": 1500, "shorelines": [sh], "constraints": [con],
                      "size": {"dis": 0.2, "max_el": 4000}}], "constraints": [con]}
    assert st.build_domain(req)["ok"] and st.build_edgefx(req)["ok"]
    assert st.constraints_build({})["ok"] and not any(s["stale"] for s in st._cset_payload()["sets"])
    r = st.vector_edit({"id": sh, "op": "move", "part": 0, "index": 1, "x": 0.0, "y": 0.0})
    assert r["stale"] == ["domain"]
    r = st.vector_edit({"id": con, "op": "delete_range", "part": 0, "index": 10, "index2": 20})
    assert r["stale"] == ["constraints"] and all(s["stale"] for s in st._cset_payload()["sets"])
    # removing a layer with unsaved edits says so
    assert "it has edits not saved to a file" in st.remove_layer(sh, dry_run=True, nests=req["nests"])["uses"]
