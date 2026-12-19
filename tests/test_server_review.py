import json

import numpy as np


def _raster_state(with_attribute):
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio import nodal as N
    from oceanmeshstudio.gui.server import State
    from oceanmeshstudio.mesh import Mesh

    mesh = Mesh(
        np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float),
        np.array([[0, 1, 2], [0, 2, 3]], int),
        geographic=True,
    )
    if with_attribute:
        N.set_values(mesh, "mannings_n_at_sea_floor", [1, 2, 3, 4])
    values = np.array([[10, 20], [np.nan, np.nan]], np.float32)
    raster = G.RasterLayer(
        "sample", "", G.CRS.geographic(), 2, 2, 0, 1, 1, -1,
        lambda r0, r1, c0, c1, step: values[r0:r1:step, c0:c1:step],
    )
    state = State(mesh, None)
    state.layers[1] = raster
    return state


def test_f13_raster_updates_finite_samples_and_preserves_existing_values():
    from oceanmeshstudio import nodal as N

    state = _raster_state(with_attribute=True)
    result = state.f13_set({
        "name": "mannings_n_at_sea_floor",
        "mode": "raster",
        "layer": 1,
    })

    assert result["ok"]
    assert "2 nodes from sample" in result["message"]
    assert np.array_equal(
        N.get(state.mesh, "mannings_n_at_sea_floor").ravel(),
        [1, 2, 20, 10],
    )


def test_f13_raster_keeps_defaults_for_nonfinite_samples():
    from oceanmeshstudio import nodal as N

    state = _raster_state(with_attribute=False)
    result = state.f13_set({
        "name": "mannings_n_at_sea_floor",
        "mode": "raster",
        "layer": 1,
    })

    assert result["ok"]
    assert "2 nodes from sample" in result["message"]
    assert np.array_equal(
        N.get(state.mesh, "mannings_n_at_sea_floor").ravel(),
        [0.02, 0.02, 20, 10],
    )


def test_fixed_vector_copy_is_embedded_in_project(tmp_path):
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.gui.server import State

    source = tmp_path / "source.geojson"
    original_parts = [[[0, 0], [1, 1], [2, 0]]]
    source.write_text(json.dumps({
        "type": "FeatureCollection",
        "features": [{
            "type": "Feature",
            "properties": {},
            "geometry": {"type": "LineString", "coordinates": original_parts[0]},
        }],
    }))

    state = State(None, None)
    source_info = state._register_layer(G.load_layer(source))
    fixed_info = state.vector_fix({"id": source_info["id"], "kinds": []})
    assert fixed_info["ok"]
    fixed_layer = state.layers[fixed_info["id"]]
    assert fixed_layer.path == ""

    project = tmp_path / "project.om2c"
    assert state.save_project({"path": str(project)})["ok"]
    doc = json.loads(project.read_text())
    fixed_entry = next(layer for layer in doc["layers"] if layer["id"] == fixed_info["id"])
    assert "parts" in fixed_entry
    assert "path" not in fixed_entry
    assert "path_rel" not in fixed_entry

    source.unlink()
    reopened = State(None, None)
    result = reopened.load_project({"path": str(project)})

    assert result["ok"]
    assert len(result["layers"]) == 1
    loaded = reopened.layers[result["layers"][0]["info"]["id"]]
    assert loaded.name == fixed_layer.name
    assert np.array_equal(loaded.parts[0], fixed_layer.parts[0])
