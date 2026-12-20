import numpy as np
import pytest

from oceanmeshstudio.fort15 import make_f15, write_fort15
from oceanmeshstudio.mesh import Mesh


def _mesh(xy, geographic):
    return Mesh(np.asarray(xy, float), np.array([[0, 1, 2]]), geographic=geographic)


def test_auxiliary_lonlat_does_not_change_projected_mesh_ics(tmp_path):
    xy = np.array([[400000, 4100000], [401000, 4100000], [400000, 4101000]])
    mesh = _mesh(xy, geographic=False)
    ll = np.array([[-75.0, 37.0], [-74.9, 37.0], [-75.0, 37.1]])

    f15 = make_f15(mesh, "2026-01-01", "2026-01-02", 1, lonlat=ll)

    assert f15.ics == 1
    assert f15.ncor == 0
    assert f15.slam == tuple(np.mean(xy, axis=0))
    path = write_fort15(tmp_path / "fort.15", f15)
    ics = next(line for line in path.read_text().splitlines() if "! ICS" in line)
    assert ics.lstrip().startswith("1")


@pytest.mark.parametrize("forcing", [{"constituents": ["M2"]}, {"tidal_database": "tides.nc"}])
def test_projected_mesh_rejects_tidal_forcing_even_with_auxiliary_lonlat(forcing):
    mesh = _mesh([[400000, 4100000], [401000, 4100000], [400000, 4101000]], geographic=False)
    ll = np.array([[-75.0, 37.0], [-74.9, 37.0], [-75.0, 37.1]])

    with pytest.raises(ValueError, match="tidal forcing requires a geographic mesh"):
        make_f15(mesh, "2026-01-01", "2026-01-02", 1, lonlat=ll, **forcing)


def test_geographic_mesh_uses_geographic_ics():
    mesh = _mesh([[-75.0, 37.0], [-74.9, 37.0], [-75.0, 37.1]], geographic=True)

    f15 = make_f15(mesh, "2026-01-01", "2026-01-02", 1)

    assert f15.ics == 2
    assert f15.ncor == 1
