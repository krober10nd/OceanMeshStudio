"""Large elevation models: numpy LZW, overview levels (in the file and in .ovr), parallel block decoding, the fast
copy, progress reporting and stopping (change rework-inputs-layers-and-constraints, part A).

Author: Keith Roberts.
"""
import os
import time

import numpy as np
import pytest

from oceanmeshstudio import cancel, progress, tiff


@pytest.fixture(autouse=True)
def _no_pending_stop():
    cancel.clear()
    yield
    cancel.clear()


def _dem(n=300, m=420, seed=1):
    rng = np.random.default_rng(seed)
    x = np.cumsum(np.cumsum(rng.normal(size=(n, m)), axis=0), axis=1) / 50
    return (np.round(x * 100) / 100).astype(np.float32)


@pytest.mark.parametrize("kind", ["floats", "random", "runs", "small"])
def test_numpy_lzw_matches_the_reference_decoder(kind):
    rng = np.random.default_rng(0)
    raw = {"floats": _dem(128, 128).tobytes(), "random": bytes(rng.integers(0, 256, 70000, dtype=np.uint8)),
           "runs": bytes(50000) + b"ab" * 3000, "small": b"abcabcabcabd"}[kind]
    enc = tiff.lzw_encode(raw)
    assert tiff.lzw_decode_np(enc) == raw
    assert tiff.lzw_decode_py(enc) == raw
    assert tiff.lzw_decode(enc, len(raw)) == raw


def test_numpy_lzw_is_faster_on_float_data():
    raw = _dem(256, 256).tobytes()
    enc = tiff.lzw_encode(raw)

    def best(read):  # of five: one pause of a busy computer must not decide
        times = []
        for _ in range(5):
            t = time.perf_counter(); read(enc); times.append(time.perf_counter() - t)
        return min(times)

    assert best(tiff.lzw_decode_np) < best(tiff.lzw_decode_py) / 2


@pytest.mark.parametrize("ovr", [False, True])
def test_overview_levels_are_found_and_used(tmp_path, ovr):
    a = _dem()
    p = tmp_path / "dem.tif"
    lv = tiff.write_with_overviews(p, a, -75, 40, 0.001, 0.001, epsg=4326, geographic=True, levels=(2, 4, 8),
                                   ovr=ovr, tile=64)
    info = tiff.read_info(p)
    assert [(L.width, L.height) for L in info.levels] == [(210, 150), (105, 75), (53, 38)]
    assert info.source == (".ovr file" if ovr else "in the file")
    assert np.array_equal(tiff.read_window(info, overviews=False), a)
    assert tiff.pick_level(info, 8).width == 53 and tiff.pick_level(info, 5).width == 105
    assert tiff.pick_level(info, 1.5) is None
    s8 = tiff.read_window(info, step=8)
    H, W = a.shape
    rows, cols = np.arange(0, H, 8), np.arange(0, W, 8)
    L8 = lv[2]
    ri = np.minimum(((rows + 0.5) * L8.shape[0] / H).astype(int), L8.shape[0] - 1)
    ci = np.minimum(((cols + 0.5) * L8.shape[1] / W).astype(int), L8.shape[1] - 1)
    assert np.array_equal(s8, L8[np.ix_(ri, ci)])
    # the level holds block means: close to the full grid's decimation for a smooth field
    assert np.nanmax(np.abs(s8 - a[::8, ::8])) < 0.15 * float(a.max() - a.min())
    # a window with a step keeps its shape
    assert tiff.read_window(info, 10, 290, 20, 400, step=5).shape == (len(range(10, 290, 5)), len(range(20, 400, 5)))


def test_parallel_read_equals_serial(tmp_path, monkeypatch):
    a = _dem(384, 384, seed=4)
    p = tmp_path / "t.tif"
    tiff.write_tiff(p, a, 0, 0, 1, 1, compression="lzw", tile=32)          # 144 blocks
    info = tiff.read_info(p)
    rows, cols = np.arange(0, 384, 3), np.arange(5, 380)
    serial = tiff._read_index(info, rows, cols, nworkers=1)
    monkeypatch.setitem(tiff.PARALLEL_MIN_BYTES, 5, 0)
    monkeypatch.setattr(tiff, "PARALLEL_MIN_BLOCKS", 4)
    par = tiff._read_index(info, rows, cols, nworkers=2)
    assert np.array_equal(serial, par) and np.array_equal(serial, a[np.ix_(rows, cols)])


def test_stop_while_reading(tmp_path):
    a = _dem(256, 256)
    p = tmp_path / "t.tif"
    tiff.write_tiff(p, a, 0, 0, 1, 1, compression="deflate", tile=16)
    info = tiff.read_info(p)
    cancel.request()
    try:
        with pytest.raises(cancel.Cancelled):
            tiff.read_window(info, overviews=False)
    finally:
        cancel.clear()


def test_progress_snapshot_stage_detail_and_estimate(monkeypatch):
    tok = progress.start("x")
    progress.stage("Building", 10)
    progress.advance(3)
    s = progress.snapshot()
    assert s["active"] and s["stage"] == "Building" and abs(s["fraction"] - 0.3) < 1e-9 and s["eta_s"] is None
    monkeypatch.setattr(progress, "ETA_AFTER_S", 0.0)
    progress.detail("Reading blocks", 4)
    progress.detail_advance(1)
    s = progress.snapshot()
    assert s["stage"] == "Building" and s["detail"] == "Reading blocks" and abs(s["detail_fraction"] - 0.25) < 1e-9
    assert s["eta_s"] is not None and s["eta_s"] >= 0
    progress.finish(tok - 1)                           # a stale token does not end the record
    assert progress.snapshot()["active"]
    progress.finish(tok)
    assert not progress.snapshot()["active"]
    tok = progress.start("y")
    progress.detail("Reading only", 2)                 # with no stage, the detail is the stage
    assert progress.snapshot()["stage"] == "Reading only"
    progress.finish(tok)
    assert progress.clock(3725) == "1:02:05" and progress.clock(7) == "0:07"


def test_large_read_reports_progress(tmp_path, monkeypatch):
    a = _dem(256, 256)
    p = tmp_path / "t.tif"
    tiff.write_tiff(p, a, 0, 0, 1, 1, compression="deflate", tile=16)      # 256 blocks
    info = tiff.read_info(p)
    seen = []
    monkeypatch.setattr(progress, "detail", lambda text, total=None: seen.append((text, total)))
    tiff.read_window(info, overviews=False, label="Reading t.tif")
    assert seen and seen[0][1] == 256 and seen[0][0].startswith("Reading t.tif: 256 blocks")


def test_fast_copy_values_levels_and_reuse(tmp_path, monkeypatch):
    from oceanmeshstudio import geodata as G
    monkeypatch.setenv("OCEANMESHSTUDIO_CACHE", str(tmp_path / "cache"))
    a = _dem(700, 900, seed=7)
    a[:30, :40] = -9999.0
    p = tmp_path / "dem.tif"
    tiff.write_tiff(p, a, -75, 40, 0.001, 0.001, epsg=4326, geographic=True, compression="lzw", tile=128, nodata=-9999)
    L = G.load_layer(p)
    assert L._tiff is not None and L._fast is None
    monkeypatch.setattr(G, "FAST_COPY_OFFER_BYTES", 0)
    assert "LZW" in G.fast_copy_offer(L)
    need, free = G.fast_copy_estimate(L)
    assert need > 0
    before = L.read()
    dest = G.fast_copy(L, band_rows=256)
    assert os.path.exists(dest) and L._fast == str(dest)
    after = L.read()
    assert np.array_equal(np.isnan(before), np.isnan(after)) and np.array_equal(np.nan_to_num(before), np.nan_to_num(after))
    assert np.isnan(after[:30, :40]).all()
    ci = tiff.read_info(dest)
    assert ci.compression == 8 and ci.predictor == 3 and ci.tiled and ci.block_w == 256
    assert [L2.width for L2 in ci.levels][:3] == [450, 225, 113]
    assert tiff.georef(ci)[0] == tiff.georef(L._tiff)[0]
    assert G.fast_copy_offer(L) == ""
    again = G.load_layer(p)                              # added again: the copy is found and used
    assert again._fast == str(dest) and any("fast copy" in n for n in again.notes)
    arr, step = again.preview(max_px=100)                # preview from the copy's overview levels
    assert arr.shape == (len(range(0, 700, step)), len(range(0, 900, step)))


def test_fast_copy_is_faster_than_the_original(tmp_path, monkeypatch):
    from oceanmeshstudio import geodata as G
    monkeypatch.setenv("OCEANMESHSTUDIO_CACHE", str(tmp_path / "cache"))
    monkeypatch.setenv("OCEANMESHSTUDIO_WORKERS", "1")
    a = _dem(1024, 1024, seed=2)
    p = tmp_path / "dem.tif"
    tiff.write_tiff(p, a, -75, 40, 0.001, 0.001, epsg=4326, geographic=True, compression="lzw", tile=256)
    L = G.load_layer(p)
    t = time.perf_counter(); tiff.read_window(L._tiff, overviews=False); t_lzw = time.perf_counter() - t
    G.fast_copy(L)
    ci = tiff.read_info(L._fast)
    t = time.perf_counter(); b = tiff.read_window(ci, overviews=False); t_fast = time.perf_counter() - t
    assert np.array_equal(b, a)
    assert t_fast < t_lzw / 2                            # about 3.7 times on the test machine


def test_state_adds_a_raster_with_overviews_and_makes_a_fast_copy(tmp_path, monkeypatch):
    from oceanmeshstudio import geodata as G
    from oceanmeshstudio.gui.server import State
    monkeypatch.setenv("OCEANMESHSTUDIO_CACHE", str(tmp_path / "cache"))
    monkeypatch.setattr(G, "FAST_COPY_OFFER_BYTES", 0)
    a = _dem()
    p = tmp_path / "dem.tif"
    tiff.write_with_overviews(p, a, -75, 40, 0.001, 0.001, epsg=4326, geographic=True, levels=(2, 4), ovr=True, tile=64)
    st = State(None, None)
    info = st.add_layer(str(p))
    assert info["ok"] and any("overviews (.ovr file)" in n for n in info["notes"])
    assert info["fast_copy_possible"] and not info["fast_copy"] and info["fast_copy_offer"] and info["fast_copy_need"] > 0
    r = st.fast_copy_layer({"id": info["id"]})
    assert r["ok"] and r["layer"]["fast_copy"] and not r["layer"]["fast_copy_possible"]
    assert "Fast copy of dem made" in r["message"]
    assert st.fast_copy_layer({"id": info["id"]})["message"].endswith("already reads from its fast copy.")


def test_state_add_stopped_adds_nothing(tmp_path):
    from oceanmeshstudio.gui.server import State
    a = _dem(256, 256)
    p = tmp_path / "t.tif"
    tiff.write_tiff(p, a, -75, 40, 0.001, 0.001, epsg=4326, geographic=True, compression="deflate", tile=16)
    st = State(None, None)
    n0 = len(st.layers)
    cancel.request()
    try:
        with pytest.raises(cancel.Cancelled):
            st.add_layer(str(p))
    finally:
        cancel.clear()
    assert len(st.layers) == n0
