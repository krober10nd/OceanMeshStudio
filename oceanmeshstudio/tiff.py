"""Minimal GeoTIFF reader (and a small writer) with no dependency beyond numpy and the standard library.

Reads classic TIFF and BigTIFF, strips or tiles, one or more samples (the first is used), 8 to 64 bit integer
and 32/64 bit float data, compression none, Deflate (zlib), LZW, PackBits and LZMA, with horizontal (2) and
floating-point (3) predictors.  Windows can be read at a reduced resolution (every step-th row and column) one
strip or tile at a time, so large elevation models are previewed without loading them whole.  Georeferencing:
ModelPixelScale + ModelTiepoint or ModelTransformation (no rotation), GeoKeys, and the GDAL no-data tag.

Large files:
  * reduced-resolution levels (overviews) stored in the file or in a GDAL/ArcGIS `<file>.ovr` beside it are used
    for any read with a step, from the coarsest level whose factor does not exceed the step;
  * LZW is decoded with numpy (about ten times the speed of a plain Python loop), or by imagecodecs (C) when that
    optional package is installed;
  * reads that touch many blocks are decoded in parallel worker processes (OCEANMESHSTUDIO_WORKERS sets how many;
    1 turns this off);
  * write_tiled() streams a tiled, Deflate-compressed BigTIFF with overviews (the fast copy, geodata.fast_copy).

If rasterio is installed, geodata uses it instead for formats this reader does not cover (JPEG, ZSTD, ...).

Author: Keith Roberts.
"""
from __future__ import annotations

import atexit
import lzma
import os
import struct
import zlib
from dataclasses import dataclass, field

import numpy as np

from . import cancel, progress

try:                                     # optional: C decoders for LZW (detected at run time)
    import imagecodecs as _imagecodecs
except Exception:                        # pragma: no cover - depends on the machine
    _imagecodecs = None

TYPES = {1: ("B", 1), 2: ("s", 1), 3: ("H", 2), 4: ("I", 4), 5: ("II", 8), 6: ("b", 1), 7: ("B", 1), 8: ("h", 2),
         9: ("i", 4), 10: ("ii", 8), 11: ("f", 4), 12: ("d", 8), 16: ("Q", 8), 17: ("q", 8), 18: ("Q", 8)}
COMPRESSION = {1: "none", 5: "LZW", 7: "JPEG", 8: "Deflate", 32946: "Deflate", 32773: "PackBits", 34925: "LZMA",
               50000: "ZSTD", 34887: "LERC"}


@dataclass
class TiffInfo:
    path: str
    endian: str
    big: bool
    width: int
    height: int
    bits: int
    sample_format: int
    samples: int
    planar: int
    compression: int
    predictor: int
    tiled: bool
    block_w: int
    block_h: int
    offsets: np.ndarray
    counts: np.ndarray
    tags: dict = field(default_factory=dict)
    ifd: int = 0                          # file offset of this image's directory
    levels: list = field(default_factory=list)   # reduced-resolution images (TiffInfo), finest first
    source: str = ""                      # where the levels come from: "", "in the file", ".ovr file", "both"

    @property
    def dtype(self):
        kind = {1: "u", 2: "i", 3: "f"}.get(self.sample_format, "u")
        return np.dtype(f"{self.endian}{kind}{self.bits // 8}")


def _read_ifd(fh, endian, big, offset):
    fh.seek(offset)
    n = struct.unpack(endian + ("Q" if big else "H"), fh.read(8 if big else 2))[0]
    entry = 20 if big else 12
    raw = fh.read(n * entry)
    tags = {}
    for i in range(n):
        e = raw[i * entry:(i + 1) * entry]
        if big:
            tag, typ, count = struct.unpack(endian + "HHQ", e[:12])
            vbytes = e[12:20]
        else:
            tag, typ, count = struct.unpack(endian + "HHI", e[:8])
            vbytes = e[8:12]
        if typ not in TYPES:
            continue
        fmt, size = TYPES[typ]
        total = size * count
        if total > len(vbytes):
            off = struct.unpack(endian + ("Q" if big else "I"), vbytes)[0]
            pos = fh.tell()
            fh.seek(off)
            data = fh.read(total)
            fh.seek(pos)
        else:
            data = vbytes[:total]
        if typ == 2:
            tags[tag] = data.rstrip(b"\x00").decode("latin-1")
        elif typ in (5, 10):
            v = np.frombuffer(data, dtype=endian + ("u4" if typ == 5 else "i4")).reshape(-1, 2)
            tags[tag] = v[:, 0] / np.where(v[:, 1] == 0, 1, v[:, 1])
        else:
            dt = {"B": "u1", "b": "i1", "H": "u2", "h": "i2", "I": "u4", "i": "i4", "f": "f4", "d": "f8", "Q": "u8", "q": "i8"}[fmt]
            tags[tag] = np.frombuffer(data, dtype=endian + dt).copy()
    fh.seek(offset + (8 if big else 2) + n * entry)
    nxt_raw = fh.read(8 if big else 4)
    nxt = struct.unpack(endian + ("Q" if big else "I"), nxt_raw)[0] if len(nxt_raw) == (8 if big else 4) else 0
    return tags, nxt


def _header(fh, path):
    head = fh.read(16)
    endian = {b"II": "<", b"MM": ">"}.get(head[:2])
    if endian is None:
        raise ValueError(f"{path} is not a TIFF file")
    version = struct.unpack(endian + "H", head[2:4])[0]
    big = version == 43
    if version not in (42, 43):
        raise ValueError(f"{path}: unknown TIFF version {version}")
    first = struct.unpack(endian + "Q", head[8:16])[0] if big else struct.unpack(endian + "I", head[4:8])[0]
    return endian, big, first


def _chain(path, max_ifds=64):
    """(endian, big, [(offset, tags), ...]) for every image directory in the file."""
    out = []
    with open(path, "rb") as fh:
        endian, big, off = _header(fh, path)
        seen = set()
        while off and off not in seen and len(out) < max_ifds:
            seen.add(off)
            tags, nxt = _read_ifd(fh, endian, big, off)
            out.append((off, tags))
            off = nxt
    return endian, big, out


def read_info(path, ifd=None, levels=True) -> TiffInfo:
    """The image at directory offset `ifd` (the first by default).  With levels, also its reduced-resolution
    images: those stored after it in the file (NewSubfileType bit 0) and those in `<path>.ovr`."""
    if ifd is not None:
        with open(path, "rb") as fh:
            endian, big, _ = _header(fh, path)
            tags, _ = _read_ifd(fh, endian, big, int(ifd))
        return _info_from(path, endian, big, tags, int(ifd))
    endian, big, chain = _chain(path)
    off0, tags0 = chain[0]
    info = _info_from(path, endian, big, tags0, off0)
    if not levels:
        return info
    found = []
    for off, tg in chain[1:]:
        sub = int(np.asarray(tg.get(254, [0])).ravel()[0]) if 254 in tg else 0
        if sub & 1 and not sub & 4:
            found.append(("in the file", _info_from(path, endian, big, tg, off)))
    ovr = str(path) + ".ovr"
    if os.path.exists(ovr):
        try:
            e2, b2, ch2 = _chain(ovr)
            for off, tg in ch2:
                sub = int(np.asarray(tg.get(254, [0])).ravel()[0]) if 254 in tg else 0
                if not sub & 4:
                    found.append((".ovr file", _info_from(ovr, e2, b2, tg, off)))
        except (OSError, ValueError, KeyError, struct.error):
            pass
    keep = []
    for where, L in found:
        if L.width < info.width and L.height < info.height and L.bits == info.bits \
                and L.sample_format == info.sample_format:
            keep.append((where, L))
    keep.sort(key=lambda wl: -wl[1].width)
    info.levels = [L for _, L in keep]
    wheres = sorted({w for w, _ in keep})
    info.source = "" if not wheres else (wheres[0] if len(wheres) == 1 else "both")
    return info


def level_factors(info: TiffInfo):
    """Decimation factor of each level (full width / level width)."""
    return [info.width / L.width for L in info.levels]


def _info_from(path, endian, big, tags, ifd) -> TiffInfo:
    def one(t, default=None):
        v = tags.get(t)
        if v is None:
            return default
        return v if isinstance(v, str) else (v[0] if len(v) else default)
    width, height = int(one(256)), int(one(257))
    bits = int(one(258, 8))
    tiled = 322 in tags
    if tiled:
        bw, bh = int(one(322)), int(one(323))
        offsets, counts = tags[324], tags[325]
    else:
        bw, bh = width, int(one(278, height))
        offsets, counts = tags[273], tags[279]
    return TiffInfo(str(path), endian, big, width, height, bits, int(one(339, 1)), int(one(277, 1)), int(one(284, 1)),
                    int(one(259, 1)), int(one(317, 1)), tiled, bw, min(bh, height) if not tiled else bh,
                    np.asarray(offsets, np.int64), np.asarray(counts, np.int64), tags, int(ifd))


# ----------------------------------------------------------------------------- decompression
_J = np.arange(4096)
_LZW_W = (9 + (_J > 253) + (_J > 765) + (_J > 1789)).astype(np.int64)   # code width by index since a clear
_LZW_START = np.concatenate([[0], np.cumsum(_LZW_W)])                     # bit offset of each code


def _lzw_segment(c):
    """Bytes of one run of codes between clears.  Code j adds table entry 258 + j - 1, which is the output of
    code j - 1 plus one byte; so every entry is a slice of the output already written: entry c starts where the
    output of code c - 258 starts and is one byte longer.  Lengths come from list ranking (pointer doubling) on
    'parent = c - 258', and each output byte is resolved to the literal it copies by doubling as well."""
    K = len(c)
    par = c - 258
    par[c < 258] = -1
    if K and (par >= np.arange(K)).any():          # a code naming itself or a later entry: corrupt data (would loop)
        raise ValueError("corrupt LZW data: a code refers to a table entry not made yet")
    acc = (par >= 0).astype(np.int64)
    jump = par.copy()
    m = np.flatnonzero(jump >= 0)
    while len(m):
        jm = jump[m]
        acc[m] += acc[jm]
        jump[m] = jump[jm]
        m = m[jump[m] >= 0]
    L = acc + 1
    pos = np.cumsum(L) - L
    n = int(pos[-1] + L[-1])
    code_of = np.repeat(np.arange(K), L)
    lit_byte = c[code_of] < 256
    src = np.arange(n)
    nl = np.flatnonzero(~lit_byte)
    co = code_of[nl]
    src[nl] = pos[par[co]] + (nl - pos[co])
    m = nl
    while len(m):
        src[m] = src[src[m]]
        m = m[~lit_byte[src[m]]]
    return c[code_of[src]].astype(np.uint8)


def lzw_decode_np(data: bytes) -> bytes:
    """TIFF LZW decoded with numpy: codes are read in bulk (their widths follow from their index since the last
    clear), then each run between clears is expanded by _lzw_segment."""
    d = np.frombuffer(bytes(data) + b"\x00\x00\x00\x00", np.uint8).astype(np.int64)
    nbits_total = (len(d) - 4) * 8
    outs = []
    P = 0
    while P + 9 <= nbits_total:
        kmax = min(int(np.searchsorted(_LZW_START, nbits_total - P, side="right")) - 1, 4096)
        if kmax <= 0:
            break
        p = P + _LZW_START[:kmax]
        w = _LZW_W[:kmax]
        b = p >> 3
        codes = (((d[b] << 16) | (d[b + 1] << 8) | d[b + 2]) >> (24 - w - (p & 7))) & ((1 << w) - 1)
        stop = np.flatnonzero((codes == 256) | (codes == 257))
        e = int(stop[0]) if len(stop) else kmax
        if e:
            seg = codes[:e].copy()
            if seg[0] >= 256:                                    # a stream must start with a literal
                raise ValueError("corrupt LZW data")
            outs.append(_lzw_segment(seg))
        if not len(stop) or codes[e] == 257:
            break
        P += int(_LZW_START[e + 1])
    return np.concatenate(outs).tobytes() if outs else b""


def lzw_decode(data: bytes, expected=None) -> bytes:
    """TIFF LZW: imagecodecs when installed, else numpy; the plain Python loop for tiny blocks and for very
    compressible ones (long runs of one value), where it is the faster of the two."""
    if _imagecodecs is not None:
        try:
            return bytes(_imagecodecs.lzw_decode(bytes(data)))
        except Exception:                                    # pragma: no cover
            pass
    if len(data) < 512 or (expected and expected > 20 * len(data)):
        return lzw_decode_py(data)
    return lzw_decode_np(data)


def lzw_decoder_name():
    return "imagecodecs (C)" if _imagecodecs is not None else "built-in (numpy)"


def lzw_decode_py(data: bytes) -> bytes:
    """TIFF LZW (most significant bit first, early change), one code at a time."""
    data = bytes(data) + b"\x00\x00\x00\x00"
    nbits_total = (len(data) - 4) * 8
    out = bytearray()
    table = [bytes([i]) for i in range(256)] + [b"", b""]
    pos, nbits, prev = 0, 9, None
    append = out.extend
    while pos + nbits <= nbits_total:
        byte = pos >> 3
        chunk = (data[byte] << 16) | (data[byte + 1] << 8) | data[byte + 2]
        code = (chunk >> (24 - nbits - (pos & 7))) & ((1 << nbits) - 1)
        pos += nbits
        if code == 256:
            table = table[:258]
            nbits, prev = 9, None
            continue
        if code == 257:
            break
        if prev is None:
            entry = table[code]
            append(entry)
            prev = entry
            continue
        if code < len(table):
            entry = table[code]
            table.append(prev + entry[:1])
        else:
            entry = prev + prev[:1]
            table.append(entry)
        append(entry)
        prev = entry
        n = len(table)
        if n >= 511 and nbits == 9 or n >= 1023 and nbits == 10 or n >= 2047 and nbits == 11:
            nbits += 1
    return bytes(out)


def lzw_encode(data: bytes) -> bytes:
    """TIFF LZW encoder (used to test the decoder and by write_tiff)."""
    out_codes, nbits_list = [], []
    table = {bytes([i]): i for i in range(256)}
    nbits, nxt = 9, 258
    out_codes.append(256); nbits_list.append(9)
    w = b""
    for c in data:
        wc = w + bytes([c])
        if wc in table:
            w = wc
            continue
        out_codes.append(table[w]); nbits_list.append(nbits)
        table[wc] = nxt
        nxt += 1                                   # libtiff: widen when the next free code passes 2^nbits - 1
        if nxt == 4094:
            out_codes.append(256); nbits_list.append(nbits)
            table = {bytes([i]): i for i in range(256)}
            nbits, nxt = 9, 258
        elif nxt > (1 << nbits) - 1:
            nbits += 1
        w = bytes([c])
    if w:
        out_codes.append(table[w]); nbits_list.append(nbits)
        nxt += 1
        if nxt > (1 << nbits) - 1 and nbits < 12:
            nbits += 1
    out_codes.append(257); nbits_list.append(nbits)
    acc, nacc, out = 0, 0, bytearray()
    for code, nb in zip(out_codes, nbits_list):
        acc = (acc << nb) | code
        nacc += nb
        while nacc >= 8:
            nacc -= 8
            out.append((acc >> nacc) & 0xFF)
    if nacc:
        out.append((acc << (8 - nacc)) & 0xFF)
    return bytes(out)


def packbits_decode(data: bytes) -> bytes:
    out, i, n = bytearray(), 0, len(data)
    while i < n:
        h = data[i]; i += 1
        if h < 128:
            out += data[i:i + h + 1]; i += h + 1
        elif h > 128:
            out += bytes([data[i]]) * (257 - h); i += 1
    return bytes(out)


def _decode_block(info: TiffInfo, raw: bytes, rows: int, cols: int):
    c = info.compression
    if c == 1:
        buf = raw
    elif c in (8, 32946):
        buf = zlib.decompress(raw)
    elif c == 5:
        buf = lzw_decode(raw, rows * cols * (info.bits // 8) * (info.samples if info.planar == 1 else 1))
    elif c == 32773:
        buf = packbits_decode(raw)
    elif c == 34925:
        buf = lzma.decompress(raw)
    else:
        raise ValueError(f"TIFF compression {COMPRESSION.get(c, c)} is not supported by the built-in reader; "
                         "install rasterio, or re-save the file with Deflate or LZW compression")
    spp = info.samples if info.planar == 1 else 1
    itemsize = info.bits // 8
    need = rows * cols * spp * itemsize
    if info.predictor == 3:
        b = np.frombuffer(buf[:need], np.uint8).reshape(rows, cols * spp * itemsize)
        b = np.cumsum(b, axis=1, dtype=np.uint8)                       # undo the byte-wise differencing
        b = b.reshape(rows, itemsize, cols * spp).transpose(0, 2, 1)   # byte planes, most significant first
        if info.endian == "<":
            b = b[:, :, ::-1]
        a = np.ascontiguousarray(b).view(np.dtype(f"<f{itemsize}") if info.endian == "<" else np.dtype(f">f{itemsize}"))
        a = a.reshape(rows, cols, spp)
    else:
        a = np.frombuffer(buf[:need], info.dtype).reshape(rows, cols, spp)
        if info.predictor == 2:
            a = np.cumsum(a, axis=1, dtype=a.dtype)
    return a[:, :, 0]


PARALLEL_MIN_BLOCKS = 24                     # reads touching fewer blocks stay in the calling thread
PARALLEL_MIN_BYTES = {5: 4 << 20, 32773: 4 << 20, 34925: 8 << 20}   # compressed bytes, by compression (LZW...)
PARALLEL_MIN_BYTES_OTHER = 64 << 20          # Deflate and uncompressed are fast already
PROGRESS_MIN_BLOCKS = 64                     # reads this large report their own progress stage
_pool, _pool_n = None, 0


def workers():
    """Worker processes for block decoding: OCEANMESHSTUDIO_WORKERS, else as many as the cores set (at most 16)."""
    env = os.environ.get("OCEANMESHSTUDIO_WORKERS", "").strip()
    if env:
        try:
            return max(1, int(env))
        except ValueError:
            pass
    from .parallel import cores
    return max(1, min(16, cores()))


def _get_pool(n):
    global _pool, _pool_n
    if _pool is None or _pool_n != n:
        if _pool is not None:
            _pool.shutdown(wait=False, cancel_futures=True)
        from concurrent.futures import ProcessPoolExecutor
        _pool, _pool_n = ProcessPoolExecutor(max_workers=n), n
    return _pool


@atexit.register
def _shutdown_pool():                            # pragma: no cover - at exit
    global _pool
    if _pool is not None:
        _pool.shutdown(wait=False, cancel_futures=True)
        _pool = None


_worker_infos = {}


def _decode_jobs(path, ifd, jobs):
    """In a worker process: decode blocks and return only the selected rows and columns of each."""
    key = (path, ifd)
    info = _worker_infos.get(key)
    if info is None:
        info = _worker_infos[key] = read_info(path, ifd=ifd)
    out = []
    with open(path, "rb") as fh:
        for k, nr, nc, rr, cc in jobs:
            fh.seek(int(info.offsets[k]))
            blk = _decode_block(info, fh.read(int(info.counts[k])), nr, nc)
            out.append(blk[np.ix_(rr, cc)])
    return out


def _block_jobs(info, rows, cols):
    """(k, rows, cols of the block, selected rows in the block, selected columns, where they go in the output)."""
    bw, bh = info.block_w, info.block_h
    nbx = (info.width + bw - 1) // bw
    jobs = []
    if len(rows) == 0 or len(cols) == 0:
        return jobs
    rby, cbx = rows // bh, (cols // bw if info.tiled else np.zeros(len(cols), np.int64))
    for by in np.unique(rby):
        r_sel = np.flatnonzero(rby == by)
        nr = bh if info.tiled else min(bh, info.height - by * bh)
        for bx in np.unique(cbx):
            c_sel = np.flatnonzero(cbx == bx)
            k = int(by * nbx + bx) if info.tiled else int(by)
            rr = rows[r_sel] - by * bh
            cc = cols[c_sel] - (bx * bw if info.tiled else 0)
            jobs.append((k, nr, bw, rr, cc, r_sel, c_sel))
    return jobs


def _read_index(info: TiffInfo, rows, cols, dtype=np.float32, label=None, nworkers=None, report=True):
    """Values at the given sorted row and column indices of this image (no levels)."""
    out = np.empty((len(rows), len(cols)), dtype)
    jobs = _block_jobs(info, rows, cols)
    if not jobs:
        return out
    nb = len(jobs)
    cbytes = int(info.counts[[j[0] for j in jobs]].sum())
    big_read = report and nb >= PROGRESS_MIN_BLOCKS
    if big_read:
        progress.detail(f"{label or 'Reading'}: {nb:,} blocks ({cbytes / 1e6:,.0f} MB compressed)", nb)
    nw = workers() if nworkers is None else nworkers
    minbytes = PARALLEL_MIN_BYTES.get(info.compression, PARALLEL_MIN_BYTES_OTHER)
    if nw > 1 and nb >= PARALLEL_MIN_BLOCKS and cbytes >= minbytes:
        pool = _get_pool(nw)
        per = max(1, min(64, nb // (4 * nw) or 1))
        futs = []
        for s in range(0, nb, per):
            part = jobs[s:s + per]
            f = pool.submit(_decode_jobs, info.path, info.ifd, [(k, nr, nc, rr, cc) for k, nr, nc, rr, cc, _, _ in part])
            futs.append((f, part))
        try:
            for f, part in futs:
                while True:
                    cancel.check()
                    try:
                        res = f.result(timeout=0.25)
                        break
                    except TimeoutError:
                        continue
                    except Exception as exc:
                        if type(exc).__name__ == "TimeoutError":
                            continue
                        raise
                for (k, nr, nc, rr, cc, r_sel, c_sel), a in zip(part, res):
                    out[np.ix_(r_sel, c_sel)] = a
                if big_read:
                    progress.detail_advance(len(part))
        except BaseException:
            for f, _ in futs:
                f.cancel()
            raise
        if big_read:
            progress.detail_done()
        return out
    with open(info.path, "rb") as fh:
        for n_done, (k, nr, nc, rr, cc, r_sel, c_sel) in enumerate(jobs):
            if n_done % 8 == 0:
                cancel.check()
            fh.seek(int(info.offsets[k]))
            blk = _decode_block(info, fh.read(int(info.counts[k])), nr, nc)
            out[np.ix_(r_sel, c_sel)] = blk[np.ix_(rr, cc)]
            if big_read:
                progress.detail_advance()
    if big_read:
        progress.detail_done()
    return out


def pick_level(info: TiffInfo, step):
    """The coarsest reduced-resolution image whose factor does not exceed `step` (None: the full image)."""
    best = None
    for L in info.levels:
        f = min(info.width / L.width, info.height / L.height)
        if f <= step * (1 + 1e-9) and f > 1.0 and (best is None or L.width < best.width):
            best = L
    return best


def read_window(info: TiffInfo, row0=0, row1=None, col0=0, col1=None, step=1, dtype=np.float32, overviews=True,
                label=None, nworkers=None, report=True):
    """Rows row0:row1:step and columns col0:col1:step of the first sample.  With a step and overview levels, the
    values come from the coarsest level whose factor does not exceed the step (each output cell takes the level
    cell holding its centre); otherwise one block at a time, in worker processes for large reads."""
    row1 = info.height if row1 is None else min(row1, info.height)
    col1 = info.width if col1 is None else min(col1, info.width)
    rows = np.arange(row0, row1, step)
    cols = np.arange(col0, col1, step)
    L = pick_level(info, step) if (overviews and step > 1 and info.levels) else None
    if L is None:
        return _read_index(info, rows, cols, dtype, label, nworkers, report)
    lr = np.minimum(((rows + 0.5) * L.height / info.height).astype(np.int64), L.height - 1)
    lc = np.minimum(((cols + 0.5) * L.width / info.width).astype(np.int64), L.width - 1)
    ur, ir = np.unique(lr, return_inverse=True)
    uc, ic = np.unique(lc, return_inverse=True)
    f = info.width / L.width
    sub = _read_index(L, ur, uc, dtype, (label or "Reading") + f" ({f:.0f}x overview)", nworkers, report)
    return sub[np.ix_(ir, ic)]


def georef(info: TiffInfo):
    """(x of first pixel centre, y of first pixel centre, dx, dy) and the GeoKeys dict."""
    t = info.tags
    keys, ascii_params = {}, t.get(34737, "") if isinstance(t.get(34737, ""), str) else ""
    if 34735 in t:
        d = t[34735]
        dbl = t.get(34736, np.zeros(0))
        for i in range(int(d[3])):
            kid, loc, cnt, val = (int(v) for v in d[4 + 4 * i:8 + 4 * i])
            if loc == 0:
                keys[kid] = val
            elif loc == 34736:
                keys[kid] = float(dbl[val]) if cnt == 1 else [float(v) for v in dbl[val:val + cnt]]
            elif loc == 34737:
                keys[kid] = ascii_params[val:val + cnt].strip("|")
    point = keys.get(1025, 1) == 2                     # PixelIsPoint
    if 33922 in t and 33550 in t:
        tp, sc = t[33922], t[33550]
        i, j, x, y = tp[0], tp[1], tp[3], tp[4]
        dx, dy = sc[0], -sc[1]
        x0 = x + (-i + (0 if point else 0.5)) * dx
        y0 = y + (-j + (0 if point else 0.5)) * dy
    elif 34264 in t:
        m = t[34264].reshape(4, 4)
        if abs(m[0, 1]) > 1e-12 or abs(m[1, 0]) > 1e-12:
            raise ValueError("rotated GeoTIFFs are not supported")
        dx, dy = m[0, 0], m[1, 1]
        x0 = m[0, 3] + (0 if point else 0.5) * dx
        y0 = m[1, 3] + (0 if point else 0.5) * dy
    else:
        raise ValueError("the TIFF has no georeferencing (no ModelTiepoint/ModelPixelScale or ModelTransformation)")
    nodata = t.get(42113)
    try:
        nodata = float(nodata) if nodata not in (None, "") else None
    except ValueError:
        nodata = None
    return (float(x0), float(y0), float(dx), float(dy)), keys, ascii_params, nodata


# ----------------------------------------------------------------------------- writer (tests, exports)
def write_tiff(path, array, x0, y0, dx, dy, epsg=None, geographic=False, compression="deflate", predictor=1,
               tile=None, nodata=None, bigtiff=False, extra_keys=None):
    """Write a single-band GeoTIFF (float32 or integer).  x0, y0: upper-left corner of the upper-left pixel."""
    a = np.ascontiguousarray(array)
    h, w = a.shape
    endian = "<"
    comp = {"none": 1, "deflate": 8, "lzw": 5}[compression]
    bw, bh = (tile, tile) if tile else (w, min(h, max(1, 65536 // max(1, w * a.itemsize))))
    blocks = []
    nby, nbx = (h + bh - 1) // bh, ((w + bw - 1) // bw if tile else 1)
    for by in range(nby):
        for bx in range(nbx):
            if tile:
                blk = np.zeros((bh, bw), a.dtype)
                sub = a[by * bh:(by + 1) * bh, bx * bw:(bx + 1) * bw]
                blk[:sub.shape[0], :sub.shape[1]] = sub
            else:
                blk = a[by * bh:(by + 1) * bh]
            if predictor == 2:
                blk = np.diff(blk, axis=1, prepend=np.zeros((blk.shape[0], 1), blk.dtype)).astype(blk.dtype)
            elif predictor == 3:
                b = blk.astype("<" + blk.dtype.str[1:]).view(np.uint8).reshape(blk.shape[0], blk.shape[1], blk.itemsize)
                b = b[:, :, ::-1].transpose(0, 2, 1).reshape(blk.shape[0], -1)
                blk = np.diff(b, axis=1, prepend=np.zeros((b.shape[0], 1), np.uint8)).astype(np.uint8)
            raw = blk.tobytes()
            raw = zlib.compress(raw) if comp == 8 else (lzw_encode(raw) if comp == 5 else raw)
            blocks.append(raw)
    fmt = {"f": 3, "i": 2, "u": 1}[a.dtype.kind]
    geokeys = [1, 1, 0, 0]
    entries = [(1024, 0, 1, 2 if geographic else 1), (1025, 0, 1, 1)]
    if epsg:
        entries.append((2048 if geographic else 3072, 0, 1, int(epsg)))
    for k in (extra_keys or []):
        entries.append(k)
    for e in sorted(entries):
        geokeys += list(e)
    geokeys[3] = len(entries)
    tags = {256: (4, [w]), 257: (4, [h]), 258: (3, [a.itemsize * 8]), 259: (3, [comp]), 262: (3, [1]),
            277: (3, [1]), 284: (3, [1]), 317: (3, [predictor]), 339: (3, [fmt]),
            33550: (12, [dx, dy, 0.0]), 33922: (12, [0.0, 0.0, 0.0, x0, y0, 0.0]), 34735: (3, geokeys)}
    if nodata is not None:
        tags[42113] = (2, (str(nodata) + "\x00").encode())
    if tile:
        tags[322], tags[323] = (3, [bw]), (3, [bh])
    else:
        tags[278] = (4, [bh])
    off_tag, cnt_tag = (324, 325) if tile else (273, 279)
    # layout: header, blocks, then IFD with out-of-line values
    with open(path, "wb") as fh:
        if bigtiff:
            fh.write(b"II" + struct.pack("<HHHQ", 43, 8, 0, 0))
        else:
            fh.write(b"II" + struct.pack("<HI", 42, 0))
        offsets, counts = [], []
        for raw in blocks:
            offsets.append(fh.tell()); counts.append(len(raw)); fh.write(raw)
        tags[off_tag] = (16 if bigtiff else 4, offsets)
        tags[cnt_tag] = (16 if bigtiff else 4, counts)
        values = {}
        for k, (typ, vals) in tags.items():
            if typ == 2:
                data = vals
            else:
                code = {3: "H", 4: "I", 12: "d", 16: "Q"}[typ]
                data = struct.pack("<" + code * len(vals), *vals)
            values[k] = (typ, len(vals) if typ != 2 else len(vals), data)
        inline = 8 if bigtiff else 4
        out_of_line = {}
        for k, (typ, cnt, data) in sorted(values.items()):
            if len(data) > inline:
                if fh.tell() % 2:
                    fh.write(b"\x00")
                out_of_line[k] = fh.tell()
                fh.write(data)
        if fh.tell() % 2:
            fh.write(b"\x00")
        ifd = fh.tell()
        fh.write(struct.pack("<Q" if bigtiff else "<H", len(values)))
        for k, (typ, cnt, data) in sorted(values.items()):
            if bigtiff:
                fh.write(struct.pack("<HHQ", k, typ, cnt))
                fh.write(struct.pack("<Q", out_of_line[k]) if k in out_of_line else data.ljust(8, b"\x00"))
            else:
                fh.write(struct.pack("<HHI", k, typ, cnt))
                fh.write(struct.pack("<I", out_of_line[k]) if k in out_of_line else data.ljust(4, b"\x00"))
        fh.write(struct.pack("<Q" if bigtiff else "<I", 0))
        fh.seek(8 if bigtiff else 4)
        fh.write(struct.pack("<Q" if bigtiff else "<I", ifd))


# ----------------------------------------------------------------------------- tiled writer with overviews (fast copy)
GEO_TAGS = (33550, 33922, 34264, 34735, 34736, 34737)


def _shuffle_pred3(blk):
    """Floating-point predictor (3): bytes of each row split into planes, most significant first, differenced."""
    b = blk.astype("<" + blk.dtype.str[1:]).view(np.uint8).reshape(blk.shape[0], blk.shape[1], blk.itemsize)
    b = b[:, :, ::-1].transpose(0, 2, 1).reshape(blk.shape[0], -1)
    return np.diff(b, axis=1, prepend=np.zeros((b.shape[0], 1), np.uint8)).astype(np.uint8)


def _encode_tile(blk, predictor, zlevel):
    raw = (_shuffle_pred3(blk) if predictor == 3 else blk).tobytes()
    return zlib.compress(raw, zlevel)


def _block_mean(a, f, nodata):
    """f x f block means of `a` (rows a multiple of f; columns padded), ignoring no-data; NaN where none is valid."""
    h, w = a.shape
    W = -(-w // f) * f
    v = np.full((h, W), np.nan, np.float32)
    v[:, :w] = a
    bad = ~np.isfinite(v) | (np.abs(v) > 1e30)
    if nodata is not None:
        bad |= np.isclose(v, nodata, rtol=0, atol=abs(nodata) * 1e-6 + 1e-6)
    v = np.where(bad, 0, v).reshape(h // f, f, W // f, f)
    n = (~bad).reshape(h // f, f, W // f, f).sum(axis=(1, 3))
    s = v.sum(axis=(1, 3), dtype=np.float64)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(n > 0, s / np.maximum(n, 1), np.nan).astype(np.float32)


class TiledWriter:
    """Stream a single-band float32 GeoTIFF (BigTIFF) of `tile` x `tile` Deflate tiles with the floating-point
    predictor and internal overviews at `levels`, one band of `tile` rows at a time (write_band), so a grid of
    any size is copied with bounded memory.  geo_tags: the source's georeferencing tags (GEO_TAGS)."""

    def __init__(self, path, width, height, geo_tags, nodata=None, tile=512, levels=(2, 4, 8, 16, 32, 64),
                 zlevel=4, threads=None):
        assert tile % max(levels or (1,)) == 0 and tile % 16 == 0
        self.path, self.W, self.H, self.tile, self.zlevel = str(path), int(width), int(height), int(tile), zlevel
        self.geo_tags, self.nodata = dict(geo_tags), nodata
        self.levels = [f for f in levels if -(-width // f) >= 2 and -(-height // f) >= 2]
        self.fh = open(self.path, "wb")
        self.fh.write(b"II" + struct.pack("<HHHQ", 43, 8, 0, 0))
        # per image: width, height, tile offsets/counts arrays, pending rows buffer, rows written
        self.imgs = []
        for f in [1] + self.levels:
            w, h = -(-self.W // f), -(-self.H // f)
            nb = (-(-w // tile)) * (-(-h // tile))
            self.imgs.append({"f": f, "w": w, "h": h, "off": np.zeros(nb, np.int64), "cnt": np.zeros(nb, np.int64),
                              "buf": [], "nbuf": 0, "done_rows": 0})
        from concurrent.futures import ThreadPoolExecutor
        from .parallel import cores
        self.ex = ThreadPoolExecutor(max_workers=threads or max(1, min(16, cores())))
        self.rows_in = 0

    def _emit(self, img, rows):
        """Encode and write tile row(s) of `rows` (height <= tile) for image `img`."""
        t = self.tile
        w = img["w"]
        nbx = -(-w // t)
        by = img["done_rows"] // t
        h = rows.shape[0]
        blocks = []
        for bx in range(nbx):
            blk = np.zeros((t, t), np.float32)
            sub = rows[:, bx * t:(bx + 1) * t]
            blk[:h, :sub.shape[1]] = sub
            if h < t or sub.shape[1] < t:          # pad edges with no-data
                fill = np.float32(np.nan if self.nodata is None else self.nodata)
                blk[h:, :] = fill
                blk[:, sub.shape[1]:] = fill
            blocks.append(blk)
        encoded = list(self.ex.map(lambda b: _encode_tile(b, 3, self.zlevel), blocks))
        for bx, raw in enumerate(encoded):
            k = by * nbx + bx
            img["off"][k] = self.fh.tell()
            img["cnt"][k] = len(raw)
            self.fh.write(raw)
        img["done_rows"] += h

    def _push(self, img, rows, final=False):
        if rows is not None and len(rows):
            img["buf"].append(rows)
            img["nbuf"] += rows.shape[0]
        t = self.tile
        while img["nbuf"] >= t or (final and img["nbuf"] > 0):
            a = np.vstack(img["buf"])
            take = min(t, a.shape[0])
            self._emit(img, a[:take])
            rest = a[take:]
            img["buf"], img["nbuf"] = ([rest] if len(rest) else []), len(rest)

    def write_band(self, band):
        """The next `tile` rows of the grid (fewer for the last band)."""
        band = np.asarray(band, np.float32)
        assert band.shape[1] == self.W and band.shape[0] <= self.tile
        self._push(self.imgs[0], band)
        for img in self.imgs[1:]:
            f = img["f"]
            h = band.shape[0]
            pad = -h % f
            b = band if not pad else np.vstack([band, np.full((pad, self.W), np.nan, np.float32)])
            self._push(img, _block_mean(b, f, self.nodata))
        self.rows_in += band.shape[0]

    def close(self):
        for img in self.imgs:
            self._push(img, None, final=True)
        self.ex.shutdown()
        fh = self.fh
        prev_next = 8                                # where the first directory's offset is written
        for i, img in enumerate(self.imgs):
            tags = {256: (16, [img["w"]]), 257: (16, [img["h"]]), 258: (3, [32]), 259: (3, [8]), 262: (3, [1]),
                    277: (3, [1]), 284: (3, [1]), 317: (3, [3]), 339: (3, [3]), 322: (3, [self.tile]),
                    323: (3, [self.tile]), 324: (16, img["off"].tolist()), 325: (16, img["cnt"].tolist())}
            if i:
                tags[254] = (4, [1])
            else:
                for k, v in self.geo_tags.items():
                    if isinstance(v, str):
                        tags[k] = (2, (v + "\x00").encode())
                    else:
                        arr = np.asarray(v).ravel()
                        tags[k] = (12, [float(x) for x in arr]) if k in (33550, 33922, 34264, 34736) else (3, [int(x) for x in arr])
                if self.nodata is not None:
                    tags[42113] = (2, (repr(float(self.nodata)) + "\x00").encode())
            ifd, next_field = _write_big_ifd(fh, tags)
            fh.seek(prev_next)
            fh.write(struct.pack("<Q", ifd))
            fh.seek(0, 2)
            prev_next = next_field
        fh.close()


def _write_big_ifd(fh, tags):
    """Append a BigTIFF directory (values out of line as needed); returns (its offset, offset of its next field)."""
    fh.seek(0, 2)
    values = {}
    for k, (typ, vals) in tags.items():
        if typ == 2:
            data, cnt = vals, len(vals)
        else:
            code = {3: "H", 4: "I", 12: "d", 16: "Q"}[typ]
            data, cnt = struct.pack("<" + code * len(vals), *vals), len(vals)
        values[k] = (typ, cnt, data)
    out_of_line = {}
    for k, (typ, cnt, data) in sorted(values.items()):
        if len(data) > 8:
            if fh.tell() % 2:
                fh.write(b"\x00")
            out_of_line[k] = fh.tell()
            fh.write(data)
    if fh.tell() % 2:
        fh.write(b"\x00")
    ifd = fh.tell()
    fh.write(struct.pack("<Q", len(values)))
    for k, (typ, cnt, data) in sorted(values.items()):
        fh.write(struct.pack("<HHQ", k, typ, cnt))
        fh.write(struct.pack("<Q", out_of_line[k]) if k in out_of_line else data.ljust(8, b"\x00"))
    next_field = fh.tell()
    fh.write(struct.pack("<Q", 0))
    return ifd, next_field


def write_with_overviews(path, array, x0, y0, dx, dy, epsg=None, geographic=False, compression="lzw", tile=128,
                         levels=(2, 4, 8), ovr=False, nodata=None):
    """Test helper and small exports: a GeoTIFF with overview levels stored in the file, or (ovr=True) in a
    separate `<path>.ovr` as GDAL and ArcGIS write them.  Overviews are block means (no-data ignored)."""
    write_tiff(path, array, x0, y0, dx, dy, epsg=epsg, geographic=geographic, compression=compression, tile=tile,
               nodata=nodata)
    a = np.asarray(array, np.float32)
    lv = []
    for f in levels:
        pad = -a.shape[0] % f
        b = a if not pad else np.vstack([a, np.full((pad, a.shape[1]), np.nan, np.float32)])
        lv.append(_block_mean(b, f, nodata))
    target = str(path) + ".ovr" if ovr else str(path)
    if ovr:
        write_tiff(target, lv[0], x0, y0, dx * levels[0], dy * levels[0], compression=compression, tile=tile)
        rest = lv[1:]
    else:
        rest = lv
    # append the remaining levels as further directories (NewSubfileType 1) and chain them on
    comp = {"none": 1, "deflate": 8, "lzw": 5}[compression]
    with open(target, "r+b") as fh:
        endian, big, first = _header(fh, target)
        assert not big
        off = first
        while True:                                        # find the last directory's next field
            fh.seek(off)
            n = struct.unpack("<H", fh.read(2))[0]
            fh.seek(off + 2 + 12 * n)
            last_next = fh.tell()
            nxt = struct.unpack("<I", fh.read(4))[0]
            if not nxt:
                break
            off = nxt
        if ovr:                                            # mark the first .ovr image as reduced too
            pass
        for L in rest:
            fh.seek(0, 2)
            h, w = L.shape
            offsets, counts = [], []
            for by in range(-(-h // tile)):
                for bx in range(-(-w // tile)):
                    blk = np.zeros((tile, tile), np.float32)
                    sub = L[by * tile:(by + 1) * tile, bx * tile:(bx + 1) * tile]
                    blk[:sub.shape[0], :sub.shape[1]] = sub
                    raw = blk.tobytes()
                    raw = zlib.compress(raw) if comp == 8 else (lzw_encode(raw) if comp == 5 else raw)
                    offsets.append(fh.tell()); counts.append(len(raw)); fh.write(raw)
            tags = {254: (4, [1]), 256: (4, [w]), 257: (4, [h]), 258: (3, [32]), 259: (3, [comp]), 262: (3, [1]),
                    277: (3, [1]), 284: (3, [1]), 317: (3, [1]), 339: (3, [3]), 322: (3, [tile]), 323: (3, [tile]),
                    324: (4, offsets), 325: (4, counts)}
            fh.seek(0, 2)
            vals = {}
            for k, (typ, v) in tags.items():
                code = {3: "H", 4: "I"}[typ]
                vals[k] = (typ, len(v), struct.pack("<" + code * len(v), *v))
            ool = {}
            for k, (typ, cnt, data) in sorted(vals.items()):
                if len(data) > 4:
                    if fh.tell() % 2:
                        fh.write(b"\x00")
                    ool[k] = fh.tell(); fh.write(data)
            if fh.tell() % 2:
                fh.write(b"\x00")
            ifd = fh.tell()
            fh.write(struct.pack("<H", len(vals)))
            for k, (typ, cnt, data) in sorted(vals.items()):
                fh.write(struct.pack("<HHI", k, typ, cnt))
                fh.write(struct.pack("<I", ool[k]) if k in ool else data.ljust(4, b"\x00"))
            nf = fh.tell()
            fh.write(struct.pack("<I", 0))
            fh.seek(last_next)
            fh.write(struct.pack("<I", ifd))
            last_next = nf
    return lv
