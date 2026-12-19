"""Minimal GeoTIFF reader (and a small writer) with no dependency beyond numpy and the standard library.

Reads classic TIFF and BigTIFF, strips or tiles, one or more samples (the first is used), 8 to 64 bit integer
and 32/64 bit float data, compression none, Deflate (zlib), LZW, PackBits and LZMA, with horizontal (2) and
floating-point (3) predictors.  Windows can be read at a reduced resolution (every step-th row and column) one
strip or tile at a time, so large elevation models are previewed without loading them whole.  Georeferencing:
ModelPixelScale + ModelTiepoint or ModelTransformation (no rotation), GeoKeys, and the GDAL no-data tag.

If rasterio is installed, geodata uses it instead for formats this reader does not cover (JPEG, ZSTD, ...).

Author: Keith Roberts.
"""
from __future__ import annotations

import lzma
import struct
import zlib
from dataclasses import dataclass, field

import numpy as np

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
    nxt_raw = fh.read(8 if big else 4)
    return tags


def read_info(path) -> TiffInfo:
    with open(path, "rb") as fh:
        head = fh.read(16)
        endian = {b"II": "<", b"MM": ">"}.get(head[:2])
        if endian is None:
            raise ValueError(f"{path} is not a TIFF file")
        version = struct.unpack(endian + "H", head[2:4])[0]
        big = version == 43
        if version not in (42, 43):
            raise ValueError(f"{path}: unknown TIFF version {version}")
        first = struct.unpack(endian + "Q", head[8:16])[0] if big else struct.unpack(endian + "I", head[4:8])[0]
        tags = _read_ifd(fh, endian, big, first)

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
                    np.asarray(offsets, np.int64), np.asarray(counts, np.int64), tags)


# ----------------------------------------------------------------------------- decompression
def lzw_decode(data: bytes) -> bytes:
    """TIFF LZW (most significant bit first, early change)."""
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
        buf = lzw_decode(raw)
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


def read_window(info: TiffInfo, row0=0, row1=None, col0=0, col1=None, step=1, dtype=np.float32):
    """Rows row0:row1:step and columns col0:col1:step of the first sample, decoding one block at a time."""
    row1 = info.height if row1 is None else min(row1, info.height)
    col1 = info.width if col1 is None else min(col1, info.width)
    rows = np.arange(row0, row1, step)
    cols = np.arange(col0, col1, step)
    out = np.empty((len(rows), len(cols)), dtype)
    bw, bh = info.block_w, info.block_h
    nbx = (info.width + bw - 1) // bw
    with open(info.path, "rb") as fh:
        for by in range(row0 // bh, (row1 - 1) // bh + 1):
            r_sel = np.flatnonzero((rows >= by * bh) & (rows < (by + 1) * bh))
            if len(r_sel) == 0:
                continue
            bxs = range(col0 // bw, (col1 - 1) // bw + 1) if info.tiled else [0]
            for bx in bxs:
                c_sel = np.flatnonzero((cols >= bx * bw) & (cols < (bx + 1) * bw)) if info.tiled else np.arange(len(cols))
                if len(c_sel) == 0:
                    continue
                k = by * nbx + bx if info.tiled else by
                fh.seek(int(info.offsets[k]))
                raw = fh.read(int(info.counts[k]))
                nr = bh if info.tiled else min(bh, info.height - by * bh)
                nc = bw
                blk = _decode_block(info, raw, nr, nc)
                rr = rows[r_sel] - by * bh
                cc = cols[c_sel] - (bx * bw if info.tiled else 0)
                out[np.ix_(r_sel, c_sel)] = blk[np.ix_(rr, cc)]
    return out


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
