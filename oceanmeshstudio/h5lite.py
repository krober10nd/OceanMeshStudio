"""Read gridded datasets from netCDF-4 / HDF5 files with numpy alone (zlib from the standard library).

Covers what netCDF-C, GDAL and GMT write for elevation grids such as SRTM15+ and GEBCO:

* superblocks version 0 to 3; object headers version 1 and 2 with continuation blocks;
* groups as symbol tables (v1 B-trees and a local heap) or as link messages;
* datasets stored compact, contiguous or chunked, chunks indexed by a version 1 B-tree, a single chunk,
  an implicit index or a fixed array (paged or not);
* the deflate, shuffle and Fletcher-32 filters; integer and floating-point data of either byte order;
* numeric and string attributes stored in the object header.

Only the chunks a window needs are read and decompressed, so a 6 GB global grid opens in about a second and
a region of it reads in proportion to its size.  Not covered (a clear error is raised): szip and other filters,
B-tree version 2 and extensible-array chunk indexes, attributes in dense storage (they are skipped), compound,
variable-length and reference datatypes.
"""
from __future__ import annotations

import os
import struct
import threading
import zlib

import numpy as np
from .cancel import check as _stop_check

SIG = b"\x89HDF\r\n\x1a\n"
_PREAD = hasattr(os, "pread")
THREADS = 8                         # at most (fewer when fewer cores are set)


def is_hdf5(path):
    try:
        with open(path, "rb") as f:
            head = f.read(8)
            if head == SIG:
                return True
            for off in (512, 1024, 2048, 4096):         # a user block may come first
                f.seek(off)
                if f.read(8) == SIG:
                    return True
    except OSError:
        pass
    return False


class H5Error(ValueError):
    pass


class _Datatype:
    def __init__(self, cls, size, dtype, text=False):
        self.cls, self.size, self.dtype, self.text = cls, size, dtype, text


class Dataset:
    """One dataset: its shape, datatype, attributes and storage; read(...) returns a numpy array."""

    def __init__(self, f, name, msgs):
        self.f, self.name = f, name
        self.shape, self.maxshape = (), ()
        self.dtype = None
        self.attrs = {}
        self.filters = []
        self.layout = None
        for mtype, data in msgs:
            try:
                if mtype == 0x0001:
                    self.shape, self.maxshape = f._dataspace(data)
                elif mtype == 0x0003:
                    self.dtype = f._datatype(data, 0)[0]
                elif mtype == 0x000B:
                    self.filters = f._filters(data)
                elif mtype == 0x0008:
                    self.layout = data
                elif mtype == 0x000C:
                    k, v = f._attribute(data)
                    self.attrs[k] = v
            except Exception:                           # an odd attribute should not stop the file opening
                if mtype in (0x0001, 0x0003, 0x0008, 0x000B):
                    raise
        self._index = None
        self._lock = threading.Lock()
        if self.layout is not None and self.dtype is not None:
            self._parse_layout()

    # ------------------------------------------------------------------ storage
    def _parse_layout(self):
        d, f = self.layout, self.f
        ver = d[0]
        self.chunk = None
        if ver in (1, 2):
            nd, cls = d[1], d[2]
            p = 8
            if cls in (1, 2):
                addr = f._off(d, p); p += f.so
            else:
                addr = None
            dims = struct.unpack_from(f"<{nd}I", d, p); p += 4 * nd
            if cls == 2:
                self.kind, self.btree, self.chunk = "btree1", addr, tuple(dims[:-1])
            elif cls == 1:
                self.kind, self.addr = "contiguous", addr
            else:
                size = struct.unpack_from("<I", d, p)[0]; p += 4
                self.kind, self.raw = "compact", bytes(d[p:p + size])
            return
        cls = d[1]
        if cls == 0:
            size = struct.unpack_from("<H", d, 2)[0]
            self.kind, self.raw = "compact", bytes(d[4:4 + size])
        elif cls == 1:
            self.kind, self.addr = "contiguous", f._off(d, 2)
        elif cls == 2 and ver == 3:
            nd = d[2]
            addr = f._off(d, 3)
            dims = struct.unpack_from(f"<{nd}I", d, 3 + f.so)
            self.kind, self.btree, self.chunk = "btree1", addr, tuple(dims[:-1])
        elif cls == 2 and ver == 4:
            flags, nd, enc = d[2], d[3], d[4]
            p = 5
            dims = [int.from_bytes(d[p + i * enc:p + (i + 1) * enc], "little") for i in range(nd)]
            p += nd * enc
            itype = d[p]; p += 1
            self.chunk = tuple(dims[:-1])
            if itype == 1:                                # single chunk
                if flags & 2:
                    fsize = f._len(d, p); p += f.sl
                    fmask = struct.unpack_from("<I", d, p)[0]; p += 4
                else:
                    fsize, fmask = None, 0
                self.kind, self.single = "single", (f._off(d, p), fsize, fmask)
            elif itype == 2:                              # implicit: chunks one after another, unfiltered
                self.kind, self.addr = "implicit", f._off(d, p)
            elif itype == 3:                              # fixed array
                p += 1                                    # page bits
                self.kind, self.fa = "fixedarray", f._off(d, p)
            else:
                raise H5Error(f"{self.name}: chunk index type {itype} (extensible array / B-tree v2) is not supported; "
                              "convert the file to GeoTIFF or to netCDF classic")
        else:
            raise H5Error(f"{self.name}: data layout version {ver} class {cls} is not supported")

    def _chunk_index(self):
        """{chunk origin (tuple of element offsets): (address, stored size, filter mask)}"""
        if self._index is not None:
            return self._index
        f, idx = self.f, {}
        nd = len(self.shape)
        if self.kind == "btree1":
            if self.btree != f.UNDEF:
                f._walk_chunk_btree(self.btree, nd, idx)
        elif self.kind == "single":
            addr, size, mask = self.single
            idx[(0,) * nd] = (addr, size if size is not None else self._chunk_bytes(), mask)
        elif self.kind == "implicit":
            grid = [(s + c - 1) // c for s, c in zip(self.shape, self.chunk)]
            n = self._chunk_bytes()
            for k, pos in enumerate(np.ndindex(*grid)):
                idx[tuple(int(a) * c for a, c in zip(pos, self.chunk))] = (self.addr + k * n, n, 0)
        elif self.kind == "fixedarray":
            f._read_fixed_array(self.fa, self, idx)
        self._index = idx
        return idx

    def _chunk_bytes(self):
        return int(np.prod(self.chunk)) * self.dtype.size

    def _decode(self, raw, mask):
        for k in range(len(self.filters) - 1, -1, -1):
            fid, cd = self.filters[k]
            if mask & (1 << k):
                continue
            if fid == 1:
                raw = zlib.decompress(raw)
            elif fid == 2:
                es = cd[0] if cd else self.dtype.size
                if es > 1:
                    b = np.frombuffer(raw, np.uint8)
                    n = len(b) // es
                    raw = b[:n * es].reshape(es, n).T.tobytes() + bytes(b[n * es:])
            elif fid == 3:
                raw = raw[:-4]
            else:
                names = {4: "szip", 5: "nbit", 6: "scale-offset", 32001: "blosc", 32004: "lz4", 32015: "zstd"}
                raise H5Error(f"{self.name}: the {names.get(fid, f'#{fid}')} filter is not supported; "
                              "convert the file (e.g. gdal_translate to GeoTIFF, or nccopy -d1)")
        return raw

    def read(self, sel=None, step=None):
        """Read a hyperslab: sel = [(start, stop), ...] per dimension (default all); step = stride per dimension."""
        nd = len(self.shape)
        if sel is None:
            sel = [(0, s) for s in self.shape]
        step = list(step) if step is not None else [1] * nd
        sel = [(max(0, int(a)), min(int(b), s)) for (a, b), s in zip(sel, self.shape)]
        out_shape = [max(0, (b - a + st - 1) // st) for (a, b), st in zip(sel, step)]
        dt = self.dtype.dtype
        if nd == 0:
            return self._read_all().reshape(())
        out = np.zeros(out_shape, dt)
        if 0 in out_shape:
            return out
        if self.kind in ("compact", "contiguous"):
            full = self._read_all()
            return full[tuple(slice(a, b, st) for (a, b), st in zip(sel, step))].copy()
        idx = self._chunk_index()
        fill = self.attrs.get("_FillValue")
        if fill is not None:
            try:
                out[...] = np.asarray(fill).ravel()[0]
            except Exception:
                pass
        # the chunks touched by the selected (strided) indices along each dimension
        ranges = []
        for (a, b), st, c in zip(sel, step, self.chunk):
            want = np.arange(a, b, st)
            ranges.append(np.unique(want // c))
        jobs = []
        for pos in _product(ranges):
            origin = tuple(int(p) * c for p, c in zip(pos, self.chunk))
            ent = idx.get(origin)
            if ent is None:
                continue                                  # never written: fill value
            src, dst = [], []
            for (a, b), st, o, c, s in zip(sel, step, origin, self.chunk, self.shape):
                lo, hi = max(a, o), min(b, o + c)
                first = a + ((lo - a + st - 1) // st) * st  # first selected index inside this chunk
                if first >= hi:
                    break
                src.append(slice(first - o, hi - o, st))
                k0 = (first - a) // st
                dst.append(slice(k0, k0 + len(range(first, hi, st))))
            else:
                jobs.append((ent, tuple(src), tuple(dst)))

        def one(job):
            _stop_check()
            ent, src, dst = job
            out[dst] = self._read_chunk(ent)[src]
        from .parallel import cores
        n = min(THREADS, cores())
        if len(jobs) > 48 and n > 1:                # zlib lets go of the interpreter lock: decompress in parallel
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(n) as ex:
                for _ in ex.map(one, jobs, chunksize=16):
                    pass
        else:
            for j in jobs:
                one(j)
        return out

    def _read_chunk(self, ent):
        addr, size, mask = ent
        raw = self.f._pread(addr, size)
        raw = self._decode(raw, mask) if self.filters else raw
        n = int(np.prod(self.chunk))
        a = np.frombuffer(raw, self.dtype.dtype, count=n)
        return a.reshape(self.chunk)

    def _read_all(self):
        n = int(np.prod(self.shape)) if self.shape else 1
        if self.kind == "compact":
            raw = self.raw
        elif self.kind == "contiguous":
            if self.addr == self.f.UNDEF:
                return np.zeros(self.shape, self.dtype.dtype)
            raw = self.f._pread(self.addr, n * self.dtype.size)
        else:
            return self.read()
        if self.dtype.text:
            return np.frombuffer(raw, self.dtype.dtype, count=n).reshape(self.shape)
        return np.frombuffer(raw, self.dtype.dtype, count=n).reshape(self.shape)

    def __getitem__(self, key):
        return self.read() [key] if key is not Ellipsis else self.read()


def _product(ranges):
    if not ranges:
        yield ()
        return
    for a in ranges[0]:
        for rest in _product(ranges[1:]):
            yield (a,) + rest


class File:
    """An HDF5 file opened read-only; `datasets` maps '/path/name' to Dataset."""

    UNDEF = None

    def __init__(self, path):
        self.path = str(path)
        self._fh = open(self.path, "rb")
        self._fd = self._fh.fileno()
        self._io = threading.Lock()
        base = 0
        for off in (0, 512, 1024, 2048, 4096, 8192):
            self._fh.seek(off)
            if self._fh.read(8) == SIG:
                base = off
                break
        else:
            raise H5Error(f"{os.path.basename(self.path)} is not an HDF5 / netCDF-4 file")
        self._fh.seek(base)
        sb = self._fh.read(256)
        self.version = sb[8]
        if self.version in (0, 1):
            self.so, self.sl = sb[13], sb[14]
            p = 24 + (4 if self.version == 1 else 0)
            self.UNDEF = (1 << (8 * self.so)) - 1
            self.base = self._off(sb, p) or base
            p += 4 * self.so
            # root group symbol table entry: name offset, object header address, cache type, scratch
            root_ohdr = self._off(sb, p + self.so)
            cache = struct.unpack_from("<I", sb, p + 2 * self.so)[0]
            self._root_cache = None
            if cache == 1:
                q = p + 2 * self.so + 8
                self._root_cache = (self._off(sb, q), self._off(sb, q + self.so))
        elif self.version in (2, 3):
            self.so, self.sl = sb[9], sb[10]
            self.UNDEF = (1 << (8 * self.so)) - 1
            p = 12
            self.base = self._off(sb, p) or base
            p += 3 * self.so
            root_ohdr = self._off(sb, p)
            self._root_cache = None
        else:
            raise H5Error(f"HDF5 superblock version {self.version} is not supported")
        self.datasets = {}
        self.groups = {}
        self._seen = set()
        self._visit_group("", root_ohdr, self._root_cache)

    def close(self):
        try:
            self._fh.close()
        except Exception:
            pass

    # ------------------------------------------------------------------ low level
    def _read_at(self, addr, n):
        if _PREAD:
            return os.pread(self._fd, n, self.base + addr)
        with self._io:
            self._fh.seek(self.base + addr)
            return self._fh.read(n)

    _pread = _read_at

    def _off(self, b, p):
        return int.from_bytes(b[p:p + self.so], "little")

    def _len(self, b, p):
        return int.from_bytes(b[p:p + self.sl], "little")

    # ------------------------------------------------------------------ object headers
    def _messages(self, addr):
        """[(type, bytes)] of the object header at addr, continuation blocks followed."""
        head = self._read_at(addr, 16)
        msgs = []
        if head[:4] == b"OHDR":
            buf = self._read_at(addr, 512)
            flags = buf[5]
            p = 6
            if flags & 0x20:
                p += 16
            if flags & 0x10:
                p += 4
            nsz = 1 << (flags & 3)
            size0 = int.from_bytes(buf[p:p + nsz], "little"); p += nsz
            buf = self._read_at(addr, p + size0 + 4)
            todo = [(buf, p, p + size0, flags)]
            while todo:
                b, q, end, fl = todo.pop(0)
                while q + 4 <= end:
                    mt, ms, mf = b[q], struct.unpack_from("<H", b, q + 1)[0], b[q + 3]
                    q += 4 + (2 if fl & 0x04 else 0)
                    data = b[q:q + ms]; q += ms
                    if mt == 0x10:
                        caddr, clen = self._off(data, 0), self._len(data, self.so)
                        cb = self._read_at(caddr, clen)
                        if cb[:4] == b"OCHK":
                            todo.append((cb, 4, clen - 4, fl))
                    elif mt != 0:
                        msgs.append((mt, data))
            return msgs
        if head[0] != 1:
            raise H5Error(f"unknown object header at {addr}")
        nmsg, hsize = struct.unpack_from("<H", head, 2)[0], struct.unpack_from("<I", head, 8)[0]
        blocks = [(addr + 16, hsize)]
        count = 0
        while blocks and count < nmsg:
            a, n = blocks.pop(0)
            b = self._read_at(a, n)
            q = 0
            while q + 8 <= n and count < nmsg:
                mt, ms = struct.unpack_from("<HH", b, q)
                data = b[q + 8:q + 8 + ms]
                q += 8 + ms
                count += 1
                if mt == 0x10:
                    blocks.append((self._off(data, 0), self._len(data, self.so)))
                elif mt != 0:
                    msgs.append((mt, data))
        return msgs

    # ------------------------------------------------------------------ groups
    def _visit_group(self, path, addr, cache=None):
        if addr in self._seen:
            return
        self._seen.add(addr)
        msgs = self._messages(addr) if addr not in (None, self.UNDEF) else []
        types = {m[0] for m in msgs}
        is_group = cache is not None or 0x11 in types or 0x06 in types or 0x02 in types or 0x0A in types
        if not is_group and 0x08 in types:
            name = path or "/"
            self.datasets[name] = Dataset(self, name, msgs)
            return
        self.groups[path or "/"] = addr
        children = []
        stab = next((d for t, d in msgs if t == 0x11), None)
        if stab is not None or cache is not None:
            bt, heap = (self._off(stab, 0), self._off(stab, self.so)) if stab is not None else cache
            names = self._local_heap(heap)
            for name_off, ohdr in self._walk_group_btree(bt):
                children.append((_cstr(names, name_off), ohdr))
        for t, d in msgs:
            if t == 0x06:
                ln = self._link(d)
                if ln:
                    children.append(ln)
            elif t == 0x02:
                p = 2 + (8 if d[1] & 1 else 0)
                heap = self._off(d, p)
                if heap != self.UNDEF:
                    for ln in self._dense_links(heap):
                        children.append(ln)
        for name, ohdr in children:
            self._visit_group(f"{path}/{name}", ohdr)

    def _local_heap(self, addr):
        b = self._read_at(addr, 8 + 2 * self.sl + self.so)
        if b[:4] != b"HEAP":
            raise H5Error("bad local heap")
        size = self._len(b, 8)
        data_addr = self._off(b, 8 + 2 * self.sl)
        return self._read_at(data_addr, size)

    def _walk_group_btree(self, addr):
        out = []
        b = self._read_at(addr, 8 + 2 * self.so)
        if b[:4] != b"TREE":
            raise H5Error("bad group B-tree")
        level, used = b[5], struct.unpack_from("<H", b, 6)[0]
        p = 8 + 2 * self.so
        body = self._read_at(addr + p, (used + 1) * self.sl + used * self.so)
        q = self.sl
        kids = []
        for _ in range(used):
            kids.append(self._off(body, q)); q += self.so + self.sl
        for k in kids:
            if level > 0:
                out.extend(self._walk_group_btree(k))
            else:
                s = self._read_at(k, 8)
                if s[:4] != b"SNOD":
                    raise H5Error("bad symbol table node")
                n = struct.unpack_from("<H", s, 6)[0]
                esz = 2 * self.so + 8 + 16
                ent = self._read_at(k + 8, n * esz)
                for i in range(n):
                    e = ent[i * esz:(i + 1) * esz]
                    out.append((self._off(e, 0), self._off(e, self.so)))
        return out

    def _link(self, d):
        flags = d[1]
        p = 2
        ltype = 0
        if flags & 0x08:
            ltype = d[p]; p += 1
        if flags & 0x04:
            p += 8
        if flags & 0x10:
            p += 1
        nl = 1 << (flags & 3)
        n = int.from_bytes(d[p:p + nl], "little"); p += nl
        name = d[p:p + n].decode("utf-8", "replace"); p += n
        if ltype != 0:
            return None                                   # soft or external link
        return name, self._off(d, p)

    def _dense_links(self, heap_addr):
        """Links kept in a fractal heap (groups with many members): direct blocks only, which covers the
        sizes netCDF writes; each heap object is a link message."""
        b = self._read_at(heap_addr, 256)
        if b[:4] != b"FRHP":
            return []
        p = 5
        idlen = struct.unpack_from("<H", b, p)[0]; p += 2
        iofil = struct.unpack_from("<H", b, p)[0]; p += 2
        flags = b[p]; p += 1
        p += 4                                            # max size of managed objects
        p += self.sl + self.so                            # next huge id, huge B-tree address
        p += self.sl + self.so                            # free space amount, free space manager
        p += 4 * self.sl                                  # managed space, allocated, iterator offset, n managed
        p += 4 * self.sl                                  # huge size, n huge, tiny size, n tiny
        width = struct.unpack_from("<H", b, p)[0]; p += 2
        start_block = self._len(b, p); p += self.sl
        max_direct = self._len(b, p); p += self.sl
        maxheap = struct.unpack_from("<H", b, p)[0]; p += 2
        p += 2                                            # starting rows in root indirect block
        root = self._off(b, p); p += self.so
        rows = struct.unpack_from("<H", b, p)[0]; p += 2
        if iofil:
            p += self.sl + 4
            raise H5Error("filtered fractal heaps are not supported")
        offbytes = (maxheap + 7) // 8
        links = []
        blocks = []
        if rows == 0:
            blocks.append((root, start_block))
        else:
            blocks.extend(self._indirect_blocks(root, rows, width, start_block, max_direct, offbytes, maxheap))
        for addr, size in blocks:
            if addr == self.UNDEF:
                continue
            db = self._read_at(addr, size)
            if db[:4] != b"FHDB":
                continue
            q = 5 + self.so + offbytes + (4 if flags & 2 else 0)
            while q < size - 4:
                if db[q] != 1:                            # link message version
                    break
                try:
                    ln, used = self._link_len(db, q)
                except Exception:
                    break
                if ln:
                    links.append(ln)
                q += used
        return links

    def _link_len(self, d, p0):
        flags = d[p0 + 1]
        p = p0 + 2
        ltype = 0
        if flags & 0x08:
            ltype = d[p]; p += 1
        if flags & 0x04:
            p += 8
        if flags & 0x10:
            p += 1
        nl = 1 << (flags & 3)
        n = int.from_bytes(d[p:p + nl], "little"); p += nl
        if n == 0 or n > 4096:
            raise H5Error("not a link")
        name = d[p:p + n].decode("utf-8", "replace"); p += n
        if ltype == 0:
            addr = self._off(d, p); p += self.so
            return (name, addr), p - p0
        ln = struct.unpack_from("<H", d, p)[0]; p += 2 + ln
        return None, p - p0

    def _indirect_blocks(self, addr, rows, width, start, max_direct, offbytes, maxheap):
        out = []
        b = self._read_at(addr, 5 + self.so + offbytes + rows * width * (self.so + 8))
        if b[:4] != b"FHIB":
            return out
        p = 5 + self.so + offbytes
        size = start
        max_direct_rows = int(np.log2(max_direct) - np.log2(start)) + 2
        for r in range(rows):
            if r >= 2:
                size = start * (1 << (r - 1))
            for _ in range(width):
                if r < max_direct_rows:
                    a = self._off(b, p); p += self.so
                    out.append((a, size))
        return out

    # ------------------------------------------------------------------ chunk indexes
    def _walk_chunk_btree(self, addr, nd, idx):
        b = self._read_at(addr, 8 + 2 * self.so)
        if b[:4] != b"TREE":
            raise H5Error("bad chunk B-tree")
        level, used = b[5], struct.unpack_from("<H", b, 6)[0]
        ksz = 8 + 8 * (nd + 1)
        body = self._read_at(addr + 8 + 2 * self.so, (used + 1) * ksz + used * self.so)
        q = 0
        kids = []
        for _ in range(used):
            size, mask = struct.unpack_from("<II", body, q)
            offs = struct.unpack_from(f"<{nd}Q", body, q + 8)
            q += ksz
            kids.append((self._off(body, q), size, mask, offs)); q += self.so
        for child, size, mask, offs in kids:
            if level > 0:
                self._walk_chunk_btree(child, nd, idx)
            else:
                idx[tuple(int(o) for o in offs)] = (child, size, mask)

    def _read_fixed_array(self, addr, ds, idx):
        h = self._read_at(addr, 12 + self.sl + self.so)
        if h[:4] != b"FAHD":
            raise H5Error("bad fixed array header")
        client, esize, pbits = h[5], h[6], h[7]
        n = self._len(h, 8)
        dblk = self._off(h, 8 + self.sl)
        grid = [(s + c - 1) // c for s, c in zip(ds.shape, ds.chunk)]
        filtered = client == 1
        db = self._read_at(dblk, 6 + self.so)
        if db[:4] != b"FADB":
            raise H5Error("bad fixed array data block")
        p = dblk + 6 + self.so
        page = 1 << pbits
        if n > page:
            npages = (n + page - 1) // page
            p += (npages + 7) // 8 + 4                    # page bitmap, checksum
            raw = bytearray()
            left = n
            for _ in range(npages):
                k = min(page, left)
                raw += self._read_at(p, k * esize)
                p += k * esize + 4
                left -= k
        else:
            raw = self._read_at(p, n * esize)
        positions = list(np.ndindex(*grid))
        ncb = esize - self.so - 4
        for k in range(min(n, len(positions))):
            e = raw[k * esize:(k + 1) * esize]
            a = self._off(e, 0)
            if a == self.UNDEF:
                continue
            if filtered:
                size = int.from_bytes(e[self.so:self.so + ncb], "little")
                mask = struct.unpack_from("<I", e, self.so + ncb)[0]
            else:
                size, mask = ds._chunk_bytes(), 0
            idx[tuple(int(a2) * c for a2, c in zip(positions[k], ds.chunk))] = (a, size, mask)

    # ------------------------------------------------------------------ message decoders
    def _dataspace(self, d):
        ver, nd, flags = d[0], d[1], d[2]
        p = 8 if ver == 1 else 4
        if ver >= 2 and d[3] == 2:                        # null dataspace
            return (), ()
        dims = tuple(self._len(d, p + i * self.sl) for i in range(nd))
        p += nd * self.sl
        mx = tuple(self._len(d, p + i * self.sl) for i in range(nd)) if flags & 1 else dims
        return dims, mx

    def _datatype(self, d, p):
        cv = d[p]
        cls, bits = cv & 0x0F, d[p + 1] | (d[p + 2] << 8) | (d[p + 3] << 16)
        size = struct.unpack_from("<I", d, p + 4)[0]
        end = "<" if not (bits & 1) else ">"
        if cls == 0:
            signed = bool(bits & 0x08)
            dt = np.dtype(f"{end}{'i' if signed else 'u'}{size}")
            return _Datatype(cls, size, dt), p + 8 + 4
        if cls == 1:
            dt = np.dtype(f"{end}f{size}")
            return _Datatype(cls, size, dt), p + 8 + 12
        if cls == 3:
            return _Datatype(cls, size, np.dtype(f"S{size}"), text=True), p + 8
        if cls == 9:                                      # variable length (strings in attributes)
            return _Datatype(cls, size, None, text=True), p + 8
        raise H5Error(f"datatype class {cls} is not supported")

    def _filters(self, d):
        ver, n = d[0], d[1]
        p = 8 if ver == 1 else 2
        out = []
        for _ in range(n):
            fid = struct.unpack_from("<H", d, p)[0]; p += 2
            nlen = 0
            if ver == 1 or fid >= 256:
                nlen = struct.unpack_from("<H", d, p)[0]; p += 2
            flags, nv = struct.unpack_from("<HH", d, p); p += 4
            if ver == 1:
                p += (nlen + 7) // 8 * 8
            else:
                p += nlen
            vals = struct.unpack_from(f"<{nv}I", d, p) if nv else (); p += 4 * nv
            if ver == 1 and nv % 2:
                p += 4
            out.append((fid, vals))
        return out

    def _attribute(self, d):
        ver = d[0]
        if ver == 1:
            nlen, tlen, slen = struct.unpack_from("<HHH", d, 2)
            p = 8
            name = d[p:p + nlen].split(b"\0")[0].decode("utf-8", "replace"); p += (nlen + 7) // 8 * 8
            dt, _ = self._datatype(d, p); p += (tlen + 7) // 8 * 8
            shape, _ = self._dataspace(d[p:p + slen]); p += (slen + 7) // 8 * 8
        else:
            nlen, tlen, slen = struct.unpack_from("<HHH", d, 2)
            p = 8 + (1 if ver == 3 else 0)
            name = d[p:p + nlen].split(b"\0")[0].decode("utf-8", "replace"); p += nlen
            dt, _ = self._datatype(d, p); p += tlen
            shape, _ = self._dataspace(d[p:p + slen]); p += slen
        n = int(np.prod(shape)) if shape else 1
        if dt.cls == 9:
            return name, None                             # variable-length strings live in the global heap
        if dt.text:
            raw = bytes(d[p:p + n * dt.size])
            return name, raw.split(b"\0")[0].decode("utf-8", "replace") if n == 1 else raw
        v = np.frombuffer(bytes(d[p:p + n * dt.size]), dt.dtype, count=n)
        return name, v if n > 1 else v[0]


def _cstr(b, off):
    e = b.find(b"\0", off)
    return b[off:e if e >= 0 else len(b)].decode("utf-8", "replace")


def open_grid(path):
    """Find the elevation grid of a netCDF-4 file: (File, z dataset, x 1-D array, y 1-D array, names)."""
    f = File(path)
    ds = f.datasets
    def find(cands):
        for k in ds:
            if k.rsplit("/", 1)[-1] in cands and len(ds[k].shape) == 1:
                return k
        return None
    xn = find(("lon", "longitude", "x", "X", "Longitude", "LON"))
    yn = find(("lat", "latitude", "y", "Y", "Latitude", "LAT"))
    two = [k for k in ds if len(ds[k].shape) == 2]
    if not two:
        raise H5Error("no two-dimensional variable in the file")
    zn = max(two, key=lambda k: (k.rsplit("/", 1)[-1] in ("z", "elevation", "Band1", "topo", "depth", "bathymetry"),
                                 int(np.prod(ds[k].shape))))
    if xn is None or yn is None:
        raise H5Error("could not find the longitude/x and latitude/y variables")
    x = np.asarray(ds[xn].read(), float)
    y = np.asarray(ds[yn].read(), float)
    return f, ds[zn], x, y, (xn.rsplit("/", 1)[-1], yn.rsplit("/", 1)[-1], zn.rsplit("/", 1)[-1])
