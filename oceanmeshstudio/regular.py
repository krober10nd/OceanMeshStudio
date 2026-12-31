"""Evening out how a mesh is connected: interior nodes with six neighbours nearly everywhere.

Generation and smoothing leave nodes with five and seven neighbours scattered over a mesh, about three in ten.  Moving nodes cannot
mend that: it takes a node more or less, or a chain of edge flips.  Here many small trials are made at once, each in its own patch of
a few rings about an irregular node, with the patch's rim held: shake the nodes, or take a node out, or put one in, then relax the patch by
flips toward the wanted number of neighbours and by smoothing toward equilateral elements.  A trial is kept only where its patch comes
out better, counting neighbours, element quality, steps in area and the number of elements against the wanted sizes; else the patch stays
as it was.  So no round makes any patch worse, and the work can stop after any round.

    P, T, src, tsrc = regularize(P, T, held, target, h, rounds=100)          # arrays, in a plane that keeps angles
    r = operators.apply(mesh, "regularize", rounds=100)                      # a mesh; ratio=against(mesh, domain, size) follows a size function

Nodes on the boundary, fixed nodes and constraint edges stay as they are.

Author: Keith Roberts.
"""
from __future__ import annotations

import numpy as np

from . import crew, tiles
from . import parallel as par
from .cancel import check as _stop_check
from .cancel import finish_requested as _finish_requested

SQ3 = np.sqrt(3.0)
GROUP = 250                         # patches worked on together: enough for threads to pay, few enough to stay in a cache
RING = 4                            # rings of nodes in a patch about its irregular node
TILE = 15_000                       # nodes in a tile of a large mesh
SHORT = 0.75                            # after a front no edge is made shorter than this part of its size
BLOCK = 10                          # rounds until the tiles are cut elsewhere
CYCLES = 3                          # flips and smoothing, in turns, after each trial
AREA_SOFT = 0.40                    # steps in area between neighbours above this count against a patch (issues flag 0.5)


def _quality(P, T):
    a, b, c = P.take(T[:, 0], axis=0), P.take(T[:, 1], axis=0), P.take(T[:, 2], axis=0)
    u, v, w = b - a, c - b, a - c
    return 2 * SQ3 * (u[:, 1] * w[:, 0] - u[:, 0] * w[:, 1]) / np.maximum((u * u).sum(1) + (v * v).sum(1) + (w * w).sum(1), 1e-300)


def _area(P, T):
    a, b, c = P.take(T[:, 0], axis=0), P.take(T[:, 1], axis=0), P.take(T[:, 2], axis=0)
    return 0.5 * ((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0]))


def _keys(a, b, n):
    return np.minimum(a, b).astype(np.int64) * n + np.maximum(a, b)


def _valence(T, n):
    k = np.unique(_keys(T.ravel(), np.roll(T, -1, axis=1).ravel(), n))
    return np.bincount(np.r_[k // n, k % n], minlength=n)


def _pairs(T, n):
    """The two sides of every inner edge, as places in T.ravel()."""
    k = _keys(T.ravel(), np.roll(T, -1, axis=1).ravel(), n)
    o = np.argsort(k, kind="stable")
    k = k[o]
    s = np.flatnonzero(k[1:] == k[:-1])
    return o[s], o[s + 1]


def _among(q, s):
    return s[np.minimum(np.searchsorted(s, q), len(s) - 1)] == q if len(s) else np.zeros(len(q), bool)


def _flip(P, T, val, target, low, locked, wall, rng, passes=4):
    """Flips toward the wanted number of neighbours, else for quality, in batches that share no node.  Changes T and val."""
    n = len(P)
    for _ in range(passes):
        e1, e2 = _pairs(T, n)
        t1, k1, t2, k2 = e1 // 3, e1 % 3, e2 // 3, e2 % 3
        a, b, c, d = T[t1, k1], T[t1, (k1 + 1) % 3], T[t1, (k1 + 2) % 3], T[t2, (k2 + 2) % 3]
        one, two = np.c_[c, a, d], np.c_[d, b, c]
        q0 = np.minimum(_quality(P, T[t1]), _quality(P, T[t2]))
        q1 = np.minimum(_quality(P, one), _quality(P, two))
        step = lambda x, s: 2 * s * (val[x] - target[x]) + 1       # change of (val - target)^2
        dv = step(a, -1) + step(b, -1) + step(c, 1) + step(d, 1)
        want = (q1 > 0.05) & (((dv < 0) & (q1 > np.minimum(0.35, q0))) | ((dv <= 0) & (q1 > q0 + 1e-3))
                              | ((q0 < 0.5) & (q1 > q0 + 0.05) & (dv <= 2)))
        want &= (val[a] > low[a]) & (val[b] > low[b])               # (a boundary node keeps two elements)
        want &= ~(wall[c] & wall[d] & (wall[a] | wall[b]))           # (no new element with all its nodes on the boundary)
        if len(locked):
            want &= ~_among(_keys(a, b, n), locked)
        w = np.flatnonzero(want)
        if not len(w):
            break
        rank = q1[w] - q0[w] - dv[w] + 1e-6 * rng.random(len(w))
        best = np.full(n, -np.inf)
        for x in (a, b, c, d):
            np.maximum.at(best, x[w], rank)
        g = w[np.all([best[x[w]] <= rank for x in (a, b, c, d)], axis=0)]
        T[t1[g]], T[t2[g]] = one[g], two[g]
        val[a[g]] -= 1
        val[b[g]] -= 1
        val[c[g]] += 1
        val[d[g]] += 1


def _relax(P, T, free, h, it=4, step=0.8, own=0.0):
    """Each free node toward the places that make its elements equilateral, close elements counting most.  own: how much the height of
    those comes from the wanted size, and not from the opposite edge."""
    n = len(P)
    q = _quality(P, T)
    hm = h.take(T).mean(axis=1) if own else None
    for _ in range(it):
        N, W = np.zeros((n, 2)), np.zeros(n)
        for k in range(3):
            i, a, b = T[:, k], P.take(T[:, (k + 1) % 3], axis=0), P.take(T[:, (k + 2) % 3], axis=0)
            e = b - a
            l2 = np.maximum((e * e).sum(1), 1e-300)
            tall = 0.5 * SQ3 if not own else 0.5 * SQ3 * (1 - own + own * np.clip(hm / np.sqrt(l2), 0.5, 2.0))
            w = 1.0 / l2
            N[:, 0] += np.bincount(i, w * (0.5 * (a[:, 0] + b[:, 0]) - tall * e[:, 1]), n)
            N[:, 1] += np.bincount(i, w * (0.5 * (a[:, 1] + b[:, 1]) + tall * e[:, 0]), n)
            W += np.bincount(i, w, n)
        go = free & (W > 0)
        X = P.copy()
        X[go] += step * (N[go] / W[go, None] - P[go])
        floor = np.minimum(0.2, 0.9 * q)
        for _ in range(6):                                         # an element that would turn over holds its nodes back
            qx = _quality(X, T)
            bad = qx <= floor
            if not bad.any():
                break
            v = np.unique(T[bad])
            X[v] = P[v]
        else:
            return P
        P, q = X, qx
    return P


def _score(P, T, of, val, target, node_of, h, k, per):
    """What counts against each of k patches, and its worst element."""
    q, A = _quality(P, T), np.abs(_area(P, T))
    used = np.bincount(T.ravel(), minlength=len(P)) > 0
    odd = np.bincount(node_of[used], ((val - target) ** 2)[used], k)
    poor = np.bincount(of, 1 - q, k)
    worst = np.ones(k)
    np.minimum.at(worst, of, q)
    e1, e2 = _pairs(T, len(P))
    x, y = A[e1 // 3], A[e2 // 3]
    jump = np.maximum(np.abs(x - y) / np.maximum(x, y) - AREA_SOFT, 0)
    steps = np.bincount(of[e1 // 3], jump, k)
    ask = np.bincount(of, A / (SQ3 / 4 * h.take(T).mean(axis=1) ** 2), k) * per
    have = np.bincount(of, minlength=k)
    off = np.log(np.maximum(have, 1) / np.maximum(ask, 1e-9))
    return 0.5 * odd + 4 * poor + 12 * steps + 20 * off ** 2, worst


def _shortest(P, T, of, h, k, per):
    """The shortest edge of each patch, in the sizes wanted there."""
    out = np.full(k, np.inf)
    for i in range(3):
        a, b = T[:, i], T[:, (i + 1) % 3]
        d = P.take(a, axis=0) - P.take(b, axis=0)
        np.minimum.at(out, of, np.hypot(d[:, 0], d[:, 1]) * per ** 0.5 / (0.5 * (h.take(a) + h.take(b))))
    return out


def _spread(x, src, dst):
    y = x.copy()
    np.maximum.at(y, src, x[dst])
    return y


def _trials(p0, t0, of0, k, kind_of, sd, free, wall, tg, lw, hh, lab, near, beyond, lk, per, own, rng, short=0.0):
    """One trial in each of k patches that share no element: arrays with the patches' nodes and elements alone (of0, lab: the patch of
    each).  Returns (which patches came out better, nodes, elements, their patches, sizes and patches of the nodes put in)."""
    val0 = _valence(t0, len(p0)) + beyond
    kind = np.where(free[sd], kind_of, 0)                           # 0, 3: shake (hard, gently); 1: take a node out; 2: put one in
    p, t, of = p0.copy(), t0.copy(), of0.copy()
    out = sd[kind == 1]
    if len(out):                                                    # onto a neighbour, chosen by chance
        e = np.c_[np.r_[t[:, 0], t[:, 1], t[:, 2], t[:, 1], t[:, 2], t[:, 0]], np.r_[t[:, 1], t[:, 2], t[:, 0], t[:, 0], t[:, 1], t[:, 2]]]
        e = e[np.isin(e[:, 0], out)]
        e = e[np.argsort(rng.random(len(e)))]
        g, i = np.unique(e[:, 0], return_index=True)
        to = e[i, 1]
        m = np.arange(len(p))
        m[g] = to
        f = free[to]
        p[to[f]] = 0.5 * (p[to[f]] + p[g[f]])
        t = m[t]
        ok = (t[:, 0] != t[:, 1]) & (t[:, 1] != t[:, 2]) & (t[:, 2] != t[:, 0])
        t, of = t[ok], of[ok]
    n0 = len(p)
    put = np.flatnonzero(kind == 2)
    if len(put):                                                    # in the middle of an edge at the seed
        e1, e2 = _pairs(t, n0)
        ea, eb = t[e1 // 3, e1 % 3], t[e1 // 3, (e1 % 3 + 1) % 3]
        at = np.full(n0, -1)
        at[sd[put]] = put
        who = np.maximum(at[ea], at[eb])
        c = np.flatnonzero(who >= 0)
        if len(lk):
            c = c[~np.isin(_keys(ea[c], eb[c], n0), _keys(lk[:, 0], lk[:, 1], n0))]
        c = c[np.argsort(rng.random(len(c)))]
        c = c[np.unique(who[c], return_index=True)[1]]
        a, b, t1, t2 = ea[c], eb[c], e1[c] // 3, e2[c] // 3
        c1, c2 = t[t1, (e1[c] % 3 + 2) % 3], t[t2, (e2[c] % 3 + 2) % 3]
        m = n0 + np.arange(len(c))
        l1 = of[t1]
        p = np.vstack([p, 0.5 * (p[a] + p[b])])
        t[t1], t[t2] = np.c_[a, m, c1], np.c_[b, m, c2]
        t, of = np.vstack([t, np.c_[m, b, c1], np.c_[m, a, c2]]), np.r_[of, l1, l1]
        more = lambda v, x: np.r_[v, np.broadcast_to(x, len(m)).astype(v.dtype)]
        free, wall, tg, lw, hh = more(free, True), more(wall, False), more(tg, 6), more(lw, 3), np.r_[hh, 0.5 * (hh[a] + hh[b])]
        lab, near, beyond = more(lab, l1), more(near, 0), more(beyond, 0)
    v = _valence(t, len(p)) + beyond
    locks = np.sort(_keys(lk[:, 0], lk[:, 1], len(p))) if len(lk) else np.zeros(0, np.int64)
    amp = np.array([0.33, 0.0, 0.0, 0.18])[kind]
    j = np.flatnonzero(free & (near <= 2))
    x = p.copy()
    x[j] += (amp[lab[j]] * hh[j])[:, None] * rng.normal(size=(len(j), 2))
    for _ in range(8):
        bad = _quality(x, t) < 0.02
        if not bad.any():
            p = x
            break
        w = np.unique(t[bad])
        x[w] = p[w]
    for _ in range(CYCLES):                                              # relax
        _flip(p, t, v, tg, lw, locks, wall, rng)
        p = _relax(p, t, free, hh * per ** -0.5, own=own)
    j0, w0 = _score(p0, t0, of0, val0, tg[:n0], lab[:n0], hh[:n0], k, per)
    j1, w1 = _score(p, t, of, v, tg, lab, hh, k, per)
    left = np.bincount(t.ravel(), minlength=len(p)) > 0
    thin = (v < lw) & left & (np.r_[val0, np.full(len(p) - n0, 9)] >= lw)
    good = (j1 < j0 - 1e-3) & (w1 >= np.minimum(w0 - 0.02, 0.6)) & (np.bincount(lab, thin, k) == 0)
    if short:                                                       # no edge shorter than this much of its size, unless one was
        good &= _shortest(p, t, of, hh, k, per) >= np.minimum(_shortest(p0, t0, of0, hh[:n0], k, per) - 1e-9, short)
    shut = lambda t, of: np.bincount(of, wall[t].all(axis=1), k)      # elements with all three nodes on the boundary: no more than before
    good &= shut(t, of) <= shut(t0, of0)
    return good, p, t, of, hh[n0:], lab[n0:]


def _tile(a):
    """Rounds on one tile (what a helper program does)."""
    P, T, src, tsrc = _rounds(**a)
    return P, T, src, tsrc


def _in_tiles(P, T, held, target, h, rounds, locked, seed, low, size, own, say, short=0.0):
    """The same in tiles: nodes that several tiles share stay for BLOCK rounds, then the tiles are cut elsewhere.  A node at the edge
    of a tile is told how many neighbours it has outside, and may not lose any."""
    n = len(P)
    src, tsrc = np.arange(n), np.arange(len(T))
    per = _density(P, T, h)
    done = 0
    for turn in range(-(-rounds // BLOCK)):
        _stop_check()
        if _finish_requested():
            break
        n, some = len(P), min(BLOCK, rounds - done)
        val = _valence(T, n)
        parts = tiles.cuts(P.take(T, axis=0).mean(axis=1), 2 * TILE, 1 + turn + 100 * seed)
        of = np.empty(len(T), np.int64)
        for k, (e, _, _) in enumerate(parts):
            of[e] = k
        most, least = np.full(n, -1), np.full(n, len(parts))
        for c in range(3):
            np.maximum.at(most, T[:, c], of)
            np.minimum.at(least, T[:, c], of)
        rim = most > least
        home = most[locked[:, 0]] if len(locked) else np.zeros(0, np.int64)

        def task(k):
            e = parts[k][0]
            used, t = np.unique(T[e].ravel(), return_inverse=True)
            t = t.reshape(-1, 3)
            v = _valence(t, len(used))
            r = rim[used]
            lk = np.zeros((0, 2), np.int64)
            if len(locked):                                        # (one between two rim nodes may belong to either tile, or to both)
                a = np.minimum(np.searchsorted(used, locked), len(used) - 1)
                lk = a[(used[a] == locked).all(axis=1) & ((home == k) | rim[locked].all(axis=1) | (most[locked] == k).any(axis=1))]
            return used, dict(P=P[used], T=t, held=held[used] | r, target=np.where(r, target[used] - (val[used] - v), target[used]), h=h[used],
                              rounds=some, locked=lk, seed=seed * 1000 + turn * 100_000 + k, low=np.where(r, np.maximum(v, 1), low[used]), own=own, per=per, short=short)
        tasks = par.over(task, range(len(parts)))
        got = crew.each("oceanmeshstudio.regular:_tile", [t for _, t in tasks])
        P, h = P.copy(), h.copy()
        add_p, add_t, add_ts, m = [], [], [], n
        for (e, _, _), (used, a), (p, t, s, ts) in zip(parts, tasks, got):
            old = s >= 0
            num = np.empty(len(p), np.int64)
            num[old] = used[s[old]]
            P[num[old]] = p[old]
            num[~old] = m + np.arange(int((~old).sum()))
            m += int((~old).sum())
            add_p.append(p[~old])
            add_t.append(num[t])
            add_ts.append(np.where(ts >= 0, tsrc[e[np.maximum(ts, 0)]], -1))
        T, tsrc = np.vstack(add_t), np.concatenate(add_ts)
        new = m - n
        P = np.vstack([P] + add_p)
        if new:
            src, target, low, held = np.r_[src, np.full(new, -1)], np.r_[target, np.full(new, 6)], np.r_[low, np.full(new, 3)], np.r_[held, np.zeros(new, bool)]
        keep = np.zeros(len(P), bool)
        keep[T.ravel()] = True
        keep[held] = True
        if size is not None:
            h = np.asarray(size(P), float)
        elif new:                                                   # as at the neighbours
            h = np.r_[h, np.zeros(new)]
            e = np.r_[T, np.roll(T, 1, axis=1), np.roll(T, 2, axis=1)]
            e = e[e[:, 0] >= n]
            w = np.zeros(len(P)), np.zeros(len(P))
            for c in (1, 2):
                ok = h[e[:, c]] > 0
                for x, y in zip(w, (h[e[ok, c]], 1.0)):
                    np.add.at(x, e[ok, 0], y)
            lone = np.flatnonzero((h == 0) & (np.arange(len(P)) >= n))
            h[lone] = np.where(w[1][lone] > 0, w[0][lone] / np.maximum(w[1][lone], 1), np.median(h[:n]))
        m = np.cumsum(keep) - 1
        P, T, h, held, target, low, src, locked = P[keep], m[T], h[keep], held[keep], target[keep], low[keep], src[keep], m[locked]
        done += some
        if say:
            say(done, float((_valence(T, len(P)) == target)[~held].mean()), float(_quality(P, T).mean()), len(P))
    keep = np.zeros(len(P), bool)
    keep[T.ravel()] = True
    m = np.cumsum(keep) - 1
    return P[keep], m[T], src[keep], tsrc


def _density(P, T, h):
    """Elements there are for each that the sizes ask for."""
    return len(T) / max(1e-300, float((np.abs(_area(P, T)) / (SQ3 / 4 * h[T].mean(axis=1) ** 2)).sum()))


def regularize(P, T, held, target, h, rounds=100, locked=None, seed=0, low=None, size=None, own=0.4, say=None, short=0.0):
    """See the module.  P (n, 2) in a plane that keeps angles; T counter-clockwise; held: nodes that stay; target: wanted number of
    neighbours; h: wanted size at the nodes, in the plane; locked: (m, 2) edges that stay; low: fewest neighbours a node may be left
    with (3); size(P): the wanted size anywhere, where there is a function for it; short: no edge is made shorter than this part of its size.  Returns (P, T, src, tsrc): the old number of each
    node and element, -1 for new ones.  Only relative sizes count: the number of elements stays close to what it was.  A large mesh is
    done in tiles by helper programs (crew.py), with the same result on any number of cores."""
    P, T, h, held = np.array(P, float), np.array(T, np.int64), np.array(h, float), np.array(held, bool)
    target = np.array(target, np.int64)
    low = np.full(len(P), 3) if low is None else np.array(low, np.int64)
    locked = np.zeros((0, 2), np.int64) if locked is None else np.array(locked, np.int64).reshape(-1, 2)
    go = _in_tiles if len(P) >= 2 * TILE else _rounds
    return go(P, T, held, target, h, rounds, locked, seed, low, size, own, say, short=short)


def _rounds(P, T, held, target, h, rounds, locked, seed, low, size=None, own=0.4, say=None, per=None, short=0.0):
    src, tsrc = np.arange(len(P)), np.arange(len(T))
    per = _density(P, T, h) if per is None else per
    tired = np.zeros(len(P), np.int64)                              # trials about a node that led nowhere
    for rd in range(rounds):
        _stop_check()
        if _finish_requested():
            break
        rng = np.random.default_rng([seed, rd])
        n = len(P)
        val = _valence(T, n)
        odd = (val != target) & (val > 0)
        A, (e1, e2) = np.abs(_area(P, T)), _pairs(T, n)             # and where an element is poor or much larger than the next
        x, y = A[e1 // 3], A[e2 // 3]
        worse = np.flatnonzero(np.abs(x - y) > (AREA_SOFT + 0.08) * np.maximum(x, y))
        ill = np.zeros(n, bool)
        ill[T[np.r_[e1[worse] // 3, e2[worse] // 3]].ravel()] = True
        ill[T[_quality(P, T) < 0.55].ravel()] = True
        odd = (odd | ill) & ~held
        if not odd.any():
            break
        # ---- patches: about irregular nodes far enough apart, chosen by chance
        a, b = T.ravel(), np.roll(T, -1, axis=1).ravel()
        s1, s2 = np.r_[a, b], np.r_[b, a]
        rank = np.where(odd, rng.random(n) * np.where(ill, 2.0, 1.0) / (1 + 0.5 * tired), -1.0)
        top = rank
        for _ in range(2 * RING + 1):
            top = _spread(top, s1, s2)
        seeds = np.flatnonzero(odd & (rank == top))
        k = len(seeds)
        lab = np.full(n, -1)
        lab[seeds] = np.arange(k)
        ring = np.where(lab >= 0, 0, RING + 1)
        for r in range(1, RING + 1):
            nw = _spread(lab, s1, s2)
            add = (lab < 0) & (nw >= 0)
            lab[add], ring[add] = nw[add], r
        tl = lab[T]
        mine = np.flatnonzero((tl[:, 0] == tl[:, 1]) & (tl[:, 1] == tl[:, 2]) & (tl[:, 0] >= 0))
        rest = np.ones(len(T), bool)
        rest[mine] = False
        outside = np.zeros(n, bool)
        outside[T[rest].ravel()] = True
        free = (lab >= 0) & ~outside & ~held
        kind = rng.integers(0, 4, k)
        mine = mine[np.argsort(tl[mine, 0], kind="stable")]
        el = tl[mine, 0]
        lkl = lab[locked]
        lkl = np.where(lkl[:, 0] == lkl[:, 1], lkl[:, 0], -1) if len(locked) else np.zeros(0, np.int64)
        loc = np.full(n, -1)

        def group(i):                                               # some patches at a time: fits in a core's cache, several go at once
            k0, k1 = i * GROUP, min(k, (i + 1) * GROUP)
            e = mine[np.searchsorted(el, k0):np.searchsorted(el, k1)]
            used = np.unique(T[e])
            loc[used] = np.arange(len(used))                         # (groups share no node of their own label)
            t0 = loc[T[e]]
            beyond = val[used] - _valence(t0, len(used))
            lk = loc[locked[(lkl >= k0) & (lkl < k1)]]
            lk = lk[(lk >= 0).all(axis=1)] if len(lk) else np.zeros((0, 2), np.int64)
            return (used, e) + _trials(P[used], t0, tl[e, 0] - k0, k1 - k0, kind[k0:k1], loc[seeds[k0:k1]], free[used], held[used], target[used],
                                       low[used], h[used], lab[used] - k0, ring[used], beyond, lk, per, own, np.random.default_rng([seed, rd, i + 1]), short)
        gone, more_t, more_p, more_h = np.zeros(len(T), bool), [], [], []
        for i, (used, e, good, p, t, of, hh, lb) in enumerate(par.over(group, range(-(-k // GROUP)))):     # keep what came out better
            k0 = i * GROUP
            tired[seeds[k0:k0 + len(good)]] = np.where(good, 0, tired[seeds[k0:k0 + len(good)]] + 1)
            g = good[lab[used] - k0]
            P[used[g]] = p[:len(used)][g]
            gone[e[good[tl[e, 0] - k0]]] = True
            num = np.r_[used, n + sum(map(len, more_p)) + np.arange(len(hh))]
            more_t.append(num[t[good[of]]])
            more_p.append(p[len(used):])
            more_h.append(hh)
        T, tsrc = np.vstack([T[~gone]] + more_t), np.r_[tsrc[~gone], np.full(sum(map(len, more_t)), -1)]
        new = sum(map(len, more_h))
        if new:
            P, h, src = np.vstack([P] + more_p), np.concatenate([h] + more_h), np.r_[src, np.full(new, -1)]
            target, low = np.r_[target, np.full(new, 6)], np.r_[low, np.full(new, 3)]
            held, tired = np.r_[held, np.zeros(new, bool)], np.r_[tired, np.zeros(new, np.int64)]
        if rd % 10 == 9 or rd == rounds - 1:                        # drop what is no longer used; the sizes where the nodes are now
            keep = np.zeros(len(P), bool)
            keep[T.ravel()] = True
            keep[held] = True
            m = np.cumsum(keep) - 1
            P, T, h, held, target, low, src, tired = P[keep], m[T], h[keep], held[keep], target[keep], low[keep], src[keep], tired[keep]
            locked = m[locked]
            if size is not None:
                h = np.asarray(size(P), float)
            if say:
                say(rd + 1, float((_valence(T, len(P)) == target)[~held].mean()), float(_quality(P, T).mean()), len(P))
    keep = np.zeros(len(P), bool)
    keep[T.ravel()] = True
    m = np.cumsum(keep) - 1
    return P[keep], m[T], src[keep], tsrc


def _node_size(P, T, n):
    """Mean length of the edges at each node."""
    e = np.unique(_keys(T.ravel(), np.roll(T, -1, axis=1).ravel(), n))
    a, b = e // n, e % n
    d = np.hypot(*(P[a] - P[b]).T)
    c = np.bincount(np.r_[a, b], minlength=n)
    return np.bincount(np.r_[a, b], np.r_[d, d], n) / np.maximum(c, 1), a, b, c


def against(mesh, domain, size):
    """For each node of a mesh, the size asked for there over the size it has: `ratio` for regularize_mesh."""
    P = domain.from_lonlat(mesh.xy)
    own = _node_size(P, mesh.tri, mesh.n_nodes)[0]
    return np.asarray(size(P), float) / np.maximum(own, 1e-300)


def regularize_mesh(mesh, rounds=60, ratio=None, seed=0, say=None, short=0.0):
    """Give interior nodes six neighbours nearly everywhere: many small trials at once (a node more or less, or a shake, then flips and
    smoothing), each kept only where its patch comes out better in neighbours, element quality and steps in area.  Nodes on the
    boundary, fixed nodes, constraint edges and weirs stay.  More rounds bring more, each less than the one before.  short: no edge is made
    shorter than this part of the size wanted there."""
    from .operators import OpResult, _locate, _resample_attrs, valence_target
    P, T, n = mesh.xy, mesh.tri, mesh.n_nodes
    q = _quality(P, T)
    held = mesh.boundary_nodes | mesh.fixed | (_valence(T, n) == 0)
    if mesh.frozen.any():
        held[T[mesh.frozen].ravel()] = True
    bad = q <= 0                                                    # (turned-over elements are for the operator "untangle")
    held[T[bad].ravel()] = True
    own, a, b, c = _node_size(P, T, n)
    if ratio is not None:
        h = own * np.clip(ratio, 0.2, 5.0)
    else:                                                           # the mesh's own sizes, evened out over a few rings
        g = np.log(np.maximum(own, 1e-300))
        for _ in range(4):
            g = 0.5 * g + 0.5 * (np.bincount(a, g[b], n) + np.bincount(b, g[a], n)) / np.maximum(c, 1)
        h = np.exp(g)
    target = valence_target(mesh)
    edge = mesh.boundary_nodes
    target[edge] = np.maximum(target[edge], 3)
    locked = [np.asarray(mesh.constraints, np.int64).reshape(-1, 2)]
    if mesh.frozen.any():                                           # (the rim of a batch: these elements stay as they are)
        f = T[mesh.frozen]
        locked += [f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]]
    X, t, src, tsrc = regularize(P, T, held, target, h, rounds=int(rounds), locked=np.vstack(locked), seed=seed, say=say, short=float(short))
    new = np.flatnonzero(src < 0)
    was = np.full(n, -1)
    was[src[src >= 0]] = np.flatnonzero(src >= 0)
    moved = np.flatnonzero((src >= 0) & (X != P[np.maximum(src, 0)]).any(axis=1))
    changed = int((tsrc < 0).sum())
    if not changed and not len(moved):
        return OpResult(mesh, "regularize", 0, {})
    ns, nw = np.full((len(X), 3), -1, np.int64), np.zeros((len(X), 3))
    ns[:, 0], nw[:, 0] = src, 1.0
    # (just generated, a mesh has the same depth everywhere: nothing to look up)
    level = all((v == v[:1]).all() for k, v in mesh.node_attrs.items() if k not in ("_fixed_tag", "_fixed_order"))
    if len(new):
        e, w = (np.zeros(len(new), np.int64), 1 / 3) if level else _locate(mesh, X[new])
        ns[new], nw[new] = T[e], w
    lone = np.flatnonzero(tsrc < 0)
    if len(lone):
        tsrc[lone] = _locate(mesh, X[t[lone]].mean(axis=1))[0] if mesh.elem_attrs or mesh.frozen.any() else 0
    out = mesh.derive(X, t, ns, tsrc, nw)
    out = out if level else _resample_attrs(mesh, out, moved)
    free = np.ones(len(X), bool)
    free[src >= 0] = ~mesh.fixed[src[src >= 0]]
    for name, v in (("_fixed_tag", -2.0), ("_fixed_order", -1.0)):   # (labels, not fields: no mixing)
        if name in out.node_attrs:
            out.node_attrs[name] = np.where(free, v, out.node_attrs[name])
    v0, v1 = mesh.valence, out.valence
    six = lambda m, v: float((v[~m.boundary_nodes] == 6).mean()) if (~m.boundary_nodes).any() else 1.0
    return OpResult(out, "regularize", changed, {"six_before": six(mesh, v0), "six_after": six(out, v1), "quality_before": float(q.mean()),
                                                 "quality_after": float(_quality(out.xy, out.tri).mean())})


def even_edge(mesh, domain, size, passes=30, corner=40.0):
    """Space the nodes along the mesh's edge in step with the sizes, by sliding them along the domain's own boundary (the shoreline or the
    outline).  Nodes where the edge turns by more than `corner` degrees, fixed nodes and nodes of constraint edges stay, and none moves if
    an element beside it would come out worse than before and poor.  Returns (mesh, how many moved)."""
    n = mesh.n_nodes
    P0 = domain.from_lonlat(mesh.xy)
    P, T = P0.copy(), mesh.tri
    e = mesh.edges[mesh.edge_count == 1]
    count = np.bincount(e.ravel(), minlength=n)
    free = (count == 2) & ~mesh.fixed
    if len(mesh.constraints):
        free[np.asarray(mesh.constraints).ravel()] = False
    x, y = np.r_[e[:, 0], e[:, 1]], np.r_[e[:, 1], e[:, 0]]
    o = np.argsort(x, kind="stable")
    x, y = x[o], y[o]
    first = np.searchsorted(x, np.arange(n))
    v = np.flatnonzero(free)
    if not len(v):
        return mesh, 0
    a, b = y[first[v]], y[first[v] + 1]
    turn = lambda P: np.degrees(np.abs(np.angle(np.exp(1j * (np.arctan2(*(P[b] - P[v]).T[::-1]) - np.arctan2(*(P[v] - P[a]).T[::-1]))))))
    go = turn(P) < corner
    v, a, b = v[go], a[go], b[go]
    if not len(v):
        return mesh, 0
    go = np.zeros(n, bool)
    go[v] = True
    T = T[go[T].any(axis=1)]                                        # (no other element changes)
    q0 = _quality(P, T)
    for _ in range(passes):
        _stop_check()
        h = np.asarray(size(P[np.r_[a, v, b]]), float).reshape(3, -1)
        l1, l2 = np.hypot(*(P[v] - P[a]).T), np.hypot(*(P[b] - P[v]).T)
        w1, w2 = h[0] + h[1], h[1] + h[2]                          # the lengths ought to be in this ratio
        s = np.clip(0.6 * ((l1 + l2) * w1 / (w1 + w2) - l1), -0.35 * l1, 0.35 * l2)
        far = np.abs(s) > 0.01 * np.minimum(l1, l2)
        if not far.any():
            break
        way = np.where((s > 0)[:, None], (P[b] - P[v]) / l2[:, None], (P[v] - P[a]) / l1[:, None])
        X = P[v[far]] + s[far, None] * way[far]
        Y = domain.project(X)
        near = np.hypot(*(Y - X).T) < 0.15 * h[1][far]              # (onto the boundary it lies on, not one across a spit)
        Q = P.copy()
        Q[v[far][near]] = Y[near]
        q1 = _quality(P, T)
        for _g in range(8):
            q2 = _quality(Q, T)
            bad = (q2 < q1 - 1e-9) & (q2 < 0.7) | (q2 <= 0.05) & (q2 < q0)
            if not bad.any():
                break
            w = np.unique(T[bad])
            Q[w] = P[w]
        else:
            break
        if np.array_equal(P, Q):
            break
        P = Q
    moved = np.flatnonzero((P != P0).any(axis=1))
    if not len(moved):
        return mesh, 0
    xy = mesh.xy.copy()
    ll = domain.to_lonlat(P[moved])
    ll[:, 0] = mesh.xy[moved, 0] + (ll[:, 0] - mesh.xy[moved, 0] + 180.0) % 360.0 - 180.0
    xy[moved] = ll
    return mesh.derive(xy, mesh.tri, np.arange(n), np.arange(mesh.n_elems)), len(moved)


def finish(mesh, domain, size, rounds=60, say=None, short=0.0):
    """What generation does last: boundary nodes spaced evenly and connections evened out, in turns.  short: no edge is made shorter than this
    part of its size (SHORT for a mesh from a front).  Returns (mesh, facts)."""
    from . import operators as O
    first, moved = None, 0
    turns = [rounds // 3, rounds // 3, rounds - 2 * (rounds // 3)]
    done = 0
    for k, r in enumerate(turns):
        mesh, m = even_edge(mesh, domain, size)
        moved = max(moved, m)
        out = O.apply(mesh, "regularize", rounds=r, ratio=against(mesh, domain, size), seed=k, short=short,
                      say=None if say is None else lambda rd, *a, done=done: say(done + rd, *a))
        mesh, done = out.mesh, done + r
        first = first or out.info
        last = out.info or first
        if _finish_requested():
            break
    facts = {"six_before": first.get("six_before"), "six_after": last.get("six_after"), "quality_before": first.get("quality_before"),
             "quality_after": last.get("quality_after"), "edge_moved": moved} if first else {}
    return mesh, facts
