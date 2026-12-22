"""Numbers from and to large text files, several megabytes at a time on several cores.

A block of lines with the same number of columns each is cut at line ends.  In a piece, numpy finds where the numbers start and
end and builds them from their digits.  A number of up to 15 digits is a whole number divided by a power of ten, both exact, so the
result is the nearest double: the same as Python's float().  Whatever is not plain digits, a point and a minus sign (exponents, more
digits, words, lines with other columns) is left to numpy's own reader.

Writing goes the other way and gives the same bytes as Python's "%d" and "%.10f": where the digits after the last one kept are too
close to a half to tell which way to round, Python does it.

Author: Keith Roberts.
"""
from __future__ import annotations

import warnings

import numpy as np

from . import parallel as par
from .cancel import unbroken as _unbroken

PIECE = 1 << 21                                  # bytes
EXACT = 1 << 53                                  # whole numbers up to here are exact in a double
TEN = 10.0 ** np.arange(23)                      # exact as well


def _plain(b, ncol):
    """The numbers of a piece (uint8 array, whole lines) as (lines, ncol), or None when it is not all plain."""
    b = np.r_[b, np.uint8(10)] if b[-1] != 10 else b
    ws = b <= 32
    dot, neg = np.flatnonzero(b == 46), np.flatnonzero(b == 45)
    if int(np.count_nonzero((b - np.uint8(48)) < 10)) + len(dot) + len(neg) + int(np.count_nonzero(ws)) != len(b):
        return None
    turn = np.flatnonzero(ws[1:] != ws[:-1]) + 1                 # where numbers begin and end, by turns
    if not ws[0]:
        turn = np.r_[0, turn]
    s, e = turn[::2], turn[1::2]
    nl = np.flatnonzero(b == 10)
    if len(s) != len(nl) * ncol or not len(s):
        return None
    last, first = e.reshape(-1, ncol)[:, -1], s.reshape(-1, ncol)[:, 0]
    if (last > nl).any() or (first[1:] < nl[:-1]).any():         # a line with fewer or more
        return None
    nd = e - s                                                   # digits of each number
    if len(neg):
        minus = np.searchsorted(s, neg)
        if (minus >= len(s)).any() or (s[np.minimum(minus, len(s) - 1)] != neg).any():
            return None
        nd[minus] -= 1
    if len(dot):
        t = np.searchsorted(s, dot, side="right") - 1
        if (t[1:] == t[:-1]).any():
            return None
        nd[t] -= 1
        part = np.full(len(s), 99, np.int8)                      # digits after the point (99: there is none)
        part[t] = np.minimum(e[t] - dot - 1, 98)
    most, least = int(nd.max()), int(nd.min())
    if most > 18 or least < 1:
        return None
    v, p = np.zeros(len(s), np.int64), 1
    at = e.copy()
    for k in range(most):                                        # digit by digit, from the last
        at -= 1
        if len(dot):
            at -= part == k
        x = b.take(at, mode="clip") - np.uint8(48)
        if k >= least:
            x *= nd > k
        v += np.multiply(x, p, dtype=np.int64)
        p *= 10
    out = v.astype(float)
    if len(dot):
        out[t] /= TEN[part[t]]
    if len(neg):
        out[minus] = -out[minus]
    for i in np.flatnonzero(v > EXACT).tolist() if most > 15 else ():
        out[i] = float(b[s[i]:e[i]].tobytes())
    return out.reshape(-1, ncol)


def _any(b, ncol):
    """The numbers of a piece by numpy's reader, or None when lines have other than ncol columns."""
    text = b.tobytes()
    try:
        a = np.fromstring(text, sep=" ")                         # stops at what is no number: too few come back
    except ValueError:
        return None
    n = text.count(b"\n") + (not text.endswith(b"\n"))
    if a.size != n * ncol or any(len(x.split(None, ncol)) != ncol for x in text.splitlines()):
        return None
    return a.reshape(n, ncol)


def line_starts(b, numbers):
    """Where the lines with these numbers (rising, from 0) begin; the end of the file for those past the last."""
    n = -(-len(b) // PIECE)
    cnt = np.array(par.over(lambda i: int(np.count_nonzero(b[i * PIECE:(i + 1) * PIECE] == 10)), range(n)), np.int64)
    end = np.r_[0, np.cumsum(cnt)]
    out = []
    for k in numbers:
        if k <= 0:
            out.append(0)
            continue
        i = int(np.searchsorted(end, k)) - 1                      # the piece that holds the k-th line end
        if i >= n:
            out.append(len(b))
            continue
        out.append(i * PIECE + int(np.flatnonzero(b[i * PIECE:(i + 1) * PIECE] == 10)[k - end[i] - 1]) + 1)
    return out


def table(b, n, ncol):
    """n lines of ncol numbers each from b (uint8 array holding just these lines), or None when they are not like that."""
    if n == 0 or not len(b):
        return np.zeros((0, ncol)) if n == 0 else None
    cuts = [0]
    while cuts[-1] < len(b):
        i = cuts[-1] + PIECE
        while i < len(b):                                        # to the end of a line
            j = np.flatnonzero(b[i:i + 4096] == 10)
            if len(j):
                i += int(j[0]) + 1
                break
            i += 4096
        cuts.append(min(i, len(b)))

    def one(k):
        x = b[cuts[k]:cuts[k + 1]]
        a = _plain(x, ncol)
        return _any(x, ncol) if a is None else a
    with warnings.catch_warnings():                              # (set here once: the threads share the filters)
        warnings.simplefilter("ignore")
        got = par.over(one, range(len(cuts) - 1))
    if any(a is None for a in got) or sum(map(len, got)) != n:
        return None
    return np.concatenate(got)


# ----------------------------------------------------------------------------- writing
def _digits(v, least=1):
    """The digits of whole numbers v >= 0 as text, right-aligned: (bytes, which of them count), (n, width) each."""
    w = max(least, len(str(int(v.max()))) if len(v) else 1)
    t, u = np.empty((len(v), w), np.uint8), np.ones((len(v), w), bool)
    for k in range(w):
        if k >= least:
            u[:, w - 1 - k] = v > 0
        q = v // 10
        t[:, w - 1 - k] = v - q * 10 + 48
        v = q
    return t, u


def _fixed(x, places):
    """Numbers x with so many digits after the point, as _digits: "%.<places>f"."""
    a = np.abs(x)
    if not (a < 1e15).all():                                     # too large, or not a number
        return None
    whole = np.floor(a)
    f = (a - whole) * TEN[places]                                # the part after the point is exact; times 10^n, off by 1e-6 at most
    r = np.floor(f)
    d = f - r
    unsure = np.flatnonzero(np.abs(d - 0.5) < 1e-4)
    r, whole = (r + (d > 0.5)).astype(np.int64), whole.astype(np.int64)
    ten = 10 ** places
    over = r >= ten
    r[over] -= ten
    whole += over
    for i in unsure.tolist():
        p, _, q = ("%.*f" % (places, a[i])).partition(".")
        whole[i], r[i] = int(p), int(q or 0)
    t, u = _digits(whole)
    minus = np.signbit(x)[:, None]
    t, u = [np.full((len(x), 1), 45, np.uint8), t], [minus, u]
    if places:
        a, b = _digits(r, places)
        t += [np.full((len(x), 1), 46, np.uint8), a]
        u += [np.ones((len(x), 1), bool), b]
    return np.hstack(t), np.hstack(u)


@_unbroken
def write_rows(fh, columns, n, start=""):
    """n lines to a file open for bytes: `start`, then the columns with a space between them.  A column is (function of a slice that
    gives whole numbers >= 0, None) or (function of a slice that gives numbers, digits after the point).  Returns False, with
    nothing written, when a number cannot be written so."""
    head = np.frombuffer(start.encode(), np.uint8)
    grain = 1 << 16

    def one(i):
        s = slice(i * grain, min(n, (i + 1) * grain))
        k = s.stop - s.start
        gap = np.full((k, 1), 32, np.uint8), np.ones((k, 1), bool)
        t, u = [np.broadcast_to(head, (k, len(head)))], [np.ones((k, len(head)), bool)]
        for j, (f, places) in enumerate(columns):
            x = np.asarray(f(s))
            got = _digits(x.astype(np.int64)) if places is None else _fixed(x.astype(float), places)
            if got is None:
                return None
            if j:
                t.append(gap[0]); u.append(gap[1])
            t.append(got[0]); u.append(got[1])
        t.append(np.full((k, 1), 10, np.uint8)); u.append(gap[1])
        return np.hstack(t)[np.hstack(u)]
    for f, places in columns:                                    # looked at first: nothing is written that would have to be taken back
        if places is not None and not all(par.over(lambda i: bool((np.abs(f(slice(i * grain, min(n, (i + 1) * grain)))) < 1e15).all()), range(-(-n // grain)))):
            return False
    lot = 32                                                     # pieces held in memory at a time
    for i in range(0, -(-n // grain), lot):
        for x in par.over(one, range(i, min(-(-n // grain), i + lot))):
            fh.write(x)
    return True
