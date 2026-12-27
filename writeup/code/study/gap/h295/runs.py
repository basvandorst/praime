"""h295 / section 340: the minimum number of maximal intervals on which the integer
sequence floor(Y/x) agrees EXACTLY with a polynomial of degree <= d.

That minimum is the cost of the class (PP) of section 340 -- "partition into pieces on
which the floor is a polynomial, then sum each in closed form" -- of which section 338
item 4's wrap-class decomposition is an instance.

Everything here is exact integer arithmetic.  A run [a,b] of consecutive integers admits
a polynomial of degree <= d through (x, g(x)) for every x in [a,b] IFF the (d+1)-st
finite difference of g vanishes at every j with [j, j+d+1] contained in [a,b].  Hence
the breaks are exactly {j : D^(d+1) g(j) != 0}, admissibility is monotone in both
endpoints, and GREEDY LEFT-TO-RIGHT IS OPTIMAL: this computes the true minimum, not a
heuristic.
"""
import numpy as np


def floors(Y, lo, hi):
    """exact g(x) = floor(Y/x) for x in [lo, hi] as int64 (no float anywhere)."""
    x = np.arange(lo, hi + 1, dtype=np.int64)
    return x, Y // x


def breaks(g, d):
    """indices j (into g) with D^(d+1) g(j) != 0; length len(g)-(d+1)."""
    dif = g
    for _ in range(d + 1):
        dif = np.diff(dif)
    return np.nonzero(dif != 0)[0]


def min_intervals(g, d):
    """exact minimum number of degree-<=d polynomial intervals covering g.

    Returns (K, list_of_run_lengths)."""
    n = len(g)
    if n == 0:
        return 0, []
    b = breaks(g, d)
    a = 0
    K = 0
    lens = []
    last = n - 1
    while a <= last:
        p = np.searchsorted(b, a, side="left")
        if p >= len(b):
            lens.append(last - a + 1)
            K += 1
            break
        j = int(b[p])
        end = min(j + d, last)
        if end < a:                       # cannot happen (j >= a), guard only
            end = a
        lens.append(end - a + 1)
        K += 1
        a = end + 1
    return K, lens


def max_run_from(g, d, start, bcache=None):
    """length of the longest degree-<=d run beginning at index `start`."""
    b = breaks(g, d) if bcache is None else bcache
    p = np.searchsorted(b, start, side="left")
    last = len(g) - 1
    if p >= len(b):
        return last - start + 1
    return min(int(b[p]) + d, last) - start + 1


def linear_on(g, a, b):
    """is g linear (D^2 == 0) on the index range [a,b]?  exact."""
    if b - a + 1 <= 2:
        return True
    seg = g[a:b + 1]
    return bool(np.all(np.diff(seg, n=2) == 0))
