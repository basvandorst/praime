import sys, gzip
from fractions import Fraction as F
from functools import lru_cache

def params(q):
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        r, x = 0, 1
        while x < q:
            x *= p
            r += 1
        if x == q:
            return p, r

def ell(k, q):
    s = 0
    while k:
        s += k % q
        k //= q
    return s

def newton_vals(vals):
    n = len(vals) - 1
    out = [None] * (n + 1)
    i = 0
    out[0] = F(vals[0])
    while i < n:
        best = None
        for k in range(i + 1, n + 1):
            s = F(vals[k] - vals[i], k - i)
            if best is None or s <= best[0]:
                best = (s, k)
        for m in range(i + 1, best[1] + 1):
            out[m] = vals[i] + best[0] * (m - i)
        i = best[1]
    return out

@lru_cache(None)
def hodge(q, d, j):
    p, r = params(q)
    N = q ** d - 1
    even = j % (q - 1) == 0
    deg = d - 2 if even else d - 1
    k = N - j
    h = [ell((k * p ** i) % N, q) // (q - 1) - even for i in range(r)]
    return deg, tuple(h)

def tp_p(x, h):
    return sum(max(0, x - a) for a in h)

@lru_cache(None)
def vertices(q, d, j):
    deg, h = hodge(q, d, j)
    return tuple(sorted(set(a for a in h if 0 < a < deg)))

def selfdual(q, d, j):
    p, r = params(q)
    N = q ** d - 1
    x = j
    for _ in range(r * d):
        if x == N - j:
            return True
        x = x * p % N
    return False

def rows(fn):
    op = gzip.open if fn.endswith('.gz') else open
    for line in op(fn, 'rt'):
        z = list(map(int, line.split()))
        yield z[0], z[1], z[2], z[3], z[4], z[5], z[6:]
