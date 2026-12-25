#!/usr/bin/env python3
"""gapH123: end-to-end next-prime-gap run with the window parity law and the accelerated hull walk.

Law (GAP_25DEC.md section 32):  PP(p, p+h] = sum_{s squarefree} [D_half(floor((p+h)/s^2)) - D_half(floor(p/s^2))]  (mod 2),
with D_half(N) = (D(N) - isqrt(N))/2,  D(N) = 2 S(N) - isqrt(N)^2,  S(N) = sum_{x <= isqrt(N)} floor(N/x).
S(N): rows x <= z = floor(N^(1/3)) by direct floor sums; band z < x <= A = isqrt(N) by the accelerated hull walk
(h121m/accel_walk.py: next_vertex gives each edge as (q, p, k)); the lattice points under the hyperbola in the band
are exactly the lattice points strictly below the lower hull of b+(x) = (x, floor(N/x)+1) (the region xy >= N+1 is
convex, so its integer hull holds no point with xy <= N), counted per edge by the closed formula
   sum_{i<k} sum_{j=1..q} (y_i - floor(j p / q) - 1) = k q (y0 - 1) - q p k (k-1)/2 - k ((p-1)(q-1)/2 + p),   y_i = y0 - i p.
Locator: windows (x-2, x] over odd x > p.  PP of such a window = [x prime power] + [x-1 a power of 2].  The first odd x
with odd parity, not a power of 2 shifted and not a perfect power, is p_next.  No wheel, no divisibility test of a
candidate by a prime.  Rows: plain loop over all s <= isqrt(x) (numpy), keeping the s with floor(x/s^2) != floor((x-2)/s^2);
that is the square-divisor structure of the two window integers (cost isqrt(x) trivial operations; the C locator gets the
same rows from T-differences at x^(1/4), hull walks on y = Y/r^2, GAP_25DEC.md section 32/104).  D_half values are cached.
usage: gaprun.py k [k ...]   (p = nextprime(10^k))
"""
import sys, math, time, json
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__file__))
from accel_walk import next_vertex, Counter

CNT = Counter(); VERTS = 0; WALKS = 0

def band_count(Y):
    """sum_{z < x <= A} floor(Y/x) via the accelerated walk; returns (count, vertices)"""
    global VERTS, WALKS
    A = math.isqrt(Y); z = int(round(Y ** (1 / 3)))
    while (z + 1) ** 3 <= Y: z += 1
    while z ** 3 > Y: z -= 1
    x0 = z + 1; y0 = Y // x0 + 1
    tot = Y // x0; nv = 0                      # column z+1 (the start vertex) counted directly
    while x0 < A:
        x1, y1, q, p, k = next_vertex(Y, A, x0, y0, CNT)
        tot += k * q * (y0 - 1) - q * p * k * (k - 1) // 2 - k * ((p - 1) * (q - 1) // 2 + p)
        x0, y0 = x1, y1; nv += 1
    VERTS += nv; WALKS += 1
    return tot, z

def S(N):
    """sum_{x <= isqrt(N)} floor(N/x)"""
    A = math.isqrt(N)
    if N < 10 ** 4:
        return sum(N // x for x in range(1, A + 1))
    band, z = band_count(N)
    return sum(N // x for x in range(1, z + 1)) + band

CACHE = {}
def D_half(N):
    if N == 0: return 0
    v = CACHE.get(N)
    if v is None:
        s = math.isqrt(N)
        v = (2 * S(N) - s * s - s) // 2
        CACHE[N] = v
    return v

SQF = None
def sqfree_table(R):
    global SQF
    if SQF is not None and len(SQF) > R: return
    t = np.ones(R + 1, dtype=bool)
    for q in range(2, math.isqrt(R) + 1):
        t[q * q::q * q] = False
    SQF = t

ROWS = 0
def window_parity(p, h):
    """PP(p, p+h] mod 2"""
    global ROWS
    x = p + h; R = math.isqrt(x)
    sqfree_table(R)
    tot = 0; CH = 1 << 23
    for lo in range(1, R + 1, CH):
        hi = min(R, lo + CH - 1)
        s = np.arange(lo, hi + 1, dtype=np.int64)
        s2 = s * s
        keep = (x // s2 != p // s2) & SQF[lo:hi + 1]
        for si in s[keep].tolist():
            ROWS += 1
            tot += D_half(x // (si * si)) - D_half(p // (si * si))
    return tot & 1

def is_perfect_power(n):
    for k in range(2, n.bit_length() + 1):
        r = round(n ** (1.0 / k))
        for c in (r - 1, r, r + 1):
            if c >= 2 and c ** k == n: return True
    return False

def next_prime_gap(p):
    """p prime; returns (gap, queries)"""
    q = 0
    x = p + 1 if (p + 1) % 2 == 1 else p + 2
    while True:
        q += 1
        v = window_parity(x - 2, 2)
        if (x - 1) & (x - 2) == 0: v ^= 1          # x-1 a power of two (its parity term)
        if v and not is_perfect_power(x):
            return x - p, q
        x += 2

if __name__ == '__main__':
    import sympy
    cp = 0.692543094
    out = []
    for arg in sys.argv[1:]:
        k = int(arg); p = int(sympy.nextprime(10 ** k))
        CACHE.clear(); CNT.__init__(); VERTS = 0; WALKS = 0; ROWS = 0
        t = time.time(); g, nq = next_prime_gap(p); dt = time.time() - t
        truth = int(sympy.nextprime(p)) - p
        A = math.isqrt(p); z = round(p ** (1 / 3))
        law = cp * p ** (1 / 3) * math.log(A / z)
        thD = 16.41 * (math.log2(p) + 2) * p ** (1 / 3) * (3 * 2 ** (1 / 6) + 2 * math.exp(8 * (math.log(p) / math.log(math.log(p))) ** (1 / 3)))
        rec = dict(k=k, p=p, gap=g, truth=truth, ok=(g == truth), queries=nq, walks=WALKS, rows=ROWS, vertices=VERTS,
                   vert_per_walk=VERTS / WALKS, law_V=law, vert_per_query=VERTS / nq, ratio_vpq_law=VERTS / nq / law,
                   weighted_ops=CNT.weighted(), ops_per_vertex=CNT.weighted() / VERTS, thmD_bound_per_window=thD, seconds=dt)
        print(json.dumps(rec)); sys.stdout.flush(); out.append(rec)
    json.dump(out, open(__import__('os').path.dirname(__file__) + '/gaprun_%s.json' % '_'.join(sys.argv[1:]), 'w'), indent=1)
