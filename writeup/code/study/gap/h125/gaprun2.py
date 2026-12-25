#!/usr/bin/env python3
"""gapH125: end-to-end next-prime-gap run with the window parity law, the accelerated band walk (h121m) and the
C locator's row treatment (h82/winpar.c window_parity) in Python: small rows s <= x^(1/4) by a direct loop, big rows by
T-differences (lattice counts under y = N/s^2, rows_T.py) and bisection on s-ranges.  No sieve, no wheel, no trial
division of a candidate.
Law (GAP_25DEC.md section 32):  PP(p, p+h] = sum_{s squarefree} [D_half(floor((p+h)/s^2)) - D_half(floor(p/s^2))]  (mod 2),
D_half(N) = (D(N) - isqrt(N))/2,  D(N) = 2 S(N) - isqrt(N)^2,  S(N) = sum_{x <= isqrt N} floor(N/x), band part by the walk.
Locator: windows (x-2, x] over odd x > p; PP = [x prime power] + [x-1 power of 2]; first odd flag not a perfect power = p_next.
usage: gaprun2.py k [k ...]   (p = nextprime(10^k))
"""
import sys, math, time, json, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from accel_walk import next_vertex, Counter
import rows_T

CNT = Counter(); VERTS = 0; WALKS = 0

def band_count(Y):
    global VERTS, WALKS
    A = math.isqrt(Y); z = rows_T.icbrt(Y)
    x0 = z + 1; y0 = Y // x0 + 1
    tot = Y // x0; nv = 0
    while x0 < A:
        x1, y1, q, p, k = next_vertex(Y, A, x0, y0, CNT)
        tot += k * q * (y0 - 1) - q * p * k * (k - 1) // 2 - k * ((p - 1) * (q - 1) // 2 + p)
        x0, y0 = x1, y1; nv += 1
    VERTS += nv; WALKS += 1
    return tot, z

DIRECT_ROWS = 0
def S(N):
    global DIRECT_ROWS
    A = math.isqrt(N)
    if N < 10 ** 4:
        DIRECT_ROWS += A
        return sum(N // x for x in range(1, A + 1))
    band, z = band_count(N)
    DIRECT_ROWS += z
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

def is_sqfree(s):
    q = 2
    while q * q <= s:
        if s % (q * q) == 0: return False
        q += 1
    return True

SQF = {}
def sqfree_table(R):
    if SQF.get('R', 0) >= R: return
    t = bytearray([1]) * (R + 1)
    q = 2
    while q * q <= R:
        t[q * q::q * q] = bytearray(len(range(q * q, R + 1, q * q)))
        q += 1
    SQF['t'] = t; SQF['R'] = R

SMALL_ROWS = 0; BIG_ROWS = 0; PAIRCNT = 0; SMALL_OPS = 0
def pair_cnt(p, x, a, b):
    """#{(s, m): a < s <= b, s^2 m in (p, x]}"""
    global PAIRCNT
    if b <= a: return 0
    PAIRCNT += 1
    sx = math.isqrt(x); sp = math.isqrt(p)
    return rows_T.T(x, a + 1, min(b, sx)) - rows_T.T(p, a + 1, min(b, sp))

def locate_big(p, x, a, b, acc):
    global BIG_ROWS
    c = pair_cnt(p, x, a, b)
    if c == 0: return
    if b - a == 1:
        BIG_ROWS += 1
        if is_sqfree(b):
            acc[0] += D_half(x // (b * b)) - D_half(p // (b * b))
        return
    mid = a + (b - a) // 2
    locate_big(p, x, a, mid, acc); locate_big(p, x, mid, b, acc)

def window_parity(p, h):
    global SMALL_ROWS, SMALL_OPS
    x = p + h
    R = int(round(x ** 0.25))
    while R ** 4 > x: R -= 1
    while (R + 1) ** 4 <= x: R += 1
    sqfree_table(R)
    t = SQF['t']
    tot = 0
    for s in range(1, R + 1):
        if not t[s]: continue
        s2 = s * s
        N2 = x // s2; N1 = p // s2
        if N2 == N1: continue
        SMALL_ROWS += 1
        tot += D_half(N2) - D_half(N1)
    SMALL_OPS += R
    acc = [0]
    C = pair_cnt(p, x, R, math.isqrt(x))
    if C:
        locate_big(p, x, R, math.isqrt(x), acc)
    tot += acc[0]
    return tot & 1

def is_perfect_power(n):
    for k in range(2, n.bit_length() + 1):
        r = round(n ** (1.0 / k))
        for c in (r - 1, r, r + 1):
            if c >= 2 and c ** k == n: return True
    return False

def next_prime_gap(p):
    q = 0
    x = p + 1 if (p + 1) % 2 == 1 else p + 2
    while True:
        q += 1
        v = window_parity(x - 2, 2)
        if (x - 1) & (x - 2) == 0: v ^= 1
        if v and not is_perfect_power(x):
            return x - p, q
        x += 2

if __name__ == '__main__':
    import sympy
    cp = 0.692543094
    out = []
    for arg in sys.argv[1:]:
        k = int(arg); p = int(sympy.nextprime(10 ** k))
        CACHE.clear(); CNT.__init__(); rows_T.OPS.__init__()
        VERTS = WALKS = SMALL_ROWS = BIG_ROWS = PAIRCNT = SMALL_OPS = DIRECT_ROWS = 0
        t = time.time(); g, nq = next_prime_gap(p); dt = time.time() - t
        truth = int(sympy.nextprime(p)) - p
        A = math.isqrt(p); z = rows_T.icbrt(p)
        law = cp * p ** (1 / 3) * math.log(A / z)
        band_ops = CNT.weighted(); T_ops = rows_T.OPS.weighted()
        total = band_ops + T_ops + SMALL_OPS + 2 * DIRECT_ROWS
        rec = dict(k=k, p=p, gap=g, truth=truth, ok=(g == truth), queries=nq, walks=WALKS, band_vertices=VERTS,
                   T_vertices=rows_T.OPS.vert, T_segments=rows_T.OPS.seg, pair_counts=PAIRCNT, small_rows=SMALL_ROWS,
                   big_rows=BIG_ROWS, small_loop_ops=SMALL_OPS, direct_row_ops=2 * DIRECT_ROWS,
                   band_ops=band_ops, T_ops=T_ops, total_ops=total, T_share=T_ops / total,
                   band_vert_per_query_over_law=VERTS / nq / law, seconds=dt)
        print(json.dumps(rec)); sys.stdout.flush(); out.append(rec)
    json.dump(out, open(HERE + '/gaprun2_%s.json' % '_'.join(sys.argv[1:]), 'w'), indent=1)
