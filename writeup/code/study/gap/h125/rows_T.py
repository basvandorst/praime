#!/usr/bin/env python3
"""gapH125: the C locator's row treatment in Python.

Rows of the parity law (GAP_25DEC.md section 32):
   PP(p, p+h] = sum_{s squarefree} [D_half(floor((p+h)/s^2)) - D_half(floor(p/s^2))]  (mod 2).
A row s contributes iff floor((p+h)/s^2) != floor(p/s^2), i.e. iff some multiple of s^2 lies in (p, p+h].
Small rows s <= R = floor(x^(1/4)) (x = p+h): direct loop, cost R.
Big rows s > R: their number of pairs  C = #{(s, m): R < s <= sqrt(x), s^2 m in (p, x]} = T(x, R+1, sqrt x) - T(p, R+1, sqrt p),
with T(N, r1, r2) = sum_{r=r1}^{r2} floor(N / r^2), a lattice count under the convex curve y = N / r^2, computed by an
accelerated hull walk (Stern-Brocot descent with runs found by doubling + bisection on exact integer tests, as in
h82/winpar.c hull_count).  If C > 0 the surviving s are located by bisection on s-ranges, one pair-count difference per step.

Hull walk for a decreasing convex f on [x_lo, x_hi] (ported from winpar.c):
   inside(x, y)  <=>  y <= f(x)          (exact integer test)
   steeper(x, dx, dy)  <=>  |f'(x)| > dy/dx   (exact integer test)
   KIND 1: f(x) = Y/x^2:  inside: y x^2 <= Y;  steeper: 2 Y dx > dy x^3
   KIND 2: f(x) = sqrt(Y/x) (the inverse branch, x = the y-coordinate of KIND 1): inside: y^2 x <= Y; steeper: Y dx^2 > 4 dy^2 x^3
The walk starts at x_hi, moves left along the lower hull of (x, floor(f(x)) + 1) and adds the lattice points strictly below
each hull edge (the region above a convex curve is convex, so its integer hull holds no lattice point under the curve).
Runs: when the mediant of the Stern-Brocot bracket is inside and the curve is still steeper than it, the run
lo + k*hi is extended by doubling then bisection on OK(k) = inside and not steeper (monotone along the run by convexity).
"""
import math

class Ops:
    def __init__(self):
        self.inside = 0; self.steeper = 0; self.seg = 0; self.vert = 0; self.unit = 0; self.direct = 0
    def weighted(self):
        # inside / steeper: ~6 integer operations each; segment: 6; direct column: 2
        return 6 * self.inside + 6 * self.steeper + 6 * self.seg + 2 * self.direct
    def add(self, o):
        for k in ('inside', 'steeper', 'seg', 'vert', 'unit', 'direct'):
            setattr(self, k, getattr(self, k) + getattr(o, k))

OPS = Ops()

def hull_count(Y, kind, x_lo, x_hi):
    """sum_{x=x_lo}^{x_hi} floor(f(x)), f = Y/x^2 (kind 1) or isqrt(Y/x) (kind 2)."""
    if x_hi < x_lo:
        return 0
    if kind == 1:
        fl = lambda x: Y // (x * x)
        def inside(x, y):
            OPS.inside += 1
            return y * x * x <= Y
        def steeper(x, dx, dy):
            OPS.steeper += 1
            return 2 * Y * dx > dy * x ** 3
    else:
        fl = lambda x: math.isqrt(Y // x)
        def inside(x, y):
            OPS.inside += 1
            return y * y * x <= Y
        def steeper(x, dx, dy):
            OPS.steeper += 1
            return Y * dx * dx > 4 * dy * dy * x ** 3
    x = x_hi; y = fl(x) + 1
    total = 0
    lodx, lody = 1, 0
    stack = [(0, 1)]
    lastd = None
    while x > x_lo:
        if not inside(x - 1, y):
            total += y - 1; x -= 1; OPS.unit += 1
            continue
        while inside(x - stack[-1][0], y + stack[-1][1]):
            lodx, lody = stack.pop()
        while True:
            hdx, hdy = stack[-1]
            mdx, mdy = lodx + hdx, lody + hdy
            if mdx > x - x_lo:
                break
            if not inside(x - mdx, y + mdy):
                stack.append((mdx, mdy))
            else:
                if steeper(x - mdx, mdx, mdy):
                    break
                def OK(kk):
                    ddx = lodx + kk * hdx; ddy = lody + kk * hdy
                    return ddx <= x - x_lo and inside(x - ddx, y + ddy) and not steeper(x - ddx, ddx, ddy)
                k = 1
                while OK(2 * k):
                    k *= 2
                a, b = k, 2 * k
                while b - a > 1:
                    mid = (a + b) // 2
                    if OK(mid): a = mid
                    else: b = mid
                lodx += a * hdx; lody += a * hdy
        hdx, hdy = stack[-1]
        if hdx == 0 or hdx > x - x_lo:
            break
        total += hdx * (y - 1) + (hdx - 1) * (hdy + 1) // 2
        x -= hdx; y += hdy; OPS.seg += 1
        if (hdx, hdy) != lastd:
            OPS.vert += 1; lastd = (hdx, hdy)
    for c in range(x_lo, x + 1):
        total += fl(c)
    OPS.direct += x - x_lo + 1
    return total

def icbrt(n):
    r = int(round(n ** (1 / 3)))
    while r ** 3 > n: r -= 1
    while (r + 1) ** 3 <= n: r += 1
    return r

def T(Y, r1, r2):
    """sum_{r=r1}^{r2} floor(Y / r^2), as winpar.c: walk in r up to rs = cbrt(2Y) (slope 1), then in the y-direction."""
    if r2 < r1:
        return 0
    rs = icbrt(2 * Y)
    tot = 0
    re = min(r2, rs)
    if re >= r1:
        tot += hull_count(Y, 1, r1, re)
    r0 = max(r1 - 1, rs)
    if r2 > r0:
        bc = Y // (r2 * r2)
        B = Y // ((r0 + 1) * (r0 + 1))
        tot += bc * (r2 - r0)
        if B > bc:
            tot += hull_count(Y, 2, bc + 1, B) - (B - bc) * r0
    return tot

def T_direct(Y, r1, r2):
    return sum(Y // (r * r) for r in range(r1, r2 + 1))

if __name__ == '__main__':
    import random, sys, time
    random.seed(1)
    bad = 0; n = 0
    for N0 in (10 ** 6, 10 ** 8):
        for _ in range(20):
            N = N0 + random.randrange(N0)
            R = int(round(N ** 0.25)); S = math.isqrt(N)
            r1 = random.choice([1, R + 1, R + 1, 2])
            r2 = random.choice([S, S, R, icbrt(2 * N), icbrt(2 * N) + 5])
            if r2 < r1: r2 = S
            a = T(N, r1, r2); b = T_direct(N, r1, r2)
            n += 1; bad += (a != b)
            if a != b: print('MISMATCH', N, r1, r2, a, b)
    print('T checks: %d/%d agree' % (n - bad, n))
    for N in (10 ** 10, 10 ** 12, 10 ** 14):
        OPS.__init__(); t = time.time(); R = int(round(N ** 0.25))
        v = T(N, R + 1, math.isqrt(N)); dt = time.time() - t
        print('N=%g R=%d T=%d vert=%d seg=%d unit=%d direct=%d wops=%d  wops/N^(1/4)=%.1f  %.2fs' % (
            N, R, v, OPS.vert, OPS.seg, OPS.unit, OPS.direct, OPS.weighted(), OPS.weighted() / N ** 0.25, dt))
