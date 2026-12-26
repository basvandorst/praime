# gapH136 item 1: own re-implementation of the exact vertex-local facts (right edge = argmax p'/q; identity a^2 = n^2 W^2 - 4 n eps; chord position u).
import sys, math
from math import gcd
from fractions import Fraction
from common import hull_edges
for Y in [int(float(a)) for a in sys.argv[1:]]:
    Y1 = Y + 1
    hull, edges = hull_edges(Y)
    A = math.isqrt(Y)
    bad_arg = bad_id = bad_equiv = bad_u = aneg = 0; maxu = 0.0
    for i in range(len(hull) - 1):
        xi, yi = hull[i]; eps = xi * yi - Y1
        qe, pe, ke, _ = edges[i]
        # argmax over ALL q up to A - xi (exact rationals), direction with largest slope p'/q such that (xi+q)(yi-p') >= Y1
        best = Fraction(0); bq = None
        for q in range(1, A - xi + 1):
            pm = (q * yi + eps) // (xi + q)
            if pm >= 1 and Fraction(pm, q) > best: best = Fraction(pm, q); bq = q
        if bq is None or (best.denominator, best.numerator) != (qe, pe): bad_arg += 1
        for (q, p) in ((qe, pe), (qe, pe + 1), (qe + 1, pe)):
            n = q * p; a = q * yi - p * xi
            delta = p * xi + q * yi - 2 * math.sqrt(n * Y1)
            lam = 2 * n ** 1.5 / math.sqrt(Y1)
            W2 = 8 * delta / lam + (delta / n) ** 2        # = ((p xi + q yi)^2 - 4 n Y1)/n^2 algebraically
            lhs = a * a; rhs = n * n * W2 - 4 * n * eps
            if abs(lhs - rhs) > 1e-6 * max(1.0, abs(lhs)): bad_id += 1
            inreg = (xi + q) * (yi - p) >= Y1
            if (a >= n - eps) != inreg: bad_equiv += 1
            if (q, p) == (qe, pe):
                if a < 0: aneg += 1
                u = (p * xi - q * yi) / (2 * n); upred = -math.sqrt(max(W2 / 4 - eps / n, 0.0))
                maxu = max(maxu, abs(u - upred))
                if abs(u - upred) > 1e-6: bad_u += 1
    print(f"Y={Y}: vertices {len(hull)-1}; argmax!=edge {bad_arg}; identity fails {bad_id}; equivalence fails {bad_equiv}; a<0 at edge {aneg}; u-formula fails {bad_u} (max err {maxu:.2e})")
