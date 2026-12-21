"""Quartics f(n) = N(n - alpha) for alpha in the ring of integers of Q(sqrt a, sqrt b) (a = b = 1 mod 4, coprime),
alpha = c1 (1+sqrt a)/2 + c2 (1+sqrt b)/2 + c3 (1+sqrt a)(1+sqrt b)/4, then g(m) = f(s m + t).
Longest run of consecutive m with |g(m)| prime and distinct. usage: biq_poly.py NFIELDS K"""
import sys, json, itertools, time, math
import sympy as sp, gmpy2
NF = int(sys.argv[1]); K = int(sys.argv[2])
y, P, Q, R = sp.symbols('y P Q R')
# prod over s1, s2 of (y - s1 P - s2 Q - s1 s2 R); P = A1 sqrt a, Q = A2 sqrt b, R = A3 sqrt(ab)
F = sp.expand(sp.prod([(y - s1 * P - s2 * Q - s1 * s2 * R) for s1 in (1, -1) for s2 in (1, -1)]))
print(F)
fields = json.load(open('biq_fields.json'))[:NF]
best = []
t0 = time.time()
for least, a, b in fields:
    sa, sb = math.sqrt(a), math.sqrt(b)
    for c1, c2, c3 in itertools.product(range(-K, K + 1), repeat=3):
        A0, A1, A2, A3 = 2 * c1 + 2 * c2 + c3, 2 * c1 + c3, 2 * c2 + c3, c3
        if A1 == 0 or A2 == 0: continue
        # F(y) with P^2 = A1^2 a, Q^2 = A2^2 b, R^2 = A3^2 a b, PQR = A1 A2 A3 a b
        P2, Q2, R2, PQR = A1 * A1 * a, A2 * A2 * b, A3 * A3 * a * b, A1 * A2 * A3 * a * b
        # coefficients from the expansion: y^4 - 2(P2+Q2+R2) y^2 - 8 PQR y + (P2^2+Q2^2+R2^2 - 2P2Q2 - 2P2R2 - 2Q2R2)
        c_2 = -2 * (P2 + Q2 + R2); c_1 = -8 * PQR; c_0 = P2 * P2 + Q2 * Q2 + R2 * R2 - 2 * (P2 * Q2 + P2 * R2 + Q2 * R2)
        roots = [(A0 + s1 * A1 * sa + s2 * A2 * sb + s1 * s2 * A3 * math.sqrt(a * b)) / 4 for s1 in (1, -1) for s2 in (1, -1)]
        lo, hi = min(roots), max(roots)
        if hi - lo > 260: continue
        for s, t in ([(1, 0)] if A3 else []) + [(3, 1), (3, 2)]:
            mlo = int((lo - 40 * s) // s) - 1; mhi = int((hi + 40 * s) // s) + 1
            run = 0; seen = {}; start = mlo; bl = 0; bstart = None; vals = []
            for m in range(mlo, mhi + 1):
                n = s * m + t; yy = 4 * n - A0
                Fv = yy ** 4 + c_2 * yy * yy + c_1 * yy + c_0
                assert Fv % 256 == 0
                v = abs(Fv // 256)
                if v > 1 and gmpy2.is_prime(v):
                    if v in seen and seen[v] >= start: start = seen[v] + 1
                    seen[v] = m
                    if m - start + 1 > bl: bl = m - start + 1; bstart = start
                else:
                    start = m + 1
            if bl >= 30:
                best.append((bl, a, b, c1, c2, c3, s, t, bstart))
    best.sort(reverse=True)
    print(least, a, b, 'top', best[:3], round(time.time() - t0), 's', flush=True)
json.dump(best[:200], open('biq_best.json', 'w'))
