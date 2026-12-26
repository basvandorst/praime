# gapH134 item 1: Lemma 1 mismatch with EXACT integer arithmetic (no floating point in the second-order floors).
# exact L_x: strict vertex of b+(x) among the points within W = 1.5 R + 3, R = 2 x^{3/2}/sqrt(Y) (h129 Lemma A).
# model: heights floor( ((Y mod x) x^2 - k (Y mod x^2) x + k^2 Y) / x^3 ) = floor(alpha - k beta' + k^2 gamma), exact rationals.
import math, sys, json
Y = int(float(sys.argv[1])); blocks = [tuple(map(float, b.split(':'))) for b in sys.argv[2:]]
z = int(round(Y ** (1 / 3))); A = math.isqrt(Y)

def strict_vertex(ys, i0):
    y0 = ys[i0]; ln = ld = rn = rd = None
    for k in range(i0 - 1, -1, -1):
        n, d = y0 - ys[k], i0 - k
        if ln is None or n * ld > ln * d: ln, ld = n, d
    for k in range(i0 + 1, len(ys)):
        n, d = ys[k] - y0, k - i0
        if rn is None or n * rd < rn * d: rn, rd = n, d
    return ln * rd < rn * ld

out = {}
for (lo_b, hi_b) in blocks:
    lo_b = int(lo_b); hi_b = int(hi_b)
    n = m2 = m3 = 0; bad = []
    for x in range(max(lo_b, z + 1), min(hi_b, A) + 1):
        R = 2 * x ** 1.5 / math.sqrt(Y); W = int(1.5 * R) + 3
        if x - W <= z or x + W > A: continue
        ks = range(-W, W + 1)
        exact = [Y // (x + k) + 1 for k in ks]
        r1 = Y % x; r2 = Y % (x * x); x3 = x ** 3
        approx = [(r1 * x * x - k * r2 * x + k * k * Y) // x3 for k in ks]
        # third order: - k^3 Y / x^4
        x4 = x3 * x
        approx3 = [(r1 * x * x * x - k * r2 * x * x + k * k * Y * x - k ** 3 * Y) // x4 for k in ks]
        e = strict_vertex(exact, W); a = strict_vertex(approx, W); a3 = strict_vertex(approx3, W)
        n += 1; m2 += (e != a); m3 += (e != a3)
        if e != a and len(bad) < 5: bad.append(x)
    X = lo_b
    out[f"{lo_b}-{hi_b}"] = dict(n=n, mism2=m2, mism3=m3, X2_over_Y=X * X / Y, examples=bad)
    print(f"Y={Y} block [{lo_b},{hi_b}]: n={n} mismatch(2nd)={m2} rate={m2/max(n,1):.5f} mismatch(3rd)={m3} X^2/Y={X*X/Y:.4f} ex={bad}")
json.dump(out, open(f"lemma1_{Y}.json", "w"), indent=1)
