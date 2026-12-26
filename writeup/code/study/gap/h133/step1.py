# gapH133 step 1: parametrisation of the local vertex functional.
# Exact: L_x = 1 iff b+(x) is a strict vertex of the lower hull of {b+(x')}, |x'-x| <= W(x) (Lemma A, h129).
# Approximation: heights floor(alpha - k*beta' + k^2*gamma) (second-order Taylor of Y/(x+k) minus the affine part),
# alpha = {Y/x}, beta' = {Y/x^2}, gamma = Y/x^3.  Mismatch rate per x-octave; prediction: fraction ~ x^2/Y.
import math, json, sys
Y = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**8
z = int(round(Y ** (1 / 3))); A = math.isqrt(Y)

def strict_vertex(ys, i0):
    # ys: list of integer heights at consecutive x; is index i0 a strict vertex of the lower hull?
    y0 = ys[i0]
    ln, ld = None, None  # max slope from left: (y0 - y_k)/(i0 - k)
    for k in range(i0 - 1, -1, -1):
        n, d = y0 - ys[k], i0 - k
        if ln is None or n * ld > ln * d: ln, ld = n, d
    rn, rd = None, None  # min slope to right: (y_k - y0)/(k - i0)
    for k in range(i0 + 1, len(ys)):
        n, d = ys[k] - y0, k - i0
        if rn is None or n * rd < rn * d: rn, rd = n, d
    if ln is None or rn is None: return None
    return ln * rd < rn * ld

res = {}
mism = {}; tot = {}; mism_cubic = {}
for x in range(z + 1, A + 1):
    R = 2 * x ** 1.5 / math.sqrt(Y)
    W = int(1.5 * R) + 3
    lo = max(z + 1, x - W); hi = min(A, x + W)
    if x - lo < W or hi - x < W:  # too close to the band end: local set truncated, skip
        continue
    ks = range(lo - x, hi - x + 1)
    exact = [Y // (x + k) + 1 for k in ks]
    alpha = (Y % x) / x; beta = Y / x / x; bp = beta - math.floor(beta); gamma = Y / x ** 3
    approx = [math.floor(alpha - k * bp + k * k * gamma) for k in ks]
    delta = Y / x ** 4
    approx3 = [math.floor(alpha - k * bp + k * k * gamma - k ** 3 * delta) for k in ks]
    i0 = x - lo
    e = strict_vertex(exact, i0); a = strict_vertex(approx, i0); a3 = strict_vertex(approx3, i0)
    o = int(math.log2(x / z))
    tot[o] = tot.get(o, 0) + 1
    mism[o] = mism.get(o, 0) + (e != a)
    mism_cubic[o] = mism_cubic.get(o, 0) + (e != a3)
for o in sorted(tot):
    X = z * 2 ** o
    res[o] = dict(X=X, n=tot[o], mismatch2=mism[o], rate2=mism[o] / tot[o], mismatch3=mism_cubic[o],
                  rate3=mism_cubic[o] / tot[o], X2_over_Y=X * X / Y)
    print(f"octave {o}: X={X} n={tot[o]} mismatch(2nd order)={mism[o]} rate={mism[o]/tot[o]:.4f} "
          f"mismatch(3rd order)={mism_cubic[o]} rate={mism_cubic[o]/tot[o]:.4f}  X^2/Y={X*X/Y:.4f}")
json.dump(dict(Y=Y, z=z, A=A, octaves=res), open(f"step1_{Y}.json", "w"), indent=1)
