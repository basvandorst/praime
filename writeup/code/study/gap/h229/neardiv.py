"""h229: the located points ARE the near-divisors of Y (idea 20 / Lemma E1 / idea 50).
Compare {t : ||P(t)|| < 1/M} (the polynomial's near-integer points, what the locator finds)
with {t : ||Y/(x0+t)|| < 1/M} (genuine near-divisors of Y), exactly, on real pieces."""
import json, math
from fractions import Fraction
from math import isqrt

def piece(Y, theta, d=2):
    x0 = int(round(Y ** theta)) + 1
    return x0, max(int((x0 ** (d + 2) / Y) ** (1.0 / (d + 1))), 4)

rows = []
for k, th in [(8, 0.42), (10, 0.42), (10, 0.5), (12, 0.5), (14, 0.5)]:
    Y = 10 ** k + 7
    x0, ell = piece(Y, th)
    A, B, C, q = Y, -Y * x0, Y * x0 * x0, x0 ** 3
    N, M = ell, max(isqrt(ell), 2)
    w = q // M
    poly, true_nd = set(), set()
    for t in range(N):
        if (A*t*t + B*t + C) % q < w or (A*t*t + B*t + C) % q > q - w:
            poly.add(t)
        r = Y % (x0 + t)                      # ||Y/(x0+t)|| via exact integer remainder
        if r * M < (x0 + t) or (x0 + t - r) * M < (x0 + t):
            true_nd.add(t)
    inter = poly & true_nd
    rows.append(dict(Y=Y, theta=th, x0=x0, ell=ell, M=M, n_poly=len(poly),
                     n_neardiv=len(true_nd), n_both=len(inter),
                     jaccard=len(inter) / max(len(poly | true_nd), 1),
                     frac_of_neardiv_found=len(inter) / max(len(true_nd), 1)))
    r = rows[-1]
    print(f"Y=1e{k}+7 th={th}: ell={ell} M={M} | poly={len(poly)} neardiv={len(true_nd)} "
          f"both={len(inter)} | overlap/neardiv={r['frac_of_neardiv_found']:.3f} "
          f"jaccard={r['jaccard']:.3f}", flush=True)
json.dump(rows, open("neardiv.json", "w"), indent=1)
