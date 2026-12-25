"""Part 2 (computed, after registration): mismatch rows of the linearised SHELL indicator.
Exact: [1 <= (-p) mod a <= h]; linear: floor(l_{p+h}(a)) - floor(l_p(a)) with l_Y the tangent of Y/a at the block centre a0.
Derived law (fractional parts of l_p equidistributed): mismatch probability at row a = 2 min(eps(a), h/a), eps = p (a-a0)^2/(a a0^2),
valid while eps < 1 (L < x^(1/4)); so mismatches per block = sum_j 2 min(kappa j^2, h/a), and the mismatches are the
rows where exactly one of the two indicators fires: the shell rows missed by the line plus the false shell rows of the line."""
import sys, json
from math import isqrt
import gmpy2
for x0 in [int(float(s)) for s in sys.argv[1].split(",")]:
    p = int(gmpy2.next_prime(x0)); A = isqrt(p + 1000); z = int(round(p ** 0.41)); x16 = p ** (1 / 6); x14 = p ** 0.25
    for h in (20, 1000):
        res = dict(x0=x0, h=h)
        for name, L in (("x16", int(x16)), ("4x16", int(4 * x16)), ("x14/2", int(x14 / 2))):
            nb = 300; step = (A - z - L) / nb; mism = 0; pred = 0.0; shell = 0; miss = 0; false = 0; linear_count = 0
            for k in range(nb):
                a0 = z + L // 2 + int(k * step)
                for a in range(a0 - L // 2, a0 - L // 2 + L):
                    ex = 1 if 1 <= (-p) % a <= h else 0
                    li = ((p + h) * (2 * a0 - a)) // (a0 * a0) - (p * (2 * a0 - a)) // (a0 * a0)
                    shell += ex; linear_count += li
                    if ex != li:
                        mism += 1
                        if ex: miss += 1
                        else: false += 1
                    eps = p * (a - a0) ** 2 / (a * a0 * a0)
                    pred += 2 * min(eps, h / a)
            res[name] = dict(L=L, shell=shell, linear_count=linear_count, mismatch=mism, missed=miss, false=false, pred=round(pred, 1), ratio=round(mism / pred, 3))
        print(json.dumps(res)); sys.stdout.flush()
