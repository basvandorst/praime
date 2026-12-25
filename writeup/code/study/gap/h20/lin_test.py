"""Part 2: the linearised block.  On a block of L consecutive rows centred at a0 replace f(a) = p/a by its
tangent l(a) = p(2 a0 - a)/a0^2 (exact rational).  The linear floor sum is O(log L) by Euclid; it is exact
on the block iff floor(l(a)) = floor(p/a) for every row.  Heuristic law: the curve lies eps(a) = kappa (a-a0)^2
above the tangent, kappa = p/a0^3, and a row is wrong with probability eps(a) (fractional parts equidistributed),
so mean wrong rows per block = sum_j min(kappa j^2, 1) (= kappa L^3/12 while kappa L^2 < 4).  Measured over blocks spread across the band (z, A]."""
import sys, json
from math import isqrt
import gmpy2

def run(x0, h, cs=(0.5, 1, 2, 4), nblocks=400):
    p = int(gmpy2.next_prime(x0)); A = isqrt(p + h); z = int(round(p ** 0.41))
    x16 = p ** (1 / 6)
    res = dict(x0=x0, p=p, z=z, A=A)
    for c in cs:
        L = int(round(c * x16)); wrong = 0; pred = 0.0; exact_blocks = 0; shellmiss = 0
        step = (A - z - L) / nblocks
        for k in range(nblocks):
            a0 = z + L // 2 + int(k * step)
            kappa = p / a0 ** 3
            pred += sum(min(kappa * (a - a0) ** 2, 1.0) for a in range(a0 - L // 2, a0 - L // 2 + L))
            w = 0
            for a in range(a0 - L // 2, a0 - L // 2 + L):
                if (p * (2 * a0 - a)) // (a0 * a0) != p // a:
                    w += 1
                    if 1 <= (-p) % a <= h: shellmiss += 1
            wrong += w; exact_blocks += (w == 0)
        res["L=%g x16" % c] = dict(L=L, blocks=nblocks, wrong=wrong, pred=round(pred, 1),
                                   ratio=round(wrong / pred, 3), exact_frac=round(exact_blocks / nblocks, 3))
    print(json.dumps(res)); sys.stdout.flush()

if __name__ == "__main__":
    for x0 in [int(float(s)) for s in sys.argv[1].split(",")]:
        run(x0, int(sys.argv[2]))
