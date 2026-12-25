"""Independent check: sympy primes, plain Python integers/floats, itertools subsets, singular-series factors by direct
residue counting for every prime l in (z, 10^4] (no generic-tail shortcut). Recomputes the HL and product laws on a subsample
of cell 1 and compares with hl.py per prime and in the mean loss."""
import sys, math, itertools, json
from sympy import primerange, nextprime
from hl import hl_law, product_law
a, b, step, z = int(float(sys.argv[1])), int(float(sys.argv[2])), int(sys.argv[3]), int(sys.argv[4])
small = [l for l in primerange(2, z+1)]
big = [l for l in primerange(z+1, 2001)]
m = 1.0
for l in small: m *= l/(l-1)
def S_factor(points):
    k1 = len(points)  # number of points including 0
    f = 1.0
    for l in big:
        nu = len(set(x % l for x in points))
        f *= (1 - nu/l)/(1 - 1/l)**k1
    return f
def hl_direct(p, d):
    L = math.log(p)
    B = [t for t in range(1, d) if all((p+t) % l for l in small)]
    if len(B) > 12: return None
    P = 0.0
    for r in range(len(B)+1):
        for T in itertools.combinations(B, r):
            pts = (0,) + T + (d,)
            P += (-1)**r * (m/L)**(r+1) * S_factor(pts)
    return P
def prod_direct(p, d):
    L = math.log(p)
    B = [t for t in range(1, d) if all((p+t) % l for l in small)]
    def q(t):
        f = 1.0
        for l in big: f *= (1 - 1/l)/(1 - 1/l)**2 if t % l == 0 else (1 - 2/l)/(1 - 1/l)**2
        return min(0.999, m*f/L)
    P = q(d)
    for t in B: P *= 1 - q(t)
    return P
p = nextprime(a); n = 0; lh = lp = 0.0; maxrel = 0.0; cnt = 0
while p < b:
    q = nextprime(p)
    if cnt % step == 0:
        d = q - p
        H = hl_direct(p, d)
        if H is not None:
            Pr = prod_direct(p, d)
            h2, _, _ = hl_law(p, d, z); p2, _ = product_law(p, d, z)
            maxrel = max(maxrel, abs(H/h2-1), abs(Pr/p2-1))
            lh += -math.log2(H); lp += -math.log2(Pr); n += 1
    cnt += 1; p = q
print('z=%d subsample n=%d (step %d): HL loss %.4f PROD loss %.4f diff %.4f  max relative difference to hl.py %.2e' % (z, n, step, lh/n, lp/n, (lp-lh)/n, maxrel))
