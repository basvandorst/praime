# Main-session cross-check of round 216's psi grid above the pi(1e9) anchor:
# increments psi(x_{j+1}) - psi(x_j) at two places, recomputed with sympy (plain integers), prime powers included.
import sys, math, numpy as np
from sympy import primerange, integer_nthroot, isprime
psi = np.load(sys.argv[1])
H = math.log(2)/1386; U0 = math.log(1e6)
x = np.exp(U0 + H*np.arange(len(psi)))
print("grid points", len(psi), "x[0] %.3f x[-1] %.6e" % (x[0], x[-1]))
def incr(a, b):                      # sum of Lambda(n) for a < n <= b, a, b real
    lo, hi = math.floor(a) + 1, math.floor(b)
    s = math.fsum(math.log(p) for p in primerange(lo, hi + 1)); npr = 0
    for k in range(2, 40):
        r0 = integer_nthroot(lo, k)[0]; r1 = integer_nthroot(hi, k)[0]
        for r in range(max(2, r0 - 1), r1 + 2):
            if lo <= r**k <= hi and isprime(r): s += math.log(r); npr += 1
    return s, npr
for target in (5e9, 2e10):
    j = int(np.searchsorted(x, target))
    s, npr = incr(x[j], x[j+1])
    d = psi[j+1] - psi[j]
    print("j %d  x_j %.3f  x_j+1 %.3f  grid increment %.6f  sympy %.6f  diff %+.2e  (prime powers in window: %d)" % (j, x[j], x[j+1], d, s, d - s, npr))
