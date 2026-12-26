# gapH151: band-divisor arithmetic over ALL n <= N (n without band divisors included), with primitivity, for the five scales.
# d_band(n) = #{q | n : q <= n/q < S q, gcd(q, n/q) = 1}, S = Y^0.18 (slope range), ell = (1/2) ln S = 0.09 ln Y.
import math, numpy as np
from math import gcd
for Y in (1e8, 1e9, 1e10, 1e11, 1e12):
    T = Y ** (1/6); S = Y ** 0.18; ell = 0.09 * math.log(Y); N = int(0.4 * T * T); Nmax = int((8 * math.sqrt(Y) / 2) ** (2/3))
    for name, NN in (("n<=0.4T^2", N), ("n<=n_max(lam<=8)", Nmax)):
        d = np.zeros(NN + 1, dtype=np.int64)
        for q in range(1, int(math.isqrt(NN)) + 1):
            for p in range(q, min(NN // q, int(S * q)) + 1):
                if p < S * q and gcd(q, p) == 1: d[q * p] += 1
        d = d[1:]
        Ed = d.mean(); Ed2 = (d ** 2).mean()
        lnq = 0.5 * math.log(max(NN / S, 1.0))     # ln q_min at the top of the range
        print(f"Y={Y:.0e} T={T:6.2f} ell={ell:.4f} {name:18s} N={NN:6d}: E d={Ed:.4f} (6/pi^2 ell={6/math.pi**2*ell:.4f}, ell={ell:.4f}); E d^2={Ed2:.4f}; E d^2/(ell E d)={Ed2/(ell*Ed):.4f}; E d^2/E d={Ed2/Ed:.4f}; (6/pi^2) ell^2 ln q_min={6/math.pi**2*ell*ell*lnq:.4f}; frac n with d>=1: {(d>0).mean():.3f}; count {d.sum()}")
