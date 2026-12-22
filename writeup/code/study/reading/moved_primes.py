# Out-of-box 1, first pass: fake primes p' in [p_n, p_{n+1}) (every prime moved by a random fraction of its gap).
# zeta'(s) = prod (1 - p'^-s)^-1 = zeta(s) * F(s),  F(s) = prod (1 - p^-s)/(1 - p'^-s).
# Claim: F converges absolutely and is nonzero for Re s > 0, so zeta' has exactly the zeros of zeta in the strip.
import numpy as np
N = 20_000_000
s = np.ones(N+1, bool); s[:2] = False
for i in range(2, int(N**0.5)+1):
    if s[i]: s[i*i::i] = False
p = np.nonzero(s)[0].astype(float)
rng = np.random.default_rng(1)
gap = np.diff(p); p = p[:-1]
pf = p + rng.random(len(p))*gap          # moved primes, none an integer
gam = [14.134725141734693, 21.022039638771555, 25.010857580145688, 101.31785100573139, 1000.0]  # last one: not a zero
for g in gam:
    sc = 0.5 + 1j*g
    terms = np.log1p(-p**(-sc)) - np.log1p(-pf**(-sc))
    cs = np.cumsum(terms)
    print("t = %9.4f  log F partial sums at P = 1e4, 1e5, 1e6, 2e7:" % g,
          " ".join("%+.5f%+.5fi" % (cs[np.searchsorted(p, P)-1].real, cs[np.searchsorted(p, P)-1].imag) for P in (1e4, 1e5, 1e6, 2e7)),
          " |F| = %.5f" % abs(np.exp(cs[-1])))
print("sum |term| at Re s = 1/2 up to 2e7: %.4f ; tail bound ~ sum ln p * p^-1.5 beyond P ~ 2 P^-1/2 = %.1e" % (np.sum(np.abs(np.log1p(-p**(-0.5-14.13j)) - np.log1p(-pf**(-0.5-14.13j)))), 2/np.sqrt(N)))
