# Three-point coherence test on the dual side: C_{p0}(L) = sum_{l <= L, l non-square} (l/p0) [S(l)^2 - P1(l)],  S(l) = sum_{p <= P, p != p0} (l/p) p^{-1/2}, P1 = sum 1/p over p not | l.
# Controls: the same with (l/q) for primes q > P (q = 5003, 5009, 5011) in place of (l/p0).  P = 4999.  Coherent signal shows as |C| >> controls and growing with L.
import math, numpy as np; from sympy import primerange
P = 4999; L = 2_000_000; Q = list(primerange(3, P + 1)); l = np.arange(1, L + 1)
def leg(p):
    t = -np.ones(p, dtype=np.int8); t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1; return t[l % p].astype(np.float32)
issq = np.zeros(L + 1, dtype=bool); issq[np.arange(1, int(math.isqrt(L)) + 1) ** 2] = True; ns = ~issq[1:]
S = np.zeros(L, dtype=np.float64); P1 = np.zeros(L, dtype=np.float64); per = {}
for p in Q:
    v = leg(p); per[p] = v if p in (3, 5, 7, 11) else None; S += v / math.sqrt(p); P1 += (v != 0) / p
T = (S * S - P1) * ns
print('P = %d, L = %d: T(l) = S^2 - P1 over non-squares: mean %.4f, sd %.4f' % (P, L, T[ns].mean(), T[ns].std()))
for name, p in [('p0 = 3', 3), ('p0 = 5', 5), ('p0 = 7', 7), ('p0 = 11', 11), ('control q = 5003', 5003), ('control q = 5009', 5009), ('control q = 5011', 5011)]:
    v = per[p] if p in per else leg(p)
    if p in per:   # remove p0 from S: S_without = S - v/sqrt(p); P1_without = P1 - (v != 0)/p
        Sw = S - v / math.sqrt(p); P1w = P1 - (v != 0) / p; Tw = (Sw * Sw - P1w) * ns
    else: Tw = T
    cum = np.cumsum(v * Tw)
    print('   %-17s: C(L) at L = 1e3 %+8.1f | 1e4 %+8.1f | 1e5 %+8.1f | 1e6 %+8.1f | 2e6 %+8.1f   (sqrt(L) scale: %.0f)' % (name, cum[999], cum[9999], cum[99999], cum[999999], cum[-1], math.sqrt(L)), flush=True)
