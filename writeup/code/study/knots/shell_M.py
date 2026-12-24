# Pair term of a fixed shell of primes p, p' in (X1, X2] (1 mod 4) as a function of M: exact (k-side) vs kernel, with s.e.
import sys, math, numpy as np; from sympy import primerange; from kern_m import build
K = build(4); X1 = int(sys.argv[1]); X2 = int(sys.argv[2]); Ms = [float(x) for x in sys.argv[3:]]
Q = np.array([p for p in primerange(X1 + 1, X2 + 1) if p % 4 == 1]); N = len(Q)
tabs = {int(p): (-np.ones(int(p), dtype=np.int8)) for p in Q}
for p, tt in tabs.items(): tt[0] = 0; tt[(np.arange(1, p) ** 2) % p] = 1
D = np.outer(Q.astype(float), Q.astype(float)); np.fill_diagonal(D, 0.0); Dm = D[D > 0]; W2 = (Q ** -0.5).sum() ** 2 - (1 / Q).sum()
print('shell (%d, %d]: %d primes, W^2 = %.3f' % (X1, X2, N, W2))
for M in Ms:
    KMAX = int(7.5 * M) + 1; acc = np.zeros(3); SEG = 400_000
    for lo in range(1, KMAX + 1, SEG):
        hi = min(lo + SEG, KMAX + 1); k = np.arange(lo, hi); sq = np.ones(hi - lo, dtype=bool)
        for d in range(2, int(math.isqrt(hi)) + 1): sq[(-lo) % (d * d)::d * d] = False
        k = k[sq & (k % 2 == 1)]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); S = np.zeros(len(k)); Nk = np.zeros(len(k))
        for p in Q: v = tabs[int(p)][k % p].astype(float); S += v; Nk += (v != 0)
        T = S * S - Nk; acc += [w.sum(), (w * T).sum(), (w * w * T * T).sum()]
    exact = acc[1] / acc[0]; se = math.sqrt(acc[2]) / acc[0]; J = np.sqrt(Dm / M); kern = -(Dm ** -0.5 * K['Ks'](J)).sum()
    print('  M = %8.0f (J from %6.1f to %6.1f, p/M from %.2f to %.2f): exact %+9.3f +- %6.3f   kernel %+9.3f   rem %+8.3f = %+.4f +- %.4f kernel units' % (M, J.min(), J.max(), X1 / M, X2 / M, exact, se, kern, exact - kern, (exact - kern) / W2, se / W2), flush=True)
