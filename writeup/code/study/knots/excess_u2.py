# Remainder of the pair variance law as a function of u and P (primes 1 mod 4, window Phi_4, all odd squarefree k): R = (exact pair term - kernel law) in kernel units (divided by -W^2... we report both).
import sys, math, numpy as np; from sympy import primerange; from kern_m import build
K = build(4)
def run(P0, us):
    Q = np.array([p for p in primerange(5, P0 + 1) if p % 4 == 1]); P = max(primerange(3, P0 + 1)); N = len(Q)
    tabs = {int(p): (-np.ones(int(p), dtype=np.int8)) for p in Q}
    for p, t in tabs.items(): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
    D = np.outer(Q.astype(float), Q.astype(float)); np.fill_diagonal(D, 0.0); Dm = D[D > 0]; W2 = (Q ** -0.5).sum() ** 2 - (1 / Q).sum()
    for u in us:
        M = P ** u; KMAX = int(7.5 * M) + 1; acc = np.zeros(4); SEG = 400_000
        for lo in range(1, KMAX + 1, SEG):
            hi = min(lo + SEG, KMAX + 1); k = np.arange(lo, hi); sq = np.ones(hi - lo, dtype=bool)
            for d in range(2, int(math.isqrt(hi)) + 1): sq[(-lo) % (d * d)::d * d] = False
            k = k[sq & (k % 2 == 1)]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); S = np.zeros(len(k)); Nk = np.zeros(len(k))
            for p in Q:
                v = tabs[int(p)][k % p].astype(float); S += v; Nk += (v != 0)
            T = S * S - Nk; acc += [w.sum(), (w * S * S).sum(), (w * Nk).sum(), (w * w * T * T).sum()]
        exact = (acc[1] - acc[2]) / acc[0]; se = math.sqrt(acc[3]) / acc[0]; kern = -(Dm ** -0.5 * K['Ks'](np.sqrt(Dm / M))).sum()
        print('P = %4d N = %3d u = %.2f: exact pair term %+9.4f kernel %+9.4f  remainder %+8.4f  = %+.4f kernel units (/W^2), %+.3f %% of kernel   s.e. %.4f kernel units' % (P, N, u, exact, kern, exact - kern, (exact - kern) / W2, 100 * (exact - kern) / kern, se / W2), flush=True)
import sys
for arg in sys.argv[1:]:
    P0, us = arg.split(':'); run(int(P0), [float(x) for x in us.split(',')])
