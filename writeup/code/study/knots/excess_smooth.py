# Remainder of the pair law with SMOOTH prime weights w(p) = exp(-(t - tc)^2/(2 s^2)), t = log p/log P, versus the sharp cutoff (s = inf).
# M = (P^tc)^u so that the centre prime has the given u. Pair term exact: E_k[S_w^2 - sum_p w_p^2 1_{p not | k}]; kernel: -sum_{p != p'} w_p w_p' (pp')^{-1/2} K(sqrt(pp'/M)).
import sys, math, numpy as np; from sympy import primerange; from kern_m import build
K = build(4); P0 = int(sys.argv[1]); tc = float(sys.argv[2]); S = float(sys.argv[3]); us = [float(x) for x in sys.argv[4:]]
Q = np.array([p for p in primerange(5, P0 + 1) if p % 4 == 1]); P = max(primerange(3, P0 + 1)); N = len(Q)
t = np.log(Q) / math.log(P); wgt = np.exp(-(t - tc) ** 2 / (2 * S * S)) if S < 100 else np.ones(N)
tabs = {int(p): (-np.ones(int(p), dtype=np.int8)) for p in Q}
for p, tt in tabs.items(): tt[0] = 0; tt[(np.arange(1, p) ** 2) % p] = 1
D = np.outer(Q.astype(float), Q.astype(float)); WW = np.outer(wgt, wgt); np.fill_diagonal(D, 0.0); m = D > 0; Dm = D[m]; WWm = WW[m]
W2 = (wgt * Q ** -0.5).sum() ** 2 - (wgt ** 2 / Q).sum(); Pc = P ** tc
print('P = %d N = %d tc = %.2f s = %s: centre prime %.0f, effective weight count sum w = %.1f, W_w^2 = %.3f' % (P, N, tc, S, Pc, wgt.sum(), W2))
for u in us:
    M = Pc ** u; KMAX = int(7.5 * M) + 1; acc = np.zeros(4); SEG = 400_000
    for lo in range(1, KMAX + 1, SEG):
        hi = min(lo + SEG, KMAX + 1); k = np.arange(lo, hi); sq = np.ones(hi - lo, dtype=bool)
        for d in range(2, int(math.isqrt(hi)) + 1): sq[(-lo) % (d * d)::d * d] = False
        k = k[sq & (k % 2 == 1)]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); Sw = np.zeros(len(k)); Nk = np.zeros(len(k))
        for i, p in enumerate(Q):
            v = tabs[int(p)][k % p].astype(float); Sw += wgt[i] * v; Nk += wgt[i] ** 2 * (v != 0)
        T = Sw * Sw - Nk; acc += [w.sum(), (w * Sw * Sw).sum(), (w * Nk).sum(), (w * w * T * T).sum()]
    exact = (acc[1] - acc[2]) / acc[0]; se = math.sqrt(acc[3]) / acc[0]; kern = -(WWm * Dm ** -0.5 * K['Ks'](np.sqrt(Dm / M))).sum()
    print('  u = %.2f (M = %.0f): exact %+9.4f kernel %+9.4f remainder %+8.4f = %+.4f kernel units, %+.2f %% of kernel   s.e. %.4f kernel units' % (u, M, exact, kern, exact - kern, (exact - kern) / W2, 100 * (exact - kern) / kern, se / W2), flush=True)
