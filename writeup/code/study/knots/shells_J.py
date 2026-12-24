# Pair term by cumulative prime cutoff X = sqrt(M) * Jc (so that pairs p, p' <= X have J <= Jc): exact vs kernel, with s.e.
import sys, math, numpy as np; from sympy import primerange; from kern_m import build
K = build(4); P0 = int(sys.argv[1]); u = float(sys.argv[2]); tc = float(sys.argv[3]); S = float(sys.argv[4]); Jcs = [float(x) for x in sys.argv[5:]]
Q = np.array([p for p in primerange(5, P0 + 1) if p % 4 == 1]); P = max(primerange(3, P0 + 1)); N = len(Q)
t = np.log(Q) / math.log(P); wgt = np.exp(-(t - tc) ** 2 / (2 * S * S)) if S < 100 else np.ones(N)
Pc = P ** tc; M = Pc ** u; Xs = [math.sqrt(M) * Jc for Jc in Jcs]; Xs = [x for x in Xs if x <= P] + [P + 1]
tabs = {int(p): (-np.ones(int(p), dtype=np.int8)) for p in Q}
for p, tt in tabs.items(): tt[0] = 0; tt[(np.arange(1, p) ** 2) % p] = 1
W2 = (wgt * Q ** -0.5).sum() ** 2 - (wgt ** 2 / Q).sum()
KMAX = int(7.5 * M) + 1; SEG = 400_000; nX = len(Xs); acc = np.zeros((nX, 4))
for lo in range(1, KMAX + 1, SEG):
    hi = min(lo + SEG, KMAX + 1); k = np.arange(lo, hi); sq = np.ones(hi - lo, dtype=bool)
    for d in range(2, int(math.isqrt(hi)) + 1): sq[(-lo) % (d * d)::d * d] = False
    k = k[sq & (k % 2 == 1)]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); Sw = np.zeros(len(k)); Nk = np.zeros(len(k)); ix = 0
    for i, p in enumerate(Q):
        while p > Xs[ix]:
            T = Sw * Sw - Nk; acc[ix] += [w.sum(), (w * T).sum(), (w * w * T * T).sum(), 0]; ix += 1
        v = tabs[int(p)][k % p].astype(float); Sw += wgt[i] * v; Nk += wgt[i] ** 2 * (v != 0)
    while ix < nX:
        T = Sw * Sw - Nk; acc[ix] += [w.sum(), (w * T).sum(), (w * w * T * T).sum(), 0]; ix += 1
print('P = %d N = %d u = %.2f tc = %.2f s = %s M = %.0f W^2 = %.3f' % (P, N, u, tc, S, M, W2))
prev_e = prev_k = 0.0
for ix, X in enumerate(Xs):
    sel = Q <= X; q = Q[sel].astype(float); wq = wgt[sel]; D = np.outer(q, q); WW = np.outer(wq, wq); np.fill_diagonal(D, 0.0); m = D > 0
    kern = -(WW[m] * D[m] ** -0.5 * K['Ks'](np.sqrt(D[m] / M))).sum(); exact = acc[ix, 1] / acc[ix, 0]; se = math.sqrt(acc[ix, 2]) / acc[ix, 0]
    print('  pairs with p, p\' <= %7.0f (J <= %6.2f, %4d primes): cumulative exact %+9.3f kernel %+9.3f rem %+8.3f (%+.4f +- %.4f kernel units) | shell exact %+8.3f kernel %+8.3f rem %+7.3f' % (X, X / math.sqrt(M), sel.sum(), exact, kern, exact - kern, (exact - kern) / W2, se / W2, exact - prev_e, kern - prev_k, (exact - prev_e) - (kern - prev_k)), flush=True)
    prev_e, prev_k = exact, kern
