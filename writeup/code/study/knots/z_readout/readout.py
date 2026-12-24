# Exact Z sum rule of Theorem 7Z evaluated per pair on a cell, split into k-bands.
# For N = pp' (p, p' = 1 mod 4 distinct), chi = (./N):   sum_{k sqfree} chi(k) W(k/sqrt N) = 0  (exact, h = 1 term; h > 1 negligible)
# for every W in the odd class; here W = W_lambda(x) = lambda^{-1/2} w(x/lambda) + lambda^{1/2} w(lambda x), w(x) = sum_m v(m^2 x),
# v(x) = 2 e^{-pi x^2}(2 pi x^2 - 1/2).  lambda = 1 is Theorem 7Z itself.
# Per pair the sum is computed exactly up to a linear interpolation of W(k/y) in ln y on a fine y-grid (Gram matrices).
import sys, math, numpy as np
from sympy import primerange
x1 = int(sys.argv[1]); x2 = int(sys.argv[2]); out = sys.argv[3]
lams = [1.0, 2.0, 3.0]
Q = np.array([p for p in primerange(x1, x2) if p % 4 == 1]); P = len(Q)
tabs = {}
for p in Q:
    t = -np.ones(int(p), dtype=np.int8); t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1; tabs[int(p)] = t
def v(x): return 2 * np.exp(-np.pi * x * x) * (2 * np.pi * x * x - 0.5)
def w(x):
    x = np.asarray(x, dtype=float); s = np.zeros_like(x)
    mmax = int(math.sqrt(3.0 / max(x.min(), 1e-12))) + 2
    for m in range(1, mmax + 1):
        t = m * m * x; sel = t < 3.0
        if not sel.any(): break
        s[sel] += v(t[sel])
    return s
def Wlam(x, lam): return lam ** -0.5 * w(x / lam) + lam ** 0.5 * w(lam * x)
# y-grid for the pair scale sqrt(pp') in [x1, x2)
ny = 33; ygrid = np.exp(np.linspace(math.log(x1), math.log(x2), ny))
bands = [('k=1', 0.0, 0.0), ('orth 1<k<0.3y', 0.0, 0.3), ('near 0.3-7', 0.3, 7.0), ('far >7', 7.0, 1e9)]
KMAX = int(8 * x2) + 1; SEG = 60000
# Gram accumulators G[lam][band][j] : P x P
G = {l: {b[0]: np.zeros((ny, P, P), dtype=np.float64) for b in bands} for l in lams}
for lo in range(1, KMAX + 1, SEG):
    hi = min(lo + SEG, KMAX + 1); k = np.arange(lo, hi); sq = np.ones(hi - lo, dtype=bool)
    for d in range(2, int(math.isqrt(hi)) + 1): sq[(-lo) % (d * d)::d * d] = False
    k = k[sq]; nk = len(k)
    X = np.empty((P, nk), dtype=np.float32)
    for i, p in enumerate(Q): X[i] = tabs[int(p)][k % p]
    for j, y in enumerate(ygrid):
        r = k / y
        for l in lams:
            Wv = Wlam(r, l)
            for name, a, b in bands:
                if name == 'k=1': sel = (k == 1)
                elif name.startswith('orth'): sel = (k > 1) & (r < b)
                else: sel = (r >= a) & (r < b)
                if not sel.any(): continue
                Xw = X[:, sel] * Wv[sel].astype(np.float32)
                G[l][name][j] += (Xw @ X[:, sel].T).astype(np.float64)
    print('k chunk done', lo, flush=True)
# per-pair interpolation weights in ln y
lnY = np.log(np.sqrt(np.outer(Q, Q).astype(float))); lg = np.log(ygrid)
pos = np.clip(np.searchsorted(lg, lnY) - 1, 0, ny - 2); t = (lnY - lg[pos]) / (lg[pos + 1] - lg[pos])
mask = ~np.eye(P, dtype=bool); npairs = mask.sum()
rng = np.random.default_rng(11); B = 200; Wb = rng.multinomial(P, np.ones(P) / P, size=B).astype(float)
res = {}
for l in lams:
    tot = np.zeros((P, P)); res[l] = {}
    for name, a, b in bands:
        Gj = G[l][name]
        Zpair = (1 - t) * np.take_along_axis(Gj, pos[None], 0)[0] + t * np.take_along_axis(Gj, (pos + 1)[None], 0)[0]
        tot += Zpair
        mean = Zpair[mask].sum() / npairs
        boots = []
        for bb in range(B):
            wv = Wb[bb]; M = np.outer(wv, wv) * mask; boots.append((M * Zpair).sum() / M.sum())
        res[l][name] = (mean, float(np.std(boots)))
    res[l]['total'] = (tot[mask].sum() / npairs, float(np.sqrt((tot[mask] ** 2).mean())))
print('cell [%d,%d) P=%d (1 mod 4) pairs=%d' % (x1, x2, P, npairs))
for l in lams:
    print('lambda=%.2f' % l)
    for name, a, b in bands:
        m, s = res[l][name]; print('   %-16s mean per pair %+.5f  boot s.e. %.5f' % (name, m, s))
    m, rms = res[l]['total']; print('   total (should be 0): mean %+.2e  rms over pairs %.2e' % (m, rms))
np.savez(out, Q=Q, ygrid=ygrid, **{'G_%g_%s' % (l, n.split()[0]): G[l][n] for l in lams for n in [b[0] for b in bands]})
