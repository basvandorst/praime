# usage: frac2.py x1 x2 tag phase    phase = det | V
# det: hits of all core-1 fractional families u/v (v <= VMAX) with the deterministic symbol (v/p); per-k det statistic per cumulative level v <= L.
# V: Legendre tables -> exact column sums per 32 prime groups -> V(k), and identity check of the det symbols.
import numpy as np, sys, math, time, gmpy2
from sympy import primerange
from math import gcd
x1, x2, tag, phase = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
VMAX = 6
xc = math.sqrt(x1 * x2)
P = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); N = len(P)
pidx = -np.ones(x2 - x1, np.int64); pidx[P - x1] = np.arange(N)
redge = 0.25 * 2 ** (43 / 12)
klo, khi = int(0.25 * xc), int(9 * xc) + 1
K = np.arange(klo | 1, khi, 2, dtype=np.int64)
sq = np.ones(len(K), bool)
for q in primerange(2, int(math.sqrt(khi)) + 1): sq[(K % (q * q)) == 0] = False
K = K[sq]; low = K < redge * xc
K = np.concatenate([K[low][::50], K[~low][::200]]); nk = len(K)
print('N', N, 'nk', nk, 'xc', round(xc), flush=True)
t0 = time.time()
if phase == 'det':
    hs = np.zeros((nk, N), np.int8)      # deterministic symbol (v/p) of hit pairs, 0 = no hit
    vp = {v: np.array([int(gmpy2.jacobi(v, int(p))) for p in P], np.int8) if v > 1 else np.ones(N, np.int8) for v in range(1, VMAX + 1)}
    fams = sorted([(u, v) for v in range(1, VMAX + 1) for u in range(1, 10 * v) if gcd(u, v) == 1 and 0.2 <= u / v <= 9.5], key=lambda t: (t[1], t[0]))
    famrows = []; dets = {}
    curv = 1
    def level_stats(L):
        s = hs.sum(1, dtype=np.int64).astype(np.float64); c = (hs != 0).sum(1)
        dets[L] = ((s ** 2 - c) / N, c)
    for (u, v) in fams:
        if v != curv:
            level_stats(curv); curv = v
        mmax = int(math.isqrt(int(v * K.max()))) + 1
        cnt = 0; kcls = np.zeros(2, int); pcls = np.zeros(2, int)
        for s_ in (1, -1):
            for m in range(1, mmax + 1):
                sh = s_ * m * m
                lo = np.searchsorted(K, (u * x1 + sh) / v); hi = np.searchsorted(K, (u * x2 + sh) / v + 1)
                if hi <= lo: continue
                kk = K[lo:hi]; q = v * kk - sh
                ok = (q % u == 0) & (kk >= m * m)   # shift |n| = m^2 <= k: the resonance regime of 10a/10b
                if not ok.any(): continue
                p = q[ok] // u; inr = (p >= x1) & (p < x2)
                if not inr.any(): continue
                ki = np.nonzero(ok)[0][inr] + lo; p = p[inr]; pi = pidx[p - x1]; good = pi >= 0
                if good.any():
                    ki = ki[good]; pi = pi[good]
                    hs[ki, pi] = vp[v][pi]
                    cnt += len(ki); kcls += np.bincount((K[ki] % 4) // 2, minlength=2); pcls += np.bincount((P[pi] % 8) // 4, minlength=2)
        famrows.append((u, v, cnt, kcls[0], kcls[1], pcls[0], pcls[1]))
        print('fam %d/%d hits %d k1 %d k3 %d p1 %d p5 %d t=%d' % (u, v, cnt, *kcls, *pcls, time.time() - t0), flush=True)
    level_stats(curv)
    np.savez_compressed(f'{tag}_det.npz', K=K, xc=xc, N=N, P=P, **{f'det{L}': dets[L][0] for L in dets}, **{f'cnt{L}': dets[L][1] for L in dets})
    np.save(f'{tag}_hs.npy', hs)
    with open(f'{tag}_fam.txt', 'w') as f:
        f.write('# u/v r hits k1mod4 k3mod4 p1mod8 p5mod8\n')
        for r in famrows: f.write('%2d/%d %6.3f %8d %7d %7d %7d %7d\n' % (r[0], r[1], r[0] / r[1], *r[2:]))
    print('det done', time.time() - t0)
else:
    rng = np.random.default_rng(11); grp = np.zeros(N, int)
    for cls, off in ((1, 0), (5, 16)):
        idx = np.nonzero(P % 8 == cls)[0]; g = np.arange(len(idx)) % 16; rng.shuffle(g); grp[idx] = off + g
    hs = np.load(f'{tag}_hs.npy')
    Sg = np.zeros((32, nk), np.int32); Pg = np.zeros((32, nk), np.int32); mism = 0; nh = 0
    for i, p in enumerate(P):
        p = int(p)
        t = -np.ones(p, np.int8); t[0] = 0; a = np.arange(1, p, dtype=np.int64); t[(a * a) % p] = 1
        col = t[K % p]
        Sg[grp[i]] += col; Pg[grp[i]] += (col != 0)
        h = hs[:, i]; m = h != 0; nh += m.sum(); mism += (col[m] != h[m]).sum()
        if i % 1000 == 0: print('prime', i, round(time.time() - t0), flush=True)
    print('identity check: hits', int(nh), 'mismatches', int(mism))
    np.savez_compressed(f'{tag}_sym.npz', Sg=Sg, Pg=Pg, grp=grp)
    print('V done', time.time() - t0)
