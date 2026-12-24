# Deterministic square-shift counts and (optionally) column sums for odd squarefree k in [0.25, 9] x_c.
# usage: counts.py x1 x2 tag phase   phase = det (counts only, no Legendre symbols) | sym (column sums)
# Primes p = 1 mod 4 in [x1, x2), 32 groups (16 per class mod 8).
# core-1 family: k = b p + s m^2 (b odd >= 1, m even >= 2, s = +-1, m^2 <= k): then (p/k) = +1 exactly.
# core-2 family: k = b p + s 2 m^2 (m >= 1, 2 m^2 <= k): then (p/k) = (2/p) exactly.
# Each (k, p) pair counted once even if it has two representations.
import numpy as np, sys, math, time
from sympy import primerange
x1, x2, tag, phase = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
xc = math.sqrt(x1 * x2)
P = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); N = len(P)
rng = np.random.default_rng(11)
grp = np.zeros(N, int)
for cls, off in ((1, 0), (5, 16)):
    idx = np.nonzero(P % 8 == cls)[0]; g = np.arange(len(idx)) % 16; rng.shuffle(g); grp[idx] = off + g
two = np.where(P % 8 == 1, 1, -1)
# moduli: odd squarefree k, stride 5 below the bin edge near 3 x_c, stride 20 above
redge = 0.25 * 2 ** (43 / 12)
klo, khi = int(0.25 * xc), int(9 * xc) + 1
K = np.arange(klo | 1, khi, 2, dtype=np.int64)
sq = np.ones(len(K), bool)
for q in primerange(2, int(math.sqrt(khi)) + 1):
    sq[(K % (q * q)) == 0] = False
K = K[sq]
low = K < redge * xc
K = np.concatenate([K[low][::5], K[~low][::20]]); nk = len(K)
print('N', N, 'nk', nk, 'xc', xc, flush=True)
t0 = time.time()
if phase == 'det':
    pidx = -np.ones(x2 - x1, np.int64); pidx[P - x1] = np.arange(N)
    hits = {1: [], 2: []}
    Kmax = int(K.max())
    for core, mstart, mstep, cc in ((1, 2, 2, 1), (2, 1, 1, 2)):
        mmax = int(math.isqrt(Kmax // cc)) + 1
        for b in range(1, int(2 * Kmax / x1) + 2, 2):
            for s in (1, -1):
                for m in range(mstart, mmax + 1, mstep):
                    sh = s * cc * m * m
                    lo = np.searchsorted(K, b * x1 + sh); hi = np.searchsorted(K, b * x2 + sh)
                    if hi <= lo: continue
                    kk = K[lo:hi]; q = kk - sh
                    ok = (q % b == 0)
                    if not ok.any(): continue
                    p = q[ok] // b
                    pi = pidx[p - x1]; good = pi >= 0
                    if good.any():
                        ki = np.nonzero(ok)[0][good] + lo
                        hits[core].append(np.stack([ki, pi[good]]))
        print('core', core, 'raw hits', sum(h.shape[1] for h in hits[core]), round(time.time() - t0), flush=True)
    out = {'K': K, 'xc': xc, 'N': N, 'grp': grp, 'P': P}
    for core in (1, 2):
        H = np.concatenate(hits[core], axis=1) if hits[core] else np.zeros((2, 0), np.int64)
        key = np.unique(H[0] * N + H[1]); ki = key // N; pi = key % N
        print('core', core, 'unique pairs', len(key), 'dups', H.shape[1] - len(key))
        C = np.zeros((32, nk), np.float32); np.add.at(C, (grp[pi], ki), 1.0)
        out[f'C{core}'] = C
        if core == 2:
            T = np.zeros((32, nk), np.float32); np.add.at(T, (grp[pi], ki), two[pi].astype(np.float32)); out['T2'] = T
    np.savez_compressed(f'{tag}_det.npz', **out); print('saved det', round(time.time() - t0))
else:
    Sg = np.zeros((32, nk), np.int32); Pg = np.zeros((32, nk), np.int32)
    for i, p in enumerate(P):
        p = int(p)
        t = -np.ones(p, np.int8); t[0] = 0; a = np.arange(1, p, dtype=np.int64); t[(a * a) % p] = 1
        v = t[K % p]
        Sg[grp[i]] += v; Pg[grp[i]] += (v != 0)
        if i % 1000 == 0: print('prime', i, round(time.time() - t0), flush=True)
    np.savez_compressed(f'{tag}_sym.npz', K=K, xc=xc, N=N, Sg=Sg, Pg=Pg); print('saved sym', round(time.time() - t0))
