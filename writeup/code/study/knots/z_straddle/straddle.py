import numpy as np, sys, json, math
from sympy import primerange
rng = np.random.default_rng(1)
x1, x2 = 300000, 400000
xc = math.sqrt(x1 * x2)
band = sys.argv[1]  # 'peak' or 'far'
if band == 'peak':
    rlo, rhi, b, sub = 0.8, 1.25, 1, 1
else:
    rlo, rhi, b, sub = 4.0, 5.5, 5, 4
P = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64)  # sorted
N = len(P)
klo, khi = int(rlo * xc), int(rhi * xc) + 1
K = np.arange(klo | 1, khi, 2, dtype=np.int64)
sq = np.ones(len(K), bool)
for q in primerange(3, int(math.sqrt(khi)) + 1):
    sq[(K % (q * q)) == 0] = False
K = K[sq][::sub]
nk = len(K)
print('N primes', N, 'moduli', nk, flush=True)
chi = np.zeros((N, nk), np.int8)
for i, p in enumerate(P):
    tab = np.zeros(p, np.int8)
    a = np.arange(1, p, dtype=np.int64)
    tab[(a * a) % p] = 1
    nz = tab == 0; nz[0] = False
    tab[nz] = -1
    chi[i] = tab[K % p]
CH0=0
# split index: number of primes with p*b <= k  (p < k/b side)
idx = np.searchsorted(P * b, K, side='right')  # primes[:idx] have b*p <= k
sgn_m1 = np.where(K % 4 == 1, 1.0, -1.0)
CH = 6000
def stats(w):
    S_lt = np.zeros(nk); S_tot = np.zeros(nk); Pk = np.zeros(nk); P2 = np.zeros(nk)
    w32 = w.astype(np.float32)
    for c0 in range(0, nk, CH):
        c1 = min(nk, c0 + CH)
        ch = chi[:, c0:c1].astype(np.float32)
        wc = w32[:, None] * ch
        cum = np.cumsum(wc, axis=0, dtype=np.float64)
        ii = idx[c0:c1]
        S_tot[c0:c1] = cum[-1]
        S_lt[c0:c1] = np.where(ii > 0, cum[np.maximum(ii - 1, 0), np.arange(c1 - c0)], 0.0)
        nz = np.abs(ch)
        Pk[c0:c1] = w32 @ nz
        P2[c0:c1] = (w32 ** 2) @ nz
    S_gt = S_tot - S_lt
    same = (S_lt ** 2 + S_gt ** 2 - P2) / Pk
    strad = 2 * S_lt * S_gt / Pk
    return same, sgn_m1 * strad, same + strad
G = 16
groups = np.arange(N) % G
rng.shuffle(groups)
edges = np.array([0.8, 0.9, 1.1, 1.25]) if band == 'peak' else np.array([4.0, 5.5])
r = K / xc
def binmeans(same, stradp, V):
    res = {}
    for par in (1, 3):
        mk = (K % 4 == par)
        for j in range(len(edges) - 1):
            m = mk & (r >= edges[j]) & (r < edges[j + 1])
            res[f'{par}_{j}'] = (same[m].mean(), stradp[m].mean(), V[m].mean(), int(m.sum()))
    return res
base = binmeans(*stats(np.ones(N)))
boots = []
for bt in range(120):
    cnt = np.bincount(rng.integers(0, G, G), minlength=G)
    w = cnt[groups].astype(float)
    boots.append(binmeans(*stats(w)))
    if bt % 20 == 0: print('boot', bt, flush=True)
out = {}
for key in base:
    arr = np.array([bb[key][:3] for bb in boots])
    se = arr.std(0)
    out[key] = dict(same=base[key][0], stradp=base[key][1], V=base[key][2], n=base[key][3],
                    se_same=float(se[0]), se_stradp=float(se[1]), se_V=float(se[2]))
    print(key, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in out[key].items()}, flush=True)
json.dump(out, open(f'stats_{band}.json', 'w'), indent=1)
