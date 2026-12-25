# gapH101 (loop 695): Kronecker form of the hyperbola-hull frequencies and near-resonant pair counts.
# Direction set (h62 convention): v = (q, p') primitive, slope p'/q in [1, Y^0.18), n = q p', lambda = 2 n^1.5 / R in [0.3, 6], R = sqrt Y.
# Frequencies xi_{v,k} = 2 sqrt(n) (k1 + k2 pbar'/q) = 2 m / sqrt(n), m = k1 n + k2 p' pbar'  (identity checked here).
# Counts, for H in r-units: pure pairs n != n' with |xi_v - xi_w| < 1/H; mixed k=(0,1) and (1,1) pairs; cross pure-mixed;
# square-class pairs (n n' a square, n != n'); same-n minimal mixed spacing; Poisson predictions.
import sys, json, math, numpy as np
from math import gcd
Y = float(sys.argv[1]); Hs = [float(x) for x in sys.argv[2].split(',')]
R = math.sqrt(Y); T = Y ** (1 / 6); smax = Y ** 0.18
n_lo = (0.3 * R / 2) ** (2 / 3); n_hi = (6 * R / 2) ** (2 / 3)
qs, ps = [], []
for q in range(1, int(math.sqrt(n_hi)) + 2):
    for p in range(max(q, int(n_lo // q)), int(min(q * smax, n_hi / q)) + 2):
        n = q * p
        if p < q or p >= q * smax or n < n_lo or n > n_hi or gcd(q, p) != 1: continue
        qs.append(q); ps.append(p)
q = np.array(qs, dtype=np.int64); p = np.array(ps, dtype=np.int64); n = q * p; D = len(q)
pbar = np.array([pow(int(pp), -1, int(qq)) if qq > 1 else 0 for qq, pp in zip(q, p)], dtype=np.int64)
sq = np.sqrt(n.astype(float))
out = dict(Y=Y, R=R, T=T, D=D, n_range=[float(n_lo), float(n_hi)], mean_band_divisors=D / (n_hi - n_lo))
# identity check: 2 sqrt(n) (k1 + k2 pbar/q) == 2 m / sqrt(n), m = k1 n + k2 p pbar
for (k1, k2) in [(1, 0), (0, 1), (1, 1), (2, -1)]:
    lhs = 2 * sq * (k1 + k2 * pbar / q); m = k1 * n + k2 * p * pbar; rhs = 2 * m / sq
    out[f'identity_max_err_{k1}_{k2}'] = float(np.max(np.abs(lhs - rhs)))
# frequencies
def freqs(k1, k2): return 2 * (k1 * n + k2 * p * pbar) / sq
def pair_count(xi, eps, key=None):
    # number of ordered pairs i != j with |xi_i - xi_j| < eps, excluding pairs with key_i == key_j if key given
    o = np.argsort(xi); x = xi[o]
    lo = np.searchsorted(x, x - eps, 'left'); hi = np.searchsorted(x, x + eps, 'right')
    tot = int(np.sum(hi - lo) - len(x))
    if key is None: return tot
    # subtract same-key pairs within eps
    k = key[o]; same = 0
    ok = np.lexsort((x, k)); xk = x[ok]; kk = k[ok]
    # for each key block count pairs within eps
    bounds = np.flatnonzero(np.diff(kk)) + 1; starts = np.concatenate(([0], bounds)); ends = np.concatenate((bounds, [len(xk)]))
    for s, e in zip(starts, ends):
        if e - s < 2: continue
        blk = xk[s:e]; l2 = np.searchsorted(blk, blk - eps, 'left'); h2 = np.searchsorted(blk, blk + eps, 'right')
        same += int(np.sum(h2 - l2) - (e - s))
    return tot - same, same
xi10 = freqs(1, 0); xi01 = freqs(0, 1); xi11 = freqs(1, 1)
# same-n minimal spacing of mixed modes (lemma: >= 2/sqrt n)
o = np.argsort(n); ns = n[o]; x01 = xi01[o]; minratio = np.inf
i = 0
while i < D:
    j = i
    while j < D and ns[j] == ns[i]: j += 1
    if j - i > 1:
        b = np.sort(x01[i:j]); d = np.diff(b); d = d[d > 1e-9]
        if len(d): minratio = min(minratio, float(np.min(d) * math.sqrt(ns[i]) / 2))
    i = j
out['same_n_mixed_min_spacing_over_2_per_sqrt_n'] = minratio
# square-class pairs: n n' square, n != n' (same squarefree kernel)
def kernel(x):
    k = 1; d = 2; x = int(x)
    while d * d <= x:
        c = 0
        while x % d == 0: x //= d; c += 1
        if c % 2: k *= d
        d += 1
    return k * x
ker = np.array([kernel(x) for x in np.unique(n)]); un = np.unique(n)
from collections import Counter
cnt = Counter(ker.tolist()); out['square_class_n_pairs'] = int(sum(c * (c - 1) for c in cnt.values()))
# density of mixed frequencies: histogram, int rho^2 / (int rho)^2 factor
rho, edges = np.histogram(xi01, bins=200); w = edges[1] - edges[0]
out['mixed01_density_factor'] = float(np.sum(rho ** 2) * w / (np.sum(rho) * w) ** 2 * (edges[-1] - edges[0]))
out['ranges'] = dict(pure=[float(xi10.min()), float(xi10.max())], mixed01=[float(xi01.min()), float(xi01.max())], mixed11=[float(xi11.min()), float(xi11.max())])
res = {}
for H in Hs:
    eps = 1.0 / H
    pure, same_pure = pair_count(xi10, eps, key=n)
    # formula: sum over |d| < T/H (exactly |2 sqrt n - 2 sqrt n'| < 1/H) of band-divisor correlations = pure (by construction); Poisson with uniform density:
    rng = xi10.max() - xi10.min(); pois_pure = D * (D - 1) * 2 * eps / rng
    mixed01, same01 = pair_count(xi01, eps, key=n); mixed11, same11 = pair_count(xi11, eps, key=n)
    rng01 = xi01.max() - xi01.min(); pois01 = D * (D - 1) * 2 * eps / rng01
    allf = np.concatenate([xi10, xi01]); key = np.concatenate([n, n])
    both, _ = pair_count(allf, eps, key=key); cross = both - pure - mixed01
    # square-class near-resonant pure pairs
    res[str(H)] = dict(H=H, T_over_H=T / H, threshold_TH_D=T / H * D, pure_pairs=pure, pure_same_n=same_pure, pure_poisson_uniform=pois_pure,
                       mixed01_pairs=mixed01, mixed01_same_n=same01, mixed01_poisson_uniform=pois01,
                       mixed01_poisson_density=pois01 * out['mixed01_density_factor'],
                       mixed11_pairs=mixed11, mixed11_same_n=same11, cross_pure_mixed01=cross,
                       pure_over_threshold=pure / (T / H * D), mixed01_over_threshold=mixed01 / (T / H * D))
    print(json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in res[str(H)].items()}))
out['by_H'] = res
print(json.dumps({k: v for k, v in out.items() if k != 'by_H'}))
json.dump(out, open(f'count_pairs_{int(Y)}.json', 'w'), indent=1)
