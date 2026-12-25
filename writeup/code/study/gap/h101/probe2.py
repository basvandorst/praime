# gapH101 probe 2: scale dependence of the mixed pair count and the structure of the close pairs.
import sys, json, math, numpy as np
from math import gcd
from collections import Counter
Y = float(sys.argv[1]); R = math.sqrt(Y); T = Y ** (1/6); smax = Y ** 0.18
n_lo = (0.3*R/2)**(2/3); n_hi = (6*R/2)**(2/3)
qs, ps = [], []
for q in range(1, int(math.sqrt(n_hi)) + 2):
    for p in range(max(q, int(n_lo//q)), int(min(q*smax, n_hi/q)) + 2):
        n = q*p
        if p < q or p >= q*smax or n < n_lo or n > n_hi or gcd(q, p) != 1: continue
        qs.append(q); ps.append(p)
q = np.array(qs, dtype=np.int64); p = np.array(ps, dtype=np.int64); n = q*p; D = len(q)
pbar = np.array([pow(int(pp), -1, int(qq)) for qq, pp in zip(q, p)], dtype=np.int64)
m = p*pbar; sq = np.sqrt(n.astype(float)); xi = 2*m/sq; s = pbar/q
o = np.argsort(xi); x = xi[o]
rng = x[-1]-x[0]
print('D', D, 'range', rng, 'q range', q.min(), q.max())
for eps in [1e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1, 1]:
    lo = np.searchsorted(x, x-eps); hi = np.searchsorted(x, x+eps, 'right'); cnt = int(np.sum(hi-lo)-D)
    print(f'eps {eps:8.1e} ordered pairs {cnt:9d}  pairs/eps {cnt/eps:12.1f}  uniform-Poisson {D*(D-1)*2*eps/rng:12.1f} ratio {cnt/(D*(D-1)*2*eps/rng):.2f}')
# fine-scale density factor
for nb in [200, 2000, 20000]:
    h, e = np.histogram(xi, bins=nb); w = e[1]-e[0]
    print('bins', nb, 'int rho^2/(int rho)^2 * range =', float(np.sum(h**2)*w/(np.sum(h)*w)**2*rng))
# structure of pairs within eps = 1e-3: distributions of q, q', d = n - n', j = pbar q' - pbar' q, |delta s|
eps = 1e-3
lo = np.searchsorted(x, x-eps); hi = np.searchsorted(x, x+eps, 'right')
I = []; J = []
for i in range(D):
    for k in range(lo[i], hi[i]):
        if k > i: I.append(o[i]); J.append(o[k])
I = np.array(I); J = np.array(J); print('unordered pairs within 1e-3:', len(I))
d = n[I]-n[J]; j = pbar[I]*q[J]-pbar[J]*q[I]; ds = s[I]-s[J]
print('|d| quantiles', np.percentile(np.abs(d), [10,50,90]), ' |j| quantiles', np.percentile(np.abs(j), [10,50,90]), ' |ds| quantiles', np.percentile(np.abs(ds), [10,50,90]))
print('q quantiles of pair members', np.percentile(np.concatenate([q[I], q[J]]), [10,50,90]), 'vs all directions', np.percentile(q, [10,50,90]))
print('fraction with |d| < 200:', float(np.mean(np.abs(d) < 200)), ' with |ds| < 0.01:', float(np.mean(np.abs(ds) < 0.01)), ' both:', float(np.mean((np.abs(d) < 200) & (np.abs(ds) < 0.01))))
# compare: random pairs
rng_ = np.random.default_rng(1); A = rng_.integers(0, D, 20000); B = rng_.integers(0, D, 20000)
print('random pairs: frac |d|<200', float(np.mean(np.abs(n[A]-n[B]) < 200)), 'frac |ds|<0.01', float(np.mean(np.abs(s[A]-s[B]) < 0.01)))
# linearised integer I = pbar q' d + 2 n j  vs bound q q' sqrt(n) * eps... check the approximation Delta xi ~ (s d + 2 n ds)/sqrt n
approx = (s[I]*d + 2*n[I]*ds)/sq[I]; exact = xi[I]-xi[J]
print('linearisation: median |approx-exact|/|exact|', float(np.median(np.abs(approx-exact)/np.maximum(np.abs(exact),1e-12))))
# Are the close pairs concentrated at particular s? histogram of s of pair members vs all
hs_pair, e = np.histogram(s[I], bins=20, range=(0,1)); hs_all, _ = np.histogram(s, bins=20, range=(0,1))
print('s-histogram ratio pair/all:', np.round(hs_pair/hs_pair.sum()/(hs_all/hs_all.sum()), 2))
hn_pair, e = np.histogram(n[I], bins=10, range=(n_lo, n_hi)); hn_all, _ = np.histogram(n, bins=10, range=(n_lo, n_hi))
print('n-histogram ratio pair/all:', np.round(hn_pair/hn_pair.sum()/(hn_all/hn_all.sum()), 2))
