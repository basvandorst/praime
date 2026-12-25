# gapH101 probe: exact and near-exact coincidences among mixed frequencies xi = 2 m / sqrt(n), m = p' pbar' (k = (0,1)), at Y = 1e12.
import sys, json, math, numpy as np
from math import gcd
Y = float(sys.argv[1]); R = math.sqrt(Y); T = Y ** (1/6); smax = Y ** 0.18
n_lo = (0.3*R/2)**(2/3); n_hi = (6*R/2)**(2/3)
qs, ps = [], []
for q in range(1, int(math.sqrt(n_hi)) + 2):
    for p in range(max(q, int(n_lo//q)), int(min(q*smax, n_hi/q)) + 2):
        n = q*p
        if p < q or p >= q*smax or n < n_lo or n > n_hi or gcd(q, p) != 1: continue
        qs.append(q); ps.append(p)
q = np.array(qs, dtype=np.int64); p = np.array(ps, dtype=np.int64); n = q*p
pbar = np.array([pow(int(pp), -1, int(qq)) if qq > 1 else 0 for qq, pp in zip(q, p)], dtype=np.int64)
m = p*pbar; xi = 2*m/np.sqrt(n.astype(float))
o = np.argsort(xi); x = xi[o]; d = np.diff(x)
for eps in [1e-9, 1e-6, 1e-4, 1e-3, 1e-2, 1e-1]:
    print(eps, int(np.sum(d < eps)), 'consecutive gaps below eps (ordered pairs ~ 2x)')
# exact coincidences: group by rational square-class invariant: xi^2 = 4 m^2 / n -> compare as exact rationals via m^2 * n' == m'^2 * n
from fractions import Fraction
from collections import Counter
key = Counter()
for mi, ni in zip(m.tolist(), n.tolist()):
    key[Fraction(mi*mi, ni)] += 1
ex = sum(c*(c-1) for c in key.values()); print('exact ordered coincidences', ex, 'distinct values', len(key), 'of', len(m))
# which (q, pbar) produce the clusters: look at the 20 smallest consecutive gaps
idx = np.argsort(d)[:12]
for i in idx:
    a, b = o[i], o[i+1]
    print(f'gap {d[i]:.3e}: (q,p,pbar,m,n)=({q[a]},{p[a]},{pbar[a]},{m[a]},{n[a]}) and ({q[b]},{p[b]},{pbar[b]},{m[b]},{n[b]})')
# gap distribution: fraction of consecutive gaps below mean/10 vs exponential prediction
mean = d.mean(); print('mean gap', mean, 'frac below mean/10:', float(np.mean(d < mean/10)), 'Poisson:', 1-math.exp(-0.1), 'frac below mean/100', float(np.mean(d < mean/100)), 'Poisson', 1-math.exp(-0.01))
# by small q: how clustered are frequencies among directions with q <= 5
for qq in [2,3,4,5,6,7]:
    sel = q == qq; xs = np.sort(xi[sel]); dd = np.diff(xs); print('q =', qq, 'count', int(sel.sum()), 'median gap', float(np.median(dd)) if len(dd) else None, 'min gap', float(dd.min()) if len(dd) else None)
