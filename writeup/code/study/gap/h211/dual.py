#!/usr/bin/env python3
"""h211: the dual scale of the j-sum of Theorem N, the Bessel argument a Kuznetsov/DI treatment
would carry, and the self-duality check. Usage: dual.py Y X out.json"""
import sys, json, numpy as np

Y, X = int(sys.argv[1]), int(sys.argv[2])
out = sys.argv[3]
u = np.sqrt(float(Y))
xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
xf = xs.astype(np.float64)
x2 = xs * xs
gamma = Y / xf ** 3
W = int(1.145 * (Y / (X + 1.0) ** 3) ** (-1 / 3)) + 3
ks = np.arange(1, W + 1, dtype=np.float64)

# exact minimiser k(x) and a(x), as in h204/h205 window.py
beta = (Y % x2) / x2.astype(np.float64)
kb = np.outer(beta, ks)
val = np.outer(gamma, ks * ks) + np.abs(kb - np.rint(kb))
kmin = np.argmin(val, axis=1)
k = (kmin + 1).astype(np.int64)
K0 = 1.1447 * gamma ** (-1 / 3)
k1 = 0.44 * gamma ** (-1 / 6)
nar = k > k1

# passage labels (k, n, j)
kbn = k.astype(np.float64) * beta
j = np.rint(kbn).astype(np.int64) % k
n = np.rint(Y / x2.astype(np.float64) - j / k).astype(np.int64)

# group maximal runs of equal (k, n, j) among narrow x
lab = np.stack([k, n, j], axis=1)
new = np.ones(len(xs), dtype=bool)
new[1:] = np.any(lab[1:] != lab[:-1], axis=1)
starts = np.flatnonzero(new)
ends = np.append(starts[1:], len(xs))      # half-open [start, end)
res = {}
rows = []
for s, e in zip(starts, ends):
    sel = slice(s, e)
    if not nar[sel].all():
        continue
    xi = xs[sel]
    kk, nn, jj = int(k[sel][0]), int(n[sel][0]), int(j[sel][0])
    L = nn + jj / kk
    if L <= 0:
        continue
    fp = u / (kk * np.sqrt(L))              # |f'(j)|, m = 1
    fpp = u / (2 * kk ** 2 * L ** 1.5)      # |f''(j)|
    Q = fp / kk                             # dual count / length of the j-period
    A = 4 * np.pi * fp / kk                 # Bessel argument 4 pi sqrt(h h')/c, h ~ f', c = k
    xstar = u / np.sqrt(L)
    xmid = 0.5 * (xi[0] + xi[-1])
    half = 0.5 * (xi[-1] - xi[0] + 1)
    rows.append(dict(k=kk, n=nn, j=jj, L=L, x0=int(xi[0]), x1=int(xi[-1]), npts=len(xi),
                     fp=fp, fpp=fpp, Q=Q, A=A, xstar=float(xstar), xmid=float(xmid), half=float(half),
                     K0=float(K0[sel][0]), k1=float(k1[sel][0]),
                     inside=bool(xi[0] - 0.5 <= xstar <= xi[-1] + 0.5)))

N = len(rows)
Y16 = Y ** (1 / 6)
g = lambda key: np.array([r[key] for r in rows], dtype=float)
fp, Q, A, half = g('fp'), g('Q'), g('A'), g('half')
dev = np.abs(g('xstar') - g('xmid'))
res = dict(Y=Y, X=X, Y16=Y16, Y13=Y ** (1 / 3), u=float(u), N=N,
           K0_lo=float(K0.min()), K0_hi=float(K0.max()), k1_lo=float(k1.min()), k1_hi=float(k1.max()),
           L_lo=float(g('L').min()), L_hi=float(g('L').max()),
           fp_med=float(np.median(fp)), fp_lo=float(fp.min()), fp_hi=float(fp.max()),
           Q_med=float(np.median(Q)), Q_med_over_Y16=float(np.median(Q) / Y16),
           Q_lo=float(Q.min()), Q_hi=float(Q.max()),
           A_med=float(np.median(A)), A_min=float(A.min()), A_med_over_Y16=float(np.median(A) / Y16),
           kappa_med=float(np.median(A) / 2), K2=float((np.median(A) / 2) ** 2),
           K2_over_N=float((np.median(A) / 2) ** 2 / N),
           inside_frac=float(np.mean(g('inside'))),
           dev_med_over_half=float(np.median(dev / half)), npts_med=float(np.median(g('npts'))),
           passages=N)
print(json.dumps(res, indent=1))
json.dump(dict(summary=res, rows=rows), open(out, 'w'))
