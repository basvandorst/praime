"""h210 P1/P2: v_n = Var(V')/mu as a function of the sample length n.

V_mod(Y) = sum_{x in (X,2X]} 1[Y mod x >= r_x], r_x = ceil(a_x x), a_x frozen at Y_mid
(h208's model, verified there against the exact k-minimisation).  Built by a difference
array over the whole range, so n up to 1e8 is cheap.
Usage: vn.py Y0 X n out.json
"""
import json, math, sys
import numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h206")
from real_window import indicators, K0C, CP

Y0, X, n = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
out = sys.argv[4]
xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
xf = xs.astype(np.float64)
wmax = int(math.ceil(3 * K0C * (Y0 / (2.0 * X) ** 3) ** (-1 / 3.0)))
Ymid = Y0 + n // 2
_, a, g, _ = indicators(float(Ymid), xf, wmax)
r = np.ceil(a * xf).astype(np.int64)            # on-set: Y mod x in [r_x, x-1]
ell = xs - r                                     # on-length per period
mu_exact = float((ell / xf).sum())               # stationary mean of V_mod

diff = np.zeros(n + 2, dtype=np.int32)
for x, rx, lx in zip(xs.tolist(), r.tolist(), ell.tolist()):
    if lx <= 0:
        continue
    m0 = Y0 // x - 1
    starts = np.arange(m0, (Y0 + n) // x + 2, dtype=np.int64) * x + rx
    s = starts - Y0
    e = s + lx                                   # [s, e)
    s = np.clip(s, 0, n); e = np.clip(e, 0, n)
    keep = e > s
    np.add.at(diff, s[keep], 1)
    np.add.at(diff, e[keep], -1)
V = np.cumsum(diff[:n]).astype(np.float64)

res = dict(Y0=Y0, X=X, n=n, wmax=wmax, mu_exact=mu_exact, mu_law=CP * math.log(2) * Y0 ** (1 / 3.0),
           V_mean_full=float(V.mean()), eta=math.log(X / Y0 ** (1 / 3.0)) / math.log(Y0),
           K0_top=K0C * (Y0 / (2.0 * X) ** 3) ** (-1 / 3.0), L_pred=CP * Y0 ** (1 / 3.0))
rows = []
for m in [1000, 3000, 10000, 30000, 40000, 100000, 300000, 1000000, 3000000, 10000000, 30000000, 100000000]:
    if m > n:
        continue
    k = n // m                                   # k disjoint blocks of length m
    vs = [V[i * m:(i + 1) * m].var(ddof=1) for i in range(k)]
    vs = np.array(vs)
    rows.append(dict(m=m, blocks=k, v_mean=float(vs.mean() / mu_exact),
                     v_sd=float(vs.std(ddof=1) / mu_exact / math.sqrt(k)) if k > 1 else None,
                     var_mean=float(vs.mean()), v_first=float(vs[0] / mu_exact)))
res["rows"] = rows
res["v_full"] = float(V.var(ddof=1) / mu_exact)
json.dump(res, open(out, "w"), indent=1)
print(json.dumps(res, indent=1))
