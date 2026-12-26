"""h210: variance of the EXACT model count V'(Y) (thresholds recomputed per Y) estimated from
points spaced beyond the correlation length L = c' Y^(1/3), over spans from 3e4 to 1e8.
Detrended by the local mean (the law mu(Y) = c' ln2 Y^(1/3) and, separately, a running mean).
Usage: exact.py Y0 X npts spacing wmax out.json"""
import json, math, sys
import numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h206")
from real_window import indicators, K0C, CP

Y0, X, npts, spacing, wmax = (int(sys.argv[i]) for i in range(1, 6))
out = sys.argv[6]
xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64); xf = xs.astype(np.float64)
wfull = int(math.ceil(3 * K0C * (Y0 / (2.0 * X) ** 3) ** (-1 / 3.0)))
w = wmax if wmax > 0 else wfull
Ys = Y0 + spacing * np.arange(npts, dtype=np.int64)
V = np.empty(npts)
for i, Y in enumerate(Ys.tolist()):
    ind, a, gg, _ = indicators(float(Y), xf, w)
    V[i] = ind.sum()
mu_law = CP * math.log(2) * Ys.astype(float) ** (1 / 3.0)
S = V - mu_law                      # detrended by the law
Sl = V - np.poly1d(np.polyfit(Ys.astype(float) ** (1/3.0), V, 1))(Ys.astype(float) ** (1/3.0))
res = dict(Y0=Y0, X=X, npts=npts, spacing=spacing, wmax=w, wfull=wfull,
           span=int(spacing * npts), L=CP * Y0 ** (1 / 3.0),
           eta=math.log(X / Y0 ** (1 / 3.0)) / math.log(Y0),
           V_mean=float(V.mean()), mu_law_mean=float(mu_law.mean()),
           var_law=float(S.var(ddof=1)), var_fit=float(Sl.var(ddof=1)),
           v_law=float(S.var(ddof=1) / V.mean()), v_fit=float(Sl.var(ddof=1) / V.mean()),
           v_se=float(math.sqrt(2.0 / (npts - 1)) * Sl.var(ddof=1) / V.mean()))
sub = []
for k in [1, 2, 4, 10, 40, 100]:
    m = npts // k
    if m < 50: continue
    vs = [Sl[j * m:(j + 1) * m].var(ddof=1) for j in range(k)]
    sub.append(dict(k=k, span=int(spacing * m), v=float(np.mean(vs) / V.mean()),
                    v_sd=float(np.std(vs, ddof=1) / V.mean() / math.sqrt(k)) if k > 1 else None))
res["subspans"] = sub
json.dump(res, open(out, "w"), indent=1)
print(json.dumps(res, indent=1))
