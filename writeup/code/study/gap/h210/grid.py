"""h210: v = Var(V')/mu for the EXACT model count, guaranteed minimiser range (safe.best_exact).
Points spaced 3L apart (L = c' Y^(1/3)) so they are beyond the correlation length; detrended in Y^(1/3).
Usage: grid.py npts out.json  "Y:X,Y:X,..." """
import json, math, sys
import numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h206"); sys.path.insert(0, ".")
from real_window import CP, K0C
from safe import best_exact

npts = int(sys.argv[1]); out = sys.argv[2]
jobs = [tuple(int(float(t)) for t in s.split(":")) for s in sys.argv[3].split(",")]
rows = []
for Y0, X in jobs:
    xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64); xf = xs.astype(np.float64)
    L = CP * Y0 ** (1 / 3.0); spacing = int(3 * L)
    Ys = Y0 + spacing * np.arange(npts, dtype=np.int64)
    V = np.empty(npts); nrep = 0; wm = 0
    for i, Y in enumerate(Ys.tolist()):
        ind, a, g, al, nr, w = best_exact(float(Y), xf)
        V[i] = ind.sum(); nrep = max(nrep, nr); wm = max(wm, w)
    u = Ys.astype(float) ** (1 / 3.0)
    S = V - np.poly1d(np.polyfit(u, V, 1))(u)
    var = float(S.var(ddof=1)); mean = float(V.mean())
    r = dict(Y0=Y0, X=X, eta=math.log(X / Y0 ** (1 / 3.0)) / math.log(Y0), npts=npts,
             spacing=spacing, span=int(spacing * npts), L=L, max_repaired=nrep, max_k=wm,
             K0_bot=K0C * (Y0 / X ** 3) ** (-1 / 3.0), K0_top=K0C * (Y0 / (2.0 * X) ** 3) ** (-1 / 3.0),
             V_mean=mean, mu_law=CP * math.log(2) * Y0 ** (1 / 3.0), var=var, v=var / mean,
             v_se=math.sqrt(2.0 / (npts - 1)) * var / mean)
    rows.append(r)
    print("Y=%.0e X=%7d eta=%.4f K0 %.1f-%.1f (k<=%d) V=%8.2f (law %7.2f) v=%.4f +- %.4f" % (
        Y0, X, r["eta"], r["K0_bot"], r["K0_top"], wm, mean, r["mu_law"], r["v"], r["v_se"]))
json.dump(dict(rows=rows), open(out, "w"), indent=1)
