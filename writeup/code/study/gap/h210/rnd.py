"""h210: v = Var(V')/E V' with RANDOM Y (no grid aliasing with the periods x in (X,2X]).
Y uniform in [Y0, Y0+span); V' exact (safe.best_exact). Detrended in Y^(1/3) (irrelevant for small spans).
Usage: rnd.py npts span_factor seed out.json "Y:X,..."    span = span_factor * Y0 """
import json, math, sys
import numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h206"); sys.path.insert(0, ".")
from real_window import CP, K0C
from safe import best_exact

npts = int(sys.argv[1]); spanf = float(sys.argv[2]); seed = int(sys.argv[3]); out = sys.argv[4]
jobs = [tuple(int(float(t)) for t in s.split(":")) for s in sys.argv[5].split(",")]
rows = []
for Y0, X in jobs:
    xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64); xf = xs.astype(np.float64)
    span = max(int(spanf * Y0), 10 * X)
    rng = np.random.default_rng(seed + X)
    Ys = Y0 + rng.integers(0, span, size=npts)
    V = np.empty(npts); wm = 0
    for i, Y in enumerate(Ys.tolist()):
        ind, a, g, al, nr, w = best_exact(float(Y), xf)
        V[i] = ind.sum(); wm = max(wm, w)
    u = Ys.astype(float) ** (1 / 3.0)
    S = V - np.poly1d(np.polyfit(u, V, 1))(u)
    var = float(S.var(ddof=1)); mean = float(V.mean())
    r = dict(Y0=Y0, X=X, eta=math.log(X / Y0 ** (1 / 3.0)) / math.log(Y0), npts=npts, seed=seed,
             span=span, L=CP * Y0 ** (1 / 3.0), max_k=wm,
             K0_bot=K0C * (Y0 / X ** 3) ** (-1 / 3.0), K0_top=K0C * (Y0 / (2.0 * X) ** 3) ** (-1 / 3.0),
             V_mean=mean, mu_law=CP * math.log(2) * Y0 ** (1 / 3.0), var=var, v=var / mean,
             v_se=math.sqrt(2.0 / (npts - 1)) * var / mean)
    rows.append(r)
    print("Y=%.0e X=%7d eta=%.4f span=%.1e K0 %.1f-%.1f V=%8.2f (law %7.2f) v=%.4f +- %.4f" % (
        Y0, X, r["eta"], span, r["K0_bot"], r["K0_top"], mean, r["mu_law"], r["v"], r["v_se"]))
json.dump(dict(rows=rows), open(out, "w"), indent=1)
