"""h210: does the block length cancel in v? Blocks (X, cX] for c = 1.25, 1.5, 2, 4 at the same Y.
If v is independent of c, the ln2 of the candidate formula (which comes from sum_x 1/x) cancels in the ratio."""
import json, math, sys
import numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h206"); sys.path.insert(0, ".")
from real_window import CP, K0C
from safe import best_exact
Y0, X, npts, seed = 100000000, 5000, 5000, 31
rng = np.random.default_rng(seed)
Ys = Y0 + rng.integers(0, int(0.1 * Y0), size=npts)
rows = []
for c in [1.25, 1.5, 2.0, 4.0]:
    hi = int(c * X)
    if hi > 10000 and c > 2.0:
        hi = 10000      # the band ends at sqrt(Y); c=4 would leave it
    xs = np.arange(X + 1, hi + 1, dtype=np.int64); xf = xs.astype(np.float64)
    V = np.empty(npts)
    for i, Y in enumerate(Ys.tolist()):
        ind, a, g, al, nr, w = best_exact(float(Y), xf)
        V[i] = ind.sum()
    var = float(V.var(ddof=1)); mean = float(V.mean())
    lnc = math.log(hi / X)
    rows.append(dict(c=c, hi=hi, ncols=len(xs), ln_ratio=lnc, V_mean=mean,
                     mu_law=CP * lnc * Y0 ** (1 / 3.0), var=var, v=var / mean,
                     v_se=math.sqrt(2.0 / (npts - 1)) * var / mean))
    print("block (%d,%d]  ln ratio %.4f  cols %5d  V=%7.2f (law %7.2f)  v=%.4f +- %.4f" % (
        X, hi, lnc, len(xs), mean, rows[-1]["mu_law"], rows[-1]["v"], rows[-1]["v_se"]))
json.dump(dict(Y0=Y0, X=X, npts=npts, rows=rows), open("blocklen.json", "w"), indent=1)
