"""h210: v as a function of the band position eta at fixed Y (and the mu-independence check).
For each block X, w is capped and verified against the full minimiser range at two Y."""
import json, math, sys
import numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h206")
from real_window import indicators, K0C, CP

Y0 = int(sys.argv[1]); npts = int(sys.argv[2]); out = sys.argv[3]
Xs = [int(x) for x in sys.argv[4].split(",")]
rows = []
for X in Xs:
    xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64); xf = xs.astype(np.float64)
    wfull = int(math.ceil(3 * K0C * (Y0 / (2.0 * X) ** 3) ** (-1 / 3.0)))
    w = max(12, int(1.6 * K0C * (Y0 / (2.0 * X) ** 3) ** (-1 / 3.0)) + 6)
    mism = 0
    for Yc in [Y0 + 1234.0, Y0 + 987654.0]:
        ref, _, _, _ = indicators(Yc, xf, wfull); ind, _, _, _ = indicators(Yc, xf, w)
        mism = max(mism, int((ind != ref).sum()))
    L = CP * Y0 ** (1 / 3.0)
    spacing = int(3 * L)
    Ys = Y0 + spacing * np.arange(npts, dtype=np.int64)
    V = np.empty(npts)
    for i, Y in enumerate(Ys.tolist()):
        ind, _, _, _ = indicators(float(Y), xf, w)
        V[i] = ind.sum()
    u = Ys.astype(float) ** (1 / 3.0)
    S = V - np.poly1d(np.polyfit(u, V, 1))(u)
    var = S.var(ddof=1); mean = V.mean()
    rows.append(dict(X=X, eta=math.log(X / Y0 ** (1 / 3.0)) / math.log(Y0), w=w, wfull=wfull,
                     w_mismatch=mism, K0_top=K0C * (Y0 / (2.0 * X) ** 3) ** (-1 / 3.0),
                     K0_bot=K0C * (Y0 / X ** 3) ** (-1 / 3.0), spacing=spacing, span=int(spacing * npts),
                     V_mean=float(mean), mu_law=CP * math.log(2) * Y0 ** (1 / 3.0),
                     var=float(var), v=float(var / mean),
                     v_se=float(math.sqrt(2.0 / (npts - 1)) * var / mean)))
    print("X=%6d eta=%.4f K0 %.1f-%.1f w=%d(mism %d)  V=%.2f (law %.2f)  v=%.4f +- %.4f" % (
        X, rows[-1]["eta"], rows[-1]["K0_bot"], rows[-1]["K0_top"], w, mism, mean,
        rows[-1]["mu_law"], rows[-1]["v"], rows[-1]["v_se"]))
json.dump(dict(Y0=Y0, npts=npts, rows=rows), open(out, "w"), indent=1)
