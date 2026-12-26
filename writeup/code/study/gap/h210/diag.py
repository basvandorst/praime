import math, sys
import numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h206")
from real_window import indicators, K0C
Y0, X, n = 100000000, 5000, 1000000
xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64); xf = xs.astype(np.float64)
wmax = int(math.ceil(3 * K0C * (Y0 / (2.0 * X) ** 3) ** (-1 / 3.0)))
_, a, g, _ = indicators(float(Y0 + n // 2), xf, wmax)
r = np.ceil(a * xf).astype(np.int64); ell = xs - r
diff = np.zeros(n + 2, dtype=np.int32)
for x, rx, lx in zip(xs.tolist(), r.tolist(), ell.tolist()):
    starts = np.arange(Y0 // x - 1, (Y0 + n) // x + 2, dtype=np.int64) * x + rx
    s = starts - Y0; e = s + lx
    s = np.clip(s, 0, n); e = np.clip(e, 0, n); keep = e > s
    np.add.at(diff, s[keep], 1); np.add.at(diff, e[keep], -1)
V = np.cumsum(diff[:n]).astype(np.float64)
print("V: mean %.2f sd %.2f min %d max %d  pct [1,25,50,75,99] %s" % (
    V.mean(), V.std(), V.min(), V.max(), np.percentile(V, [1,25,50,75,99]).round(1)))
bl = V[:1000*1000].reshape(1000, 1000)
bv = bl.var(axis=1, ddof=1); bm = bl.mean(axis=1)
print("per-1000 blocks: var mean %.1f median %.1f max %.1f ; block means: sd %.2f range %.1f-%.1f" % (
    bv.mean(), np.median(bv), bv.max(), bm.std(), bm.min(), bm.max()))
print("decomposition: total var %.1f = within %.1f + between %.1f" % (V.var(ddof=1), bv.mean(), bm.var(ddof=1)))
# drift of the running mean
k = 20000; rm = np.convolve(V, np.ones(k)/k, mode="valid")
print("running mean over %d: min %.2f max %.2f sd %.2f" % (k, rm.min(), rm.max(), rm.std()))
