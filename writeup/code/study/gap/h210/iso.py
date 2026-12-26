import math, sys
import numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h206")
from real_window import indicators, K0C
Y0, X = 100000000, 5000
xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64); xf = xs.astype(np.float64)
wmax = int(math.ceil(3 * K0C * (Y0 / (2.0 * X) ** 3) ** (-1 / 3.0)))
def build(aY, n):
    _, a, _, _ = indicators(float(aY), xf, wmax)
    r = np.ceil(a * xf).astype(np.int64); ell = xs - r
    Yi = (Y0 + np.arange(n, dtype=np.int64))[:, None]
    V = (np.mod(Yi, xs[None, :]) >= r[None, :]).sum(axis=1).astype(float)
    return V, ell, a
for aY in [Y0 + 1500, Y0 + 20000, Y0 + 500000, Y0 + 5000000]:
    V, ell, a = build(aY, 20000)
    print("thresholds from Y0+%-8d : mu=%.1f  mean V=%.2f  var(first 3000)=%.1f  var(20000)=%.1f  ell mean %.1f" % (
        aY - Y0, (ell/xf).sum(), V.mean(), V[:3000].var(ddof=1), V.var(ddof=1), ell.mean()))
