import math, sys
import numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h206")
from real_window import indicators, K0C
Y0, X, n = 100000000, 5000, 3000
xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64); xf = xs.astype(np.float64)
wmax = int(math.ceil(3 * K0C * (Y0 / (2.0 * X) ** 3) ** (-1 / 3.0)))
Ymid = Y0 + n // 2
_, a, g, _ = indicators(float(Ymid), xf, wmax)
r = np.ceil(a * xf).astype(np.int64); ell = xs - r
# brute force, float compare (h208's way)
Ys = (Y0 + np.arange(n, dtype=np.float64))[:, None]
Vf = (np.mod(Ys / xf[None, :], 1.0) >= a[None, :]).sum(axis=1)
# brute force, integer compare
Yi = (Y0 + np.arange(n, dtype=np.int64))[:, None]
Vi = (np.mod(Yi, xs[None, :]) >= r[None, :]).sum(axis=1)
# diff array
diff = np.zeros(n + 2, dtype=np.int32)
for x, rx, lx in zip(xs.tolist(), r.tolist(), ell.tolist()):
    if lx <= 0: continue
    starts = np.arange(Y0 // x - 1, (Y0 + n) // x + 2, dtype=np.int64) * x + rx
    s = starts - Y0; e = s + lx
    s = np.clip(s, 0, n); e = np.clip(e, 0, n); keep = e > s
    np.add.at(diff, s[keep], 1); np.add.at(diff, e[keep], -1)
Vd = np.cumsum(diff[:n])
print("float vs int  : max|d| =", np.abs(Vf - Vi).max(), " means", Vf.mean(), Vi.mean())
print("int vs diff   : max|d| =", np.abs(Vi - Vd).max(), " means", Vi.mean(), Vd.mean())
print("var(float) %.3f var(int) %.3f var(diff) %.3f  mu=%.3f" % (Vf.var(ddof=1), Vi.var(ddof=1), Vd.var(ddof=1), (ell/xf).sum()))
print("ell: min %d max %d mean %.1f ; negatives: %d" % (ell.min(), ell.max(), ell.mean(), (ell <= 0).sum()))
print("a: min %.4f max %.4f" % (a.min(), a.max()))
