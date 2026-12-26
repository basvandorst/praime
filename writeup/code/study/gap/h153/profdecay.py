# gapH153: decay of the single-direction profile coefficients g_v(phi) (50-point grid), aggregated over directions, by lambda bin.
import math, numpy as np
from common import *
Y0 = 10**8
d = np.load(f"/tmp/claude-1000/s/369893850648/scratchpad/gapH144/tables_{Y0}.npz")
Q, Pp, Nn, S, F, M, kap = (d[k] for k in ("Q", "Pp", "Nn", "S", "F", "M", "kap"))
Gt = F - kap[:, None] * M; Gt = Gt - Gt.mean(1, keepdims=True)
lam = 2 * Nn ** 1.5 / math.sqrt(Y0 + 1)
C = np.abs(np.fft.rfft(Gt, axis=1)) / NPHI      # (D, 26)
for lo, hi in ((0, 0.1), (0.1, 0.5), (0.5, 2), (2, 8), (8, 40)):
    sel = (lam >= lo) & (lam < hi)
    a = C[sel, 1:25].sum(0); sl = np.polyfit(np.log(np.arange(2, 21)), np.log(a[1:20]), 1)[0]
    print(f"lambda in [{lo},{hi}): {sel.sum():5d} directions; sum|g^(k)| k=1..6: {np.round(a[:6],3).tolist()}; exponent on 2..20: {sl:.2f}; power share k=1: {(C[sel,1]**2).sum()/(C[sel,1:]**2).sum():.3f}")
# exclude the two boundary directions
sel = np.ones(len(lam), bool); sel[np.argmin(lam)] = False
a = C[sel, 1:25].sum(0); print("all but the lambda-min direction: exponent", round(np.polyfit(np.log(np.arange(2, 21)), np.log(a[1:20]), 1)[0], 2))
