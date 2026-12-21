#!/usr/bin/env python3
"""Blind test at x = 2^22 as registered in REG_r3_2e22.md: variance-based class ratios r3, r5, r7 for the listed windows."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from origin2 import lam_window, singular_tail
from hclass3 import resid
j = int(sys.argv[1]); x = 1 << j; H = x // 2; hs = np.arange(1, H + 1)
S = singular_tail(hs, max(int(math.sqrt(H)) + 1, 200))
even = hs % 2 == 0
def vr(E, D, p):
    out = []
    for m in (even & (hs % p == 0), even & (hs % p != 0)):
        Ec = E[m]; out.append(((Ec - Ec.mean()) ** 2).sum() / D[m].sum())
    return out[0] / out[1]
print(f"x=2^{j}  window        r3      r5      r7")
for a in sys.argv[2:]:
    y0 = int(float(a[2:]) * x) if a.startswith('k:') else int(float(a))
    E, D = resid(lam_window(y0, x), y0, x, hs, S)
    print(f"{a:<14s} {vr(E,D,3):.4f}  {vr(E,D,5):.4f}  {vr(E,D,7):.4f}", flush=True)
