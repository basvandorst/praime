#!/usr/bin/env python3
"""Origin deficit, loop 3: many shifted windows k = y/x, regressors u = H x / D (= 1/ln_eff^2), v = sqrt(u).
Fit e = A + B v + C u on k >= 1 (all x pooled, per-x intercept allowed), predict k = 0, report residual."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from origin2 import measure, singular_tail

ks = [1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 768, 1024, 1536, 2048]
j0, j1 = int(sys.argv[1]), int(sys.argv[2])
rows = []
for j in range(j0, j1 + 1):
    x = 1 << j; H = x // 2
    hs = np.arange(1, H + 1)
    S_tail = singular_tail(hs, max(int(math.sqrt(H)) + 1, 200))
    for k in [0] + ks:
        e, se, D = measure(k * x, x, S_tail, hs)
        u = H * x / D
        rows.append((j, k, e, u, se))
        print(f"2^{j} k={k:<5d} e={e:.5f} u={u:.5f} sumE/sqrtD={se:+.3f}", flush=True)
rows = np.array(rows)
np.save('origin3_rows.npy', rows)
# fit on k >= 1
m = rows[:, 1] >= 1
X = np.column_stack([np.ones(m.sum()), np.sqrt(rows[m, 3]), rows[m, 3]])
coef, res, *_ = np.linalg.lstsq(X, rows[m, 2], rcond=None)
pred = X @ coef
resid = rows[m, 2] - pred
print(f"\nfit e = A + B sqrt(u) + C u on k>=1: A={coef[0]:.4f} B={coef[1]:.4f} C={coef[2]:.4f}  rms resid {resid.std():.5f} (n={m.sum()})")
for j in range(j0, j1 + 1):
    r0 = rows[(rows[:, 0] == j) & (rows[:, 1] == 0)][0]
    p0 = coef[0] + coef[1] * math.sqrt(r0[3]) + coef[2] * r0[3]
    # residual scatter of the k=1..4 windows at this x, for scale
    sel = (rows[:, 0] == j) & (rows[:, 1] >= 1) & (rows[:, 1] <= 4)
    print(f"2^{j}: origin e={r0[2]:.5f} predicted {p0:.5f} residual {r0[2]-p0:+.5f} ({100*(r0[2]-p0)/r0[2]:+.2f} % of e; in units of D: {100*(r0[2]-p0):+.2f} % of D)")
