"""J = int_0^inf mu^(-5/2) P_facet(mu) dmu from the Monte Carlo tables (two seeds pooled).
Trapezoid in ln mu on the grid (integrand mu^(-3/2) P), tail beyond the last grid point as
(2/3) mu_max^(-3/2) (P -> 1), head below the first point as 0 (P is 0 there).
C_3 = J / (2 zeta(3)).  Prediction: f_2(ball radius r) / (4 pi r^(3/2)) -> C_3.
"""
import json, numpy as np, sys
from math import pi
zeta3 = 1.2020569031595942
runs = [json.load(open(f)) for f in sys.argv[1:]]
mu = np.array([d["mu"] for d in runs[0]])
P = np.mean([[d["P_facet"] for d in r] for r in runs], axis=0)
n = sum(r[0]["n"] for r in runs)
se = np.sqrt(np.maximum(P * (1 - P), 1e-9) / np.array([sum(d["n"] for d in ds) for ds in zip(*runs)]))
Ek = np.mean([[d["Ek"] if d["Ek"] == d["Ek"] else 0 for d in r] for r in runs], axis=0)
lm = np.log(mu)
f = mu ** (-1.5) * P
J_grid = np.trapezoid(f, lm)
tail = (2 / 3) * mu[-1] ** (-1.5)           # P = 1 beyond the grid
tail_defect = (2 / 3) * mu[-1] ** (-1.5) * (1 - P[-1])  # size of the error if P stays at P[-1]
J = J_grid + tail
# statistical error: independent bins
dJ = np.sqrt(np.sum((np.gradient(lm) * mu ** (-1.5) * se) ** 2))
C3 = J / (2 * zeta3)
print(f"J_grid={J_grid:.5f} tail={tail:.5f} (defect bound {tail_defect:.5f}) J={J:.5f} +- {dJ:.5f} (stat)")
print(f"C_3 = J/(2 zeta(3)) = {C3:.5f} +- {dJ/(2*zeta3):.5f}")
# expected number of vertices per facet: E[k | facet] weighted by mu^(-5/2) P
K = np.trapezoid(mu ** (-1.5) * P * Ek, lm) + tail * Ek[-1]
print(f"mean facet vertex count (model, crude tail) = {K/J:.3f}")
# where the mass sits
cum = np.cumsum(np.concatenate([[0], np.diff(lm) * (f[1:] + f[:-1]) / 2]))
for q in (0.1, 0.5, 0.9):
    print(f"  {q:.0%} of J_grid below mu = {np.interp(q * J_grid, cum, mu):.3f}")
