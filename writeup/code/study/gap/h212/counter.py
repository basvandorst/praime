#!/usr/bin/env python3
"""h212 P1: the inequality displayed in section 252 / h209 section 6,
     |sum w e(phi)| << (sum w)/R + sum_{r=2}^R (1/r)|sum w e(r phi)|,
bounds the FIRST harmonic by the higher ones. Refute it: the density 1 + cos(2 pi phi) has
first harmonic exactly W/2 and every harmonic r >= 2 exactly 0.
Also exhibit the correct inequality (Vaaler / Erdos-Turan for the sawtooth) and check it numerically
on the same configurations, to show the fix is not vacuous.
Usage: counter.py out.json"""
import sys, json
import numpy as np

rng = np.random.default_rng(20261226)
out = sys.argv[1]
res = {}

# --- exact continuous statement: density 1 + cos(2 pi phi) on [0,1)
# hat(1) = 1/2 * W, hat(r) = 0 for r >= 2.  LHS = W/2, RHS = W/R.
res["continuous"] = {"first_harmonic_over_W": 0.5, "higher_harmonics": 0.0,
                     "RHS_over_W_at_R8": 1 / 8, "ratio_LHS_RHS": 0.5 / (1 / 8)}

# --- discrete version at the realised passage count, by inverse-cdf sampling of 1 + cos
def sample(P):
    # inverse cdf of F(t) = t + sin(2 pi t)/(2 pi) by bisection
    v = rng.random(P)
    lo = np.zeros(P); hi = np.ones(P)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        f = mid + np.sin(2 * np.pi * mid) / (2 * np.pi)
        hi = np.where(f > v, mid, hi); lo = np.where(f > v, lo, mid)
    return 0.5 * (lo + hi)

disc = {}
for P in (170, 1000, 10000, 100000):
    ph = sample(P)
    har = [abs(np.exp(2j * np.pi * r * ph).sum()) / P for r in range(1, 17)]
    R = 8
    rhs = 1 / R + sum(har[r - 1] / r for r in range(2, R + 1))
    disc[P] = {"h1": round(har[0], 4), "max_h2to8": round(max(har[1:8]), 4),
               "RHS_R8": round(rhs, 4), "LHS_over_RHS": round(har[0] / rhs, 3),
               "harmonics": [round(h, 4) for h in har]}
res["discrete_1plus_cos"] = disc

# --- control: a genuinely equidistributed set, where both sides are small
ctrl = {}
for P in (170, 10000):
    ph = rng.random(P)
    har = [abs(np.exp(2j * np.pi * r * ph).sum()) / P for r in range(1, 9)]
    ctrl[P] = {"h1": round(har[0], 4), "max_h2to8": round(max(har[1:]), 4)}
res["control_uniform"] = ctrl

# --- the CORRECT inequality (Vaaler): for the sawtooth psi and ANY points xi,
#     |sum_n psi(xi_n)| <= N/(R+1) + sum_{r=1}^R (1/(pi r) + 1/(R+1)) |sum_n e(r xi_n)|
# check it on the 1+cos configuration (where the first harmonic is large) and on the uniform one.
vaa = {}
for name, ph in (("1pluscos", sample(10000)), ("uniform", rng.random(10000))):
    N = len(ph)
    lhs = abs(((ph - np.floor(ph)) - 0.5).sum())
    for R in (8, 64):
        har = [abs(np.exp(2j * np.pi * r * ph).sum()) for r in range(1, R + 1)]
        rhs = N / (R + 1) + sum((1 / (np.pi * r) + 1 / (R + 1)) * har[r - 1] for r in range(1, R + 1))
        vaa[f"{name}_R{R}"] = {"LHS": round(float(lhs), 2), "RHS": round(float(rhs), 2),
                               "holds": bool(lhs <= rhs)}
res["vaaler_check"] = vaa

json.dump(res, open(out, "w"), indent=1)
print(json.dumps(res, indent=1))
