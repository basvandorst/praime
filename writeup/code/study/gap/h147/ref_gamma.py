# Referee h139 item 4: a(beta; gamma) as a function of gamma at fixed beta: convex, piecewise linear, slope -k_min^2,
# |da/dgamma| <= k_min^2 <= (3/2)^(2/3) gamma^(-2/3). Checked with the exact hull model (own code from ref_formula.py) at R = 30.
import numpy as np, json, sys
R = 30.0; W = int(1.5 * R + 3); kk = np.arange(1, W + 1)
def a_of(beta, gamma):
    def vertex(alpha):
        hk = np.floor(alpha + kk * kk * gamma - kk * beta); hm = np.floor(alpha + kk * kk * gamma + kk * beta)
        return (np.outer(kk, hm) + np.outer(hk, kk)).min() >= 1
    lo, hi = 0.0, 1.0 - 1e-15
    if vertex(lo): return 0.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if vertex(mid): hi = mid
        else: lo = mid
    return hi
rng = np.random.default_rng(1147); g0 = 4.0 / R**2
worst_conv = 0.0; slope_ok = 0; n = 0; maxratio = 0.0
for b in rng.random(300):
    gs = g0 * (1 + 0.5 * np.arange(0, 11) / 10)          # gamma from g0 to 1.5 g0
    av = np.array([a_of(b, g) for g in gs])
    # convexity: second differences >= 0 (up to fp noise)
    d2 = av[2:] - 2 * av[1:-1] + av[:-2]; worst_conv = min(worst_conv, d2.min())
    # slope at g0 by a tiny step, vs -kmin^2 at (b, g0)
    e = 1e-9 * g0; s = (a_of(b, g0 + e) - a_of(b, g0 - e)) / (2 * e)
    w = np.mod(kk * b, 1.0); v = kk * kk * g0 + np.minimum(w, 1 - w); kmin = kk[int(v.argmin())]
    if abs(s + kmin**2) < 0.5: slope_ok += 1
    n += 1; maxratio = max(maxratio, abs(s) * g0 ** (2 / 3))
res = dict(R=R, gamma0=g0, n=n, min_second_difference=float(worst_conv), slope_equals_minus_kmin2=slope_ok,
           max_abs_slope_times_g23=float(maxratio), lipschitz_bound_1_3104=(1.5) ** (2 / 3))
print(json.dumps(res)); json.dump(res, open('ref_gamma.json', 'w'))
