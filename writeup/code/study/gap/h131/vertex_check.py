# gapH131 Task A: exact vertex-local form of the edge rule and the coupling of the comb position to the depth phase.
# At vertex P_i = (x_i, y_i), eps_i = x_i y_i - (Y+1) >= 0.  For a primitive direction v = (q, p'):
#   the point P_i + (q, -p') lies in {xy >= Y+1}  iff  p' <= y_i - (Y+1)/(x_i + q)   (trivial)
#                                                  iff  W_v(delta_v) >= 1 + eps_i / n_v   (chord form, derived),
#   where delta_v = p' x_i + q y_i - 2 sqrt(n_v (Y+1)) is the depth of P_i's line and W^2 = 8 delta/lambda + (delta/n)^2.
#   The right edge at P_i is the direction maximising p'/q under that condition (convexity: a far point in the region implies the near one).
#   The signed position of P_i on its chord (lattice units from the chord centre) is u_v = (p' x_i - q y_i)/(2 n_v) = -sqrt(W_v^2/4 - eps_i/n_v).
# Checks: argmax reproduces every right edge; chord form equals the trivial form for the edge and for p'+1; u formula exact.
import sys, math, numpy as np
from math import gcd
from common import hull_edges
Y = int(float(sys.argv[1])); Y1 = Y + 1
hull, edges = hull_edges(Y)
A = int(math.floor(Y ** 0.5))
bad_arg = 0; bad_chord = 0; bad_u = 0; checked = 0; maxerr_u = 0.0
for i in range(len(hull) - 1):
    xi, yi = hull[i]; eps = xi * yi - Y1
    q_e, p_e, k_e, _ = edges[i]
    # argmax of p'/q over q with the near point in the region
    best = (0, 1)   # p', q
    Qmax = min(A - xi, 50 * q_e + 50)
    for q in range(1, Qmax + 1):
        # p' <= y_i - Y1/(x_i+q)  <=>  p' (x_i + q) <= x_i y_i + q y_i - Y1 = q y_i + eps
        pmax = (q * yi + eps) // (xi + q)
        if pmax >= 1 and pmax * best[1] > best[0] * q: best = (pmax, q)
    pb, qb = best; g = gcd(pb, qb); pb //= g; qb //= g
    if (qb, pb) != (q_e, p_e): bad_arg += 1
    # chord form: a_v = q y_i - p' x_i, a_v^2 = n^2 W^2 - 4 n eps (identity); near point in region iff a_v >= n - eps
    for (q, p, expect) in ((q_e, p_e, True), (q_e, p_e + 1, False)):
        n = q * p; G = 2 * math.sqrt(n * Y1); delta = p * xi + q * yi - G
        lam = 2 * n ** 1.5 / math.sqrt(Y1)
        W2 = 8 * delta / lam + (delta / n) ** 2
        a = q * yi - p * xi
        if abs(a * a - (n * n * W2 - 4 * n * eps)) > 1e-6 * max(1.0, a * a): bad_chord += 1
        triv_ok = p * (xi + q) <= q * yi + eps
        if (a >= n - eps) != triv_ok or triv_ok != expect: bad_chord += 1
        if expect:
            if a < 0: bad_u += 1
            u = (p * xi - q * yi) / (2 * n)
            u_pred = -math.sqrt(max(W2 / 4 - eps / n, 0.0))
            maxerr_u = max(maxerr_u, abs(u - u_pred))
            if abs(u - u_pred) > 1e-6: bad_u += 1
    checked += 1
print(f"Y={Y}: vertices checked {checked}; argmax != actual right edge: {bad_arg}; identity/equivalence failures: {bad_chord}; a<0 or u-formula violations: {bad_u} (max err {maxerr_u:.2e})")
print("fraction of vertices with eps_i > n_e (chord form W >= 1 + eps/n not the operative form):", float(np.mean([ (hull[i][0]*hull[i][1]-Y1) > edges[i][0]*edges[i][1] for i in range(len(hull)-1)])))
# distribution of eps_i / n_e (edge direction) and of kappa-related quantities
r = []
for i in range(len(hull) - 1):
    xi, yi = hull[i]; eps = xi * yi - Y1; q_e, p_e, k_e, _ = edges[i]
    r.append(eps / (q_e * p_e))
r = np.array(r)
print(f"eps_i/n_e over vertices: mean {r.mean():.3f} median {np.median(r):.3f} 90% {np.quantile(r, .9):.3f} max {r.max():.3f}")
