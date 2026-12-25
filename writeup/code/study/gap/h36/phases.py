"""Exact direction-by-direction edge criterion for the hyperbola ab = Y (strictly above), band (Y^0.41, sqrt Y].
For each primitive direction (q, p') with tangent point x* in the band and lambda <= LMAX:
  G = 2 sqrt(Y q p'); lattice lines p' a + q b = m, m > G; points strictly above the curve on line m:
  a = m p'^-1 mod q, a in (a-, a+), a+- = (m -+ sqrt(m^2 - 4 n Y)) / (2 p'), n = q p'.
  edge iff the first non-empty line carries >= 2 such points.
Checks against the actual hull edge directions; records phi = m0 - G, theta0, s = (p'^-1 mod q)/q.
Usage: phases.py Y [LMAX]"""
import sys, json
from math import isqrt, gcd, log, sqrt
import numpy as np

def lower_hull(pts):
    H = []
    for q in pts:
        while len(H) >= 2:
            (x0, y0), (x1, y1) = H[-2], H[-1]
            if (x1 - x0) * (q[1] - y0) - (y1 - y0) * (q[0] - x0) <= 0: H.pop()
            else: break
        H.append(q)
    return H

def points_on_line(Y, q, pp, m):
    """integers a with p' a + q b = m for some integer b and p' a^2 - m a + q Y < 0 (strictly above)"""
    disc = m * m - 4 * q * pp * Y
    if disc <= 0: return []
    s = isqrt(disc)
    # a in ((m - sqrt)/(2p'), (m + sqrt)/(2p')) open
    lo = (m - s) // (2 * pp)      # candidates from lo to hi
    hi = (m + s) // (2 * pp) + 1
    inv = pow(pp, -1, q) if q > 1 else 0
    a0 = (m * inv) % q
    # first a >= lo with a ≡ a0 mod q
    a = lo + ((a0 - lo) % q)
    out = []
    while a <= hi:
        if pp * a * a - m * a + q * Y < 0: out.append(a)
        a += q
    return out

def run(Y, LMAX=6.0):
    A = isqrt(Y); z = int(round(Y ** 0.41))
    aa = list(range(z + 1, A + 1)); bb = [Y // a + 1 for a in aa]
    H = lower_hull(list(zip(aa, bb)))
    hull_dirs = {}
    for (x0, y0), (x1, y1) in zip(H[:-1], H[1:]):
        dx, dy = x1 - x0, y0 - y1; g = gcd(dx, dy)
        hull_dirs[(dx // g, dy // g)] = (x0, x1)
    # enumerate primitive directions with x* in band and lambda <= LMAX
    nmax = int((LMAX * sqrt(Y) / 2) ** (2 / 3)) + 1
    recs = []; pred_edges = set()
    for q in range(1, isqrt(nmax) + 1):
        for pp in range(q, nmax // q + 1):
            if gcd(q, pp) != 1: continue
            n = q * pp
            xs = sqrt(Y * q / pp)
            if not (z < xs <= A): continue
            lam = 2 * n ** 1.5 / sqrt(Y)
            if lam > LMAX: continue
            G2 = 4 * n * Y; g0 = isqrt(G2)
            m0 = g0 + 1  # first integer > G (G irrational unless square)
            G = 2 * sqrt(n * Y); phi = m0 - G
            inv = pow(pp, -1, q) if q > 1 else 0
            s = inv / q
            m = m0; first = None; k = 0
            while k < 60:
                pts = points_on_line(Y, q, pp, m)
                if pts:
                    first = (m, pts); break
                m += 1; k += 1
            if first is None: continue
            m1, pts = first
            edge = len(pts) >= 2
            # theta0: position of the line's points relative to x*, in spacing units, mod 1
            theta0 = ((pts[0] - xs) / q) % 1.0
            if edge: pred_edges.add((q, pp))
            recs.append((q, pp, lam, phi, theta0, s, int(edge), m1 - m0))
    pred_in = {d for d in pred_edges}
    hull_in = {d for d in hull_dirs}
    # compare only within the lambda range: hull edges whose lambda <= LMAX
    def lam_of(d):
        q, pp = d; return 2 * (q * pp) ** 1.5 / sqrt(Y)
    hull_small = {d for d in hull_in if lam_of(d) <= LMAX}
    only_pred = sorted(pred_in - hull_small); only_hull = sorted(hull_small - pred_in)
    R = np.array([(r[2], r[3], r[4], r[5], r[6]) for r in recs])
    def ks(x):
        x = np.sort(x); n = len(x)
        return float(max(np.max(x - np.arange(n) / n), np.max(np.arange(1, n + 1) / n - x)))
    out = dict(Y=Y, LMAX=LMAX, hull_vertices=len(H), hull_edges_in_range=len(hull_small), predicted_edges=len(pred_in),
               only_pred=len(only_pred), only_hull=len(only_hull), examples_only_pred=only_pred[:5], examples_only_hull=only_hull[:5],
               n_directions=len(recs), ks_phi=round(ks(R[:, 1]), 4), ks_theta0=round(ks(R[:, 2]), 4), ks_s=round(ks(R[:, 3]), 4),
               corr_phi_theta0=round(float(np.corrcoef(R[:, 1], R[:, 2])[0, 1]), 4),
               edge_frac_by_lambda=[(lo, round(float(R[(R[:, 0] >= lo) & (R[:, 0] < lo + 1), 4].mean()), 3), int(((R[:, 0] >= lo) & (R[:, 0] < lo + 1)).sum())) for lo in range(0, int(LMAX))],
               model_1_minus_lambda_over_4=[(lo, round(1 - (lo + 0.5) / 4, 3)) for lo in range(0, 2)])
    np.save(f"recs_{Y}.npy", np.array(recs, dtype=float))
    return out

if __name__ == "__main__":
    Y = int(float(sys.argv[1])); L = float(sys.argv[2]) if len(sys.argv) > 2 else 6.0
    print(json.dumps(run(Y, L)))
