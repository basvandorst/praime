#!/usr/bin/env python3
"""gapH122 (loops 809-814): exact decomposition V(Y) = mu_model + P(Y) + Mix(Y) at single integer Y.

Hull: lower hull of b+(x) = (x, Y//x + 1), z < x <= A = isqrt(Y), i.e. lattice points with xy >= Y1 := Y+1.
Direction v = (q, p') primitive (edge vector (q, -p')), normal (p', q), n = q p', G = 2 sqrt(n Y1) = min of p'x + qy on xy = Y1,
lambda = 2 n^(3/2) / sqrt(Y1), tangent point x_v = sqrt(Y1 q / p').
Lattice lines p'x + qy = m, m = floor(G)+1+j, j >= 0 (m = G only if 4 n Y1 is a square: single point, no edge).
Points on the line: x == m * pbar (mod q) (pbar = p'^-1 mod q), spacing q; chord: p' x^2 - m x + q Y1 <= 0.
E_v (exact, Lemma 1 of the vertex manuscript): the first non-empty line holds >= 2 points.
Model indicator with exact widths W_j = sqrt(m_j^2 - G^2)/n (lattice units) and comb offset theta_j = theta_0 + j s',
s' = (pbar - 1/(2p'))/q:  f_v(phi') = mean over theta_0 of E;  P_v = mean over (phi', theta_0).
P(Y) = sum_v (f_v(phi'_v) - P_v)  [pure / depth-phase part];  Mix(Y) = sum_v (E_v - f_v(phi'_v))  [shift-coupled part].
usage: mix_decomp.py Y0 step count Lambda
"""
import sys, math, json
import numpy as np

def lower_hull(pts):
    h = []
    for p in pts:
        while len(h) >= 2:
            (x1, y1), (x2, y2) = h[-2], h[-1]
            if (x2 - x1) * (p[1] - y1) - (y2 - y1) * (p[0] - x1) <= 0:
                h.pop()
            else:
                break
        h.append(p)
    return h

def band_hull_dirs(Y):
    A = math.isqrt(Y); z = int(round(Y ** (1 / 3)))
    pts = [(x, Y // x + 1) for x in range(z + 1, A + 1)]
    h = lower_hull(pts)
    dirs = set()
    for (x1, y1), (x2, y2) in zip(h[:-1], h[1:]):
        g = math.gcd(x2 - x1, y1 - y2); dirs.add(((x2 - x1) // g, (y1 - y2) // g))
    return len(h) - 1, dirs

def count_line(pp, q, Y1, m, pbar):
    """number of integers x with p' x^2 - m x + q Y1 <= 0 and x == m*pbar (mod q)."""
    disc = m * m - 4 * pp * q * Y1
    if disc < 0: return 0
    s = math.isqrt(disc)
    # exact bounds: x_lo = ceil((m - sqrt(disc))/(2p')), x_hi = floor((m + sqrt(disc))/(2p'))
    pol = lambda x: pp * x * x - m * x + q * Y1
    x_hi = (m + s) // (2 * pp)            # <= floor(x_+), off by at most one
    if pol(x_hi + 1) <= 0: x_hi += 1
    x_lo = -((-(m - s)) // (2 * pp))      # >= ceil(x_-), off by at most one
    if x_lo > 0 and pol(x_lo - 1) <= 0: x_lo -= 1
    if x_hi < x_lo: return 0
    r = (m * pbar) % q
    first = x_lo + ((r - x_lo) % q)
    if first > x_hi: return 0
    return (x_hi - first) // q + 1

NTH = 512; NPH = 32
TH = (np.arange(NTH) + 0.5) / NTH
PH = (np.arange(NPH) + 0.5) / NPH

def model_means(G, n, s, m0, Y1):
    """f(phi'_actual) and P = mean over phi' for one direction; exact widths from the line values m_j = floor(G)+1+j."""
    # actual phi' = m0+1 - G in (0,1]
    def Emean(phi_arr):
        # phi_arr shape (k,), returns mean over theta of E for each phi
        k = len(phi_arr)
        first = np.zeros((k, NTH), bool); edge = np.zeros((k, NTH), bool)
        for j in range(60):
            d = (j + phi_arr)[:, None]              # depth above the minimum
            W = np.sqrt(d * (2 * G + d)) / n          # exact width in lattice units: sqrt((G+d)^2 - G^2)/n
            th = np.abs(((TH[None, :] + j * s) + 0.5) % 1.0 - 0.5)
            ne = th <= W / 2; two = (1 - th) <= W / 2
            edge |= ne & ~first & two; first |= ne
            if first.all(): break
        return edge.mean(axis=1)
    phi_act = m0 + 1 - G
    f = Emean(np.array([phi_act]))[0]
    P = Emean(PH).mean()
    return f, P

def run(Y, Lam):
    Y1 = Y + 1; A = math.isqrt(Y); z = int(round(Y ** (1 / 3)))
    nmax = int((Lam * math.sqrt(Y1) / 2) ** (2 / 3))
    Vtrue, hdirs = band_hull_dirs(Y)
    rows = []   # per direction: q, pp, E, f, P, lam, inband
    q = 1
    while q * q <= nmax:
        pbar = pow(q, -1, q) if q == 1 else None
        for pp in range(q, nmax // q + 1):
            if math.gcd(pp, q) != 1: continue
            xv2 = Y1 * q / pp
            if not (z * z < xv2 <= A * A + 2 * A + 1): continue
            n = q * pp
            pb = 0 if q == 1 else pow(pp, -1, q)
            G2 = 4 * n * Y1; m0 = math.isqrt(G2)
            if m0 * m0 == G2:        # tangent lattice point: line m0 holds one point, not an edge
                E = 0; rows.append((q, pp, E, None, None, n)); continue
            G = math.sqrt(G2)
            E = None
            for j in range(100):
                c = count_line(pp, q, Y1, m0 + 1 + j, pb)
                if c >= 1:
                    E = 1 if c >= 2 else 0; break
            s = (pb - 1 / (2 * pp)) / q
            f, P = model_means(G, n, s, m0, Y1)
            rows.append((q, pp, E, f, P, n))
        q += 1
    E = np.array([r[2] for r in rows], float)
    f = np.array([r[3] if r[3] is not None else 0.0 for r in rows])
    P = np.array([r[4] if r[4] is not None else 0.0 for r in rows])
    qs = np.array([r[0] for r in rows])
    Eset = set((r[0], r[1]) for r in rows if r[2] == 1)
    lam = np.array([2 * r[5] ** 1.5 / math.sqrt(Y1) for r in rows])
    out = dict(Y=Y, Lam=Lam, D=len(rows), V_true=Vtrue, V_model=int(E.sum()), mu_model=float(P.sum()),
               P=float((f - P).sum()), Mix=float((E - f).sum()),
               hull_not_E=len(hdirs - Eset), E_not_hull=len(Eset - hdirs),
               law=0.692543 * Y ** (1 / 3) * math.log(A / z))
    # per-q mixed sums
    perq = {}
    for qq in np.unique(qs):
        m = qs == qq
        perq[int(qq)] = dict(count=int(m.sum()), Mix_q=float((E[m] - f[m]).sum()), P_q=float((f[m] - P[m]).sum()))
    out['perq'] = perq
    return out

if __name__ == '__main__':
    Y0 = int(float(sys.argv[1])); step = int(sys.argv[2]); cnt = int(sys.argv[3]); Lam = float(sys.argv[4])
    res = []
    for i in range(cnt):
        Y = Y0 + i * step
        o = run(Y, Lam); res.append(o)
        print(f"Y={Y} D={o['D']} V_true={o['V_true']} V_model={o['V_model']} mu={o['mu_model']:.1f} law={o['law']:.1f} "
              f"P={o['P']:.2f} Mix={o['Mix']:.2f} hull-E={o['hull_not_E']} E-hull={o['E_not_hull']}", flush=True)
    json.dump(res, open(f'mix_{Y0}_{cnt}.json', 'w'))
