# gapH131 (loops 857-862): common tools.  Convention of h100/h120/h127: lower hull of {(a, floor(Y/a)+1): Y^0.41 < a <= sqrt Y}.
# Directions v = (q, p') primitive, q <= p' < Y^0.18 q, n = q p' <= n_max (LAMBDA = 40), lambda_v = 2 n^1.5 / sqrt(Y+1),
# G_v = 2 sqrt(n (Y+1)), depth phase phi_v = {-G_v}, shift s_v = (p'^{-1} mod q)/q.
# Profiles by theta-grid simulation of the comb model (same model as hullmodel.f_exact):
#   line j: lattice length W_j = sqrt(8 (j+phi)/lambda + ((j+phi)/n)^2); comb centre c_j = theta + j s (mod 1);
#   k_j = #{t in Z: |c_j + t| <= W_j/2}; first j with k_j >= 1: E = [k_j >= 2], excess length (k_j - 1).
#   f_v(phi) = mean_theta E,  m_v(phi) = mean_theta (k_j - 1).
import math, numpy as np
from math import gcd, isqrt
BETA = 0.41; LAMBDA = 40.0; NPHI = 50; NTH = 128

def hull_edges(Y):
    """vertices and edges of the lower hull; edge = (q, p', k, x_mid), ell = q (k-1)"""
    z = Y ** BETA; A = Y ** 0.5
    a = np.arange(int(math.floor(z)) + 1, int(math.floor(A)) + 1, dtype=np.int64)
    b = (Y // a) + 1
    hull = []
    for p in zip(a.tolist(), b.tolist()):
        while len(hull) >= 2:
            o, q = hull[-2], hull[-1]
            if (q[0] - o[0]) * (p[1] - o[1]) - (q[1] - o[1]) * (p[0] - o[0]) <= 0: hull.pop()
            else: break
        hull.append(p)
    edges = []
    for i in range(len(hull) - 1):
        dx = hull[i + 1][0] - hull[i][0]; dy = hull[i][1] - hull[i + 1][1]; g = gcd(dx, dy)
        edges.append((dx // g, dy // g, g + 1, 0.5 * (hull[i][0] + hull[i + 1][0])))
    return hull, edges

def directions(Y0):
    Yp0 = Y0 + 1
    n_max = int((LAMBDA * math.sqrt(Yp0) / 2) ** (2 / 3))
    smax = Y0 ** (1 - 2 * BETA)
    dirs = []
    for q in range(1, isqrt(n_max) + 1):
        for p in range(q, min(int(smax * q) + 1, n_max // q) + 1):
            if p / q >= smax or gcd(q, p) != 1: continue
            dirs.append((q, p))
    dirs.sort(key=lambda v: v[0] * v[1])
    Q = np.array([v[0] for v in dirs], dtype=np.int64); Pp = np.array([v[1] for v in dirs], dtype=np.int64)
    PB = np.array([pow(int(p), -1, int(q)) if q > 1 else 0 for q, p in dirs], dtype=np.int64)
    return Q, Pp, Q * Pp, PB / Q, n_max

def phases(Y, Nn):
    Y1 = Y + 1
    G = 2 * np.sqrt(Nn.astype(float) * Y1)
    return (-G) % 1.0, 2 * Nn ** 1.5 / math.sqrt(Y1)

def profiles(lam, s, n, phis=None, nth=NTH):
    """f(phi), m(phi) on the phi grid for one direction (theta-grid simulation)."""
    if phis is None: phis = (np.arange(NPHI) + 0.5) / NPHI
    th = (np.arange(nth) + 0.5) / nth
    PH, TH = np.meshgrid(phis, th, indexing='ij')          # (NPHI, nth)
    E = np.zeros_like(PH); K1 = np.zeros_like(PH); done = np.zeros(PH.shape, bool)
    j = 0
    while not done.all():
        d = j + PH
        W = np.sqrt(8 * d / lam + (d / n) ** 2)
        c = (TH + j * s) % 1.0
        k = np.floor(W / 2 - c) - np.ceil(-W / 2 - c) + 1
        k = np.maximum(k, 0)
        new = (~done) & (k >= 1)
        E[new] = (k[new] >= 2); K1[new] = k[new] - 1
        done |= new
        j += 1
        if j > 200: break
    return E.mean(1), K1.mean(1)

def profile_tables(lam, S, Nn):
    """f_v(phi_b), m_v(phi_b) for all directions: arrays (D, NPHI)"""
    D = len(lam); F = np.zeros((D, NPHI)); M = np.zeros((D, NPHI))
    for i in range(D):
        F[i], M[i] = profiles(float(lam[i]), float(S[i]), int(Nn[i]))
    return F, M

def interp_rows(T, phi):
    """evaluate per-direction table T (D, NPHI) at phi (D,) by linear interpolation on the periodic grid"""
    g = phi * NPHI - 0.5
    i0 = np.floor(g).astype(int); w = g - i0
    a = T[np.arange(len(phi)), i0 % NPHI]; b = T[np.arange(len(phi)), (i0 + 1) % NPHI]
    return a * (1 - w) + b * w
