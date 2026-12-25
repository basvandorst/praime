"""Exact theta_0-measure of the edge event; quadrature over (phi, s) and lambda.

Model (h30, model2.py convention): lines m = 0,1,2,... above the tangent; line m holds lattice points at
positions theta_m + k (k integer, unit = point spacing) and the points above the curve are those in the OPEN
interval (-W_m/2, W_m/2), W_m = 2 sqrt(2 (m + phi)/lambda); theta_m = theta_0 + m s (mod 1).
Edge event: the first line with >= 1 point has >= 2 points.
Facts used (exact): with d_m = ||theta_m|| (distance to nearest integer), the sorted distances of the points to 0 are
d, 1-d, 1+d, 2-d, ...; so N_m >= 1 iff d_m < W_m/2, N_m >= 2 iff 1 - d_m < W_m/2.
Hence: W_m < 1 -> at most one point, nonempty iff theta_0 in arc A_m of length W_m centred at -m s;
       1 <= W_m < 2 -> always nonempty, >= 2 points iff theta_0 in arc B_m of length W_m - 1 centred at -m s + 1/2;
       W_m >= 2 -> always >= 2 points.
Let m1 = first m with W_m >= 1. P(edge | lambda, phi, s) = measure( B_{m1} \\ union_{m<m1} A_m ) over theta_0.
"""
import numpy as np, sys, json, time
from numpy.polynomial.legendre import leggauss

def split_arc(c, L):
    """arc of length L centred at c (mod 1) -> up to two intervals in [0,1): arrays (n,2,2) [start,end]."""
    c = np.mod(c, 1.0)
    a = c - L / 2; b = c + L / 2
    iv = np.zeros(c.shape + (2, 2))
    # case no wrap: a>=0 and b<=1
    nowrap = (a >= 0) & (b <= 1)
    iv[..., 0, 0] = np.where(nowrap, a, np.where(a < 0, 0.0, a))
    iv[..., 0, 1] = np.where(nowrap, b, np.where(a < 0, b, 1.0))
    iv[..., 1, 0] = np.where(nowrap, 0.0, np.where(a < 0, a + 1, 0.0))
    iv[..., 1, 1] = np.where(nowrap, 0.0, np.where(a < 0, 1.0, b - 1))
    # if L >= 1: full circle
    full = L >= 1
    iv[full, 0, 0] = 0.0; iv[full, 0, 1] = 1.0; iv[full, 1, :] = 0.0
    return iv

def union_len(st, en):
    """st, en: (rows, k) intervals (may be empty with en<=st). Returns union length per row."""
    order = np.argsort(st, axis=1)
    st = np.take_along_axis(st, order, 1); en = np.take_along_axis(en, order, 1)
    cur = np.full(st.shape[0], -1.0); tot = np.zeros(st.shape[0])
    for j in range(st.shape[1]):
        s = np.maximum(st[:, j], cur); e = en[:, j]
        tot += np.maximum(0.0, e - s)
        cur = np.maximum(cur, e)
    return tot

def pedge_given(lam, phi, s):
    """s: array. Returns P(edge | lam, phi, s) exactly for each s."""
    s = np.asarray(s, float)
    m1 = int(max(0, np.ceil(lam / 8 - phi - 1e-15)))
    Wm1 = 2 * np.sqrt(2 * (m1 + phi) / lam)
    if Wm1 >= 2:
        Biv = np.zeros(s.shape + (2, 2)); Biv[..., 0, 1] = 1.0; LB = 1.0
    else:
        LB = Wm1 - 1
        Biv = split_arc(-m1 * s + 0.5, LB * np.ones_like(s))
    if m1 == 0:
        return np.full(s.shape, LB)
    ms = np.arange(m1)
    W = 2 * np.sqrt(2 * (ms + phi) / lam)            # (m1,) all < 1
    centres = -np.outer(s, ms)                        # (Ns, m1)
    Aiv = split_arc(centres, np.broadcast_to(W, centres.shape))  # (Ns, m1, 2, 2)
    Aiv = Aiv.reshape(len(s), -1, 2)                 # (Ns, 2 m1, 2)
    # clip A-intervals to each of B's two intervals, then union
    pieces_st = []; pieces_en = []
    for bi in range(2):
        bs = Biv[:, bi, 0][:, None]; be = Biv[:, bi, 1][:, None]
        pieces_st.append(np.maximum(Aiv[:, :, 0], bs)); pieces_en.append(np.minimum(Aiv[:, :, 1], be))
    st = np.concatenate(pieces_st, 1); en = np.concatenate(pieces_en, 1)
    en = np.maximum(en, st)
    covered = union_len(st, en)
    return LB - covered

def pedge(lam, Ns=2048, nphi=16, s_grid=None):
    """P_edge(lam): midpoint grid in s, Gauss-Legendre in phi on each piece [max(0, lam/8-m), ...)."""
    if s_grid is None:
        s_grid = (np.arange(Ns) + 0.5) / Ns
    # phi breakpoints: m1 changes where phi = lam/8 - m
    bps = sorted(set([0.0, 1.0] + [lam / 8 - m for m in range(0, int(lam / 8) + 2) if 0 < lam / 8 - m < 1]))
    x, w = leggauss(nphi)
    tot = 0.0
    for a, b in zip(bps[:-1], bps[1:]):
        ph = (b - a) / 2 * x + (a + b) / 2; ww = (b - a) / 2 * w
        for p, wt in zip(ph, ww):
            tot += wt * pedge_given(lam, p, s_grid).mean()
    return tot

if __name__ == "__main__":
    Ns = int(sys.argv[1]) if len(sys.argv) > 1 else 2048
    nphi = int(sys.argv[2]) if len(sys.argv) > 2 else 16
    nlam = int(sys.argv[3]) if len(sys.argv) > 3 else 12
    lmax = float(sys.argv[4]) if len(sys.argv) > 4 else 256.0
    t0 = time.time()
    # exact part lambda <= 2: P = 1 - lam/4
    I0 = 1.5 * 2 ** (2 / 3) - 0.15 * 2 ** (5 / 3)
    # check P = 1 - lam/4 at a few points
    chk = [(l, pedge(l, Ns, nphi), 1 - l / 4) for l in (0.5, 1.0, 1.5, 2.0)]
    print("check lam<=2:", [(l, round(p, 6), round(e, 6)) for l, p, e in chk], flush=True)
    x, w = leggauss(nlam)
    I = I0; rows = []
    a = 2.0
    while a < lmax:
        b = min(2 * a, lmax)
        # integrate in t = log(lam)
        la, lb = np.log(a), np.log(b)
        tt = (lb - la) / 2 * x + (la + lb) / 2; ww = (lb - la) / 2 * w
        part = 0.0
        for t, wt in zip(tt, ww):
            lam = np.exp(t); P = pedge(lam, Ns, nphi)
            part += wt * lam ** (2 / 3) * P      # dlam = lam dt; lam^(-1/3) lam = lam^(2/3)
            rows.append((float(lam), float(P)))
        I += part
        print(f"[{a},{b}] part={part:.7f} I so far={I:.7f} t={time.time()-t0:.0f}s", flush=True)
        a = b
    Cv = 2 * I / np.pi ** 2
    out = dict(Ns=Ns, nphi=nphi, nlam=nlam, lmax=lmax, I0=I0, I=I, Cv=Cv, four_I_over_pi=4 * I / np.pi,
               cprime=2 ** (1 / 3) * Cv, rows=rows, seconds=time.time() - t0)
    json.dump(out, open(f"pedge_I_Ns{Ns}_nphi{nphi}_nlam{nlam}_L{int(lmax)}.json", "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != 'rows'}, indent=1))
