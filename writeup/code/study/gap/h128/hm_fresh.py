# gapH120 (loop 798): decomposition of the hull vertex count V(Y) into mean + pure part + mixed part, with the pure
# part split into its s-averaged (smooth) half and its arithmetic half.
#   V(Y): exact vertex count of the lower hull of {(a, floor(Y/a)+1): Y^0.41 < a <= sqrt Y}  (h100 convention).
#   Directions v = (q, p') primitive, q <= p' < Y^0.18 q, n = q p', lambda_v = 2 n^{3/2} / sqrt(Y+1) <= LAMBDA.
#   Line m (integer) in direction v: p' x + q y = m, m >= G_v = 2 sqrt(n (Y+1)).  First line m_1 = ceil(G_v),
#   depth phase phi_v = m_1 - G_v = {-G_v}.  Lattice x on line m: x = m pbar (mod q).  Chord of line m inside
#   xy >= Y+1: |x - m/(2p')| <= sqrt(m^2 - 4 n (Y+1)) / (2 p').
#   F_v = 1 iff the first non-empty line holds >= 2 lattice points of the region (exact integer test).
#   f_v(phi) = theta-average of the model indicator at (lambda_v, s_v): exact union-of-arcs measure.
#   fbar_lambda(phi) = s-average of f: exact theta-integral of a union-of-arcs measure in s (vectorised).
#   P_v = int_0^1 f_v, Pbar(lambda) = int_0^1 fbar_lambda.
# Output: per Y: V, V_model = sum F_v, sum P_v, P_pure = sum (f_v(phi_v) - P_v), P_smooth = sum (fbar(phi_v) - Pbar),
#   P_arith = P_pure - P_smooth, Mix = sum (F_v - f_v(phi_v)); summary statistics.
import sys, json, math, time
import numpy as np
from math import gcd, isqrt

Y0 = int(float(sys.argv[1])); NY = int(sys.argv[2]) if len(sys.argv) > 2 else 20
LAMBDA = 40.0; BETA = 0.41; NTH = 384; NPHI = 96
rng = np.random.default_rng(12821)
HY = int(200 * math.sqrt(Y0))
Ys = sorted(int(y) for y in Y0 + rng.integers(0, HY, NY))

def hull_V(Y):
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
    return len(hull)

# ---------- direction set ----------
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
Nn = Q * Pp
PBAR_ = np.array([pow(int(p), -1, int(q)) if q > 1 else 0 for q, p in dirs], dtype=np.int64)
S = PBAR_ / Q
D = len(dirs)
print(f"Y0={Y0} directions D={D} n_max={n_max} slope<{smax:.2f}", flush=True)

# ---------- exact theta-average f(phi; lambda, s) ----------
def union_measure(iv):
    """measure of a union of intervals [a,b] on the line"""
    iv = sorted(iv); tot = 0.0; cur_a = None; cur_b = -1e9
    for a, b in iv:
        if b <= a: continue
        if a > cur_b:
            if cur_a is not None: tot += cur_b - cur_a
            cur_a, cur_b = a, b
        else: cur_b = max(cur_b, b)
    if cur_a is not None: tot += cur_b - cur_a
    return tot

def arc_pieces(c, h):
    """arc centred at c (mod 1) of half-width h < 1/2 as intervals inside [0,1)"""
    c = c % 1.0; out = []
    lo, hi = c - h, c + h
    out.append((max(lo, 0.0), min(hi, 1.0)))
    if lo < 0: out.append((lo + 1.0, 1.0))
    if hi > 1: out.append((0.0, hi - 1.0))
    return out

def f_exact(lam, s, phi, n=None):
    """theta-measure of the edge event: first non-empty line has >= 2 points.  W_j = sqrt(8 (j+phi)/lam + ((j+phi)/n)^2)."""
    j = 0
    while True:
        d = j + phi
        W = math.sqrt(8 * d / lam + ((d / n) ** 2 if n else 0.0))
        if W >= 1: break
        j += 1
    if W >= 2: Bp = [(0.0, 1.0)]
    else: Bp = arc_pieces(-j * s + 0.5, (W - 1) / 2)
    if j == 0: return min(1.0, W - 1)
    pieces = []
    for i in range(j):
        d = i + phi
        Wi = math.sqrt(8 * d / lam + ((d / n) ** 2 if n else 0.0))
        Ai = arc_pieces(-i * s, Wi / 2)
        for (a, b) in Ai:
            for (c, e) in Bp:
                lo, hi = max(a, c), min(b, e)
                if hi > lo: pieces.append((lo, hi))
    return sum(e - c for c, e in Bp) - union_measure(pieces)

# ---------- s-averaged fbar(phi; lambda), vectorised over (lambda, phi) pairs ----------
def fbar_batch(lams, phis):
    lams = np.asarray(lams, float); phis = np.asarray(phis, float)
    out = np.zeros(len(lams))
    # j1 = first j with 8 (j+phi)/lam >= 1
    j1 = np.maximum(0, np.ceil(lams / 8 - phis)).astype(int)
    W1 = np.sqrt(8 * (j1 + phis) / lams)
    m0 = j1 == 0
    out[m0] = np.minimum(1.0, W1[m0] - 1)
    for J in np.unique(j1[~m0]):
      idx_all = np.where(j1 == J)[0]
      for idx in np.array_split(idx_all, max(1, len(idx_all) // 300 + 1)):
        lam = lams[idx]; phi = phis[idx]; W = W1[idx]
        b = np.minimum(W - 1, 1.0)                       # length of B (centred at 1/2)
        # theta grid inside B
        tgrid = 0.5 + b[:, None] * ((np.arange(NTH) + 0.5) / NTH - 0.5)   # (B, NTH)
        # arcs in s: for i = 1..J (i = J - j), length ell_i = W_{J-i}, pieces m = 0..i-1: centre (theta+m)/i, half-width ell_i/(2i)
        starts = []; ends = []
        for i in range(1, J + 1):
            d = (J - i) + phi
            ell = np.sqrt(8 * d / lam)                   # < 1
            h = (ell / (2 * i))[:, None]
            for m in range(i):
                c = ((tgrid + m) / i) % 1.0
                lo = c - h; hi = c + h
                starts += [np.maximum(lo, 0.0), np.where(lo < 0, lo + 1.0, 0.0), np.zeros_like(lo)]
                ends += [np.minimum(hi, 1.0), np.where(lo < 0, 1.0, 0.0), np.where(hi > 1, hi - 1.0, 0.0)]
        A = np.stack(starts, -1); E = np.stack(ends, -1)   # (B, NTH, K)
        order = np.argsort(A, axis=-1)
        A = np.take_along_axis(A, order, -1); E = np.take_along_axis(E, order, -1)
        run = np.maximum.accumulate(E, axis=-1)
        prev = np.concatenate([np.zeros_like(run[..., :1]), run[..., :-1]], -1)
        cov = np.maximum(0.0, E - np.maximum(A, prev)).sum(-1)   # (B, NTH): measure of s excluded
        g = 1.0 - cov
        out[idx] = b * g.mean(-1)
    return out

# ---------- Pbar(lambda) on a grid ----------
t0 = time.time()
lgrid = np.exp(np.linspace(math.log(0.005), math.log(LAMBDA * 1.02), 500))
pg = (np.arange(NPHI) + 0.5) / NPHI
PB = fbar_batch(np.repeat(lgrid, NPHI), np.tile(pg, len(lgrid))).reshape(len(lgrid), NPHI).mean(1)
def Pbar(lam): return np.interp(np.log(lam), np.log(lgrid), PB)
print("Pbar grid", round(time.time() - t0, 1), "s; Pbar(1)=%.4f Pbar(2)=%.4f Pbar(4)=%.4f" % (Pbar(1.0), Pbar(2.0), Pbar(4.0)), flush=True)

# ---------- per-direction P_v (at Y0) ----------
t0 = time.time()
lam0 = 2 * Nn ** 1.5 / math.sqrt(Yp0)
Pv = np.array([np.mean([f_exact(l, s, ph, n) for ph in pg]) for l, s, n in zip(lam0, S, Nn)])
print("P_v", round(time.time() - t0, 1), "s; sum P_v = %.2f, sum Pbar = %.2f" % (Pv.sum(), Pbar(lam0).sum()), flush=True)
hi = lam0 >= LAMBDA / 2
tail_est = 0.66 * Pv[hi].sum()

# ---------- exact indicator F_v ----------
def F_exact(q, p, pbar, n, Y1):
    """1 iff the first lattice line p'x+qy=m (m >= 2 sqrt(n Y1)) meeting xy >= Y1 holds >= 2 lattice points there."""
    G = 2 * math.sqrt(n * Y1)
    m = math.ceil(G)
    if m * m < 4 * n * Y1: m += 1
    while True:
        disc = m * m - 4 * n * Y1
        if disc >= 0:
            r = math.sqrt(disc)
            xlo = (m - r) / (2 * p); xhi = (m + r) / (2 * p)
            x0 = (m * pbar) % q if q > 1 else 0
            klo = math.ceil((xlo - x0) / q) - 1; khi = math.floor((xhi - x0) / q) + 1
            cnt = 0
            for k in range(klo, khi + 1):
                x = x0 + k * q
                if x <= 0: continue
                num = m - p * x
                if num % q: continue
                y = num // q
                if x * y >= Y1: cnt += 1
            if cnt >= 1: return 1 if cnt >= 2 else 0
        m += 1

rows = []
for Y in Ys:
    t0 = time.time()
    Y1 = Y + 1
    V = hull_V(Y)
    lam = 2 * Nn ** 1.5 / math.sqrt(Y1)
    G = 2 * np.sqrt(Nn.astype(float) * Y1)
    phi = (-G) % 1.0
    fv = np.array([f_exact(l, s, ph, n) for l, s, ph, n in zip(lam, S, phi, Nn)])
    fb = fbar_batch(lam, phi)
    Fv = np.array([F_exact(int(q), int(p), int(pb), int(n), Y1) for q, p, pb, n in zip(Q, Pp, PBAR_, Nn)])
    P_pure = float((fv - Pv).sum()); P_smooth = float((fb - Pbar(lam)).sum()); Mix = float((Fv - fv).sum())
    rows.append(dict(Y=Y, V=V, V_model=int(Fv.sum()), sumPv=float(Pv.sum()), sumPbar=float(Pbar(lam).sum()),
                     P_pure=P_pure, P_smooth=P_smooth, P_arith=P_pure - P_smooth, Mix=Mix))
    print(json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in rows[-1].items()}), round(time.time() - t0, 1), "s", flush=True)

V = np.array([r['V'] for r in rows], float); Vm = np.array([r['V_model'] for r in rows], float)
dev = V - rows[0]['sumPv']; Pp_ = np.array([r['P_pure'] for r in rows]); Ps = np.array([r['P_smooth'] for r in rows])
Pa = np.array([r['P_arith'] for r in rows]); Mx = np.array([r['Mix'] for r in rows])
def corr(a, b): return float(np.corrcoef(a, b)[0, 1])
def share(a, b):  # share of variance of b explained by a (regression)
    return float(1 - np.var(b - np.polyval(np.polyfit(a, b, 1), a)) / np.var(b))
Yf = np.array(Ys, float)
summary = dict(Y0=Y0, D=D, n_max=n_max, LAMBDA=LAMBDA, NY=NY, sumPv=float(Pv.sum()), sumPbar=float(Pbar(lam0).sum()), tail_est=float(tail_est),
               mean_V=float(V.mean()), sd_V=float(V.std(ddof=1)), mean_Vmodel=float(Vm.mean()),
               max_abs_V_minus_Vmodel_minus_tail=float(np.abs(V - Vm - tail_est).max()), mean_V_minus_Vmodel=float((V - Vm).mean()),
               rms=dict(dev=float(np.sqrt(np.mean(dev ** 2))), P_pure=float(np.sqrt(np.mean(Pp_ ** 2))), P_smooth=float(np.sqrt(np.mean(Ps ** 2))),
                        P_arith=float(np.sqrt(np.mean(Pa ** 2))), Mix=float(np.sqrt(np.mean(Mx ** 2)))),
               corr=dict(pure_dev=corr(Pp_, dev), smooth_dev=corr(Ps, dev), pure_Vmodeldev=corr(Pp_, Vm - Pv.sum()), mix_dev=corr(Mx, dev), pure_mix=corr(Pp_, Mx), arith_smooth=corr(Pa, Ps)),
               share=dict(pure_in_dev=share(Pp_, dev), smooth_in_dev=share(Ps, dev), pure_in_Vmodel=share(Pp_, Vm - Pv.sum())),
               ratio_pure_Y13lnY=dict(mean=float(np.mean(np.abs(Pp_) / (Yf ** (1 / 3) * np.log(Yf)))), max=float(np.max(np.abs(Pp_) / (Yf ** (1 / 3) * np.log(Yf))))),
               ratio_pure_Y0315=dict(mean=float(np.mean(np.abs(Pp_) / Yf ** 0.315)), max=float(np.max(np.abs(Pp_) / Yf ** 0.315))),
               ratio_pure_T=dict(mean=float(np.mean(np.abs(Pp_) / Yf ** (1 / 6)))),
               P_pure_over_lambda_bands=None)
print(json.dumps(summary, indent=1))
json.dump(dict(summary=summary, rows=rows), open(f"hm_fresh_{Y0}.json", "w"), indent=1)
