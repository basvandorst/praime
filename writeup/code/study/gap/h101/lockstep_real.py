# gapH101 (loop 698): lockstep-line lemma on real hulls.  Y0 = r0^2 with r0 = sqrt(Y0); window r in [r0, r0 + H].
# For every r on a grid, the exact integer hull of {(a, floor(r^2/a) + 1)} is computed and its edge directions (q, p') recorded.
# For near-resonant pure pairs (v, w): |2 sqrt(n_v) - 2 sqrt(n_w)| < 1/H, n_v != n_w, the window covariance of the edge
# indicators is compared with the lockstep prediction
#   Cov_pred = (1/H) int dr [ int f_v(phi) f_w(phi + 2 r (sqrt n_w - sqrt n_v)) dphi - P_v P_w ],
# f_v(phi) = E_theta F(phi, theta; lambda_v, s_v) the theta-averaged model indicator (depth phase phi = {G_v}, G_v = 2 r sqrt n_v),
# with both sign conventions of the lag.  Reports regression slope, correlation, rms of residuals against the sampling noise.
import sys, json, math, numpy as np
from math import gcd
Y0 = float(sys.argv[1]); H = float(sys.argv[2]); NR = int(sys.argv[3]); NPAIR = int(sys.argv[4])
r0 = math.sqrt(Y0); T = Y0 ** (1 / 6); smax = Y0 ** 0.18
rs = r0 + H * (np.arange(NR) + 0.5) / NR
def hull_dirs(Y):
    z = Y ** 0.41; A = Y ** 0.5
    a = np.arange(int(math.floor(z)) + 1, int(math.floor(A)) + 1, dtype=np.int64)
    b = (Y // a).astype(np.int64) + 1
    hull = []
    for pt in zip(a.tolist(), b.tolist()):
        while len(hull) >= 2:
            o, q = hull[-2], hull[-1]
            if (q[0] - o[0]) * (pt[1] - o[1]) - (q[1] - o[1]) * (pt[0] - o[0]) <= 0: hull.pop()
            else: break
        hull.append(pt)
    dirs = set()
    for (a1, b1), (a2, b2) in zip(hull[:-1], hull[1:]):
        dq = a2 - a1; dp = b1 - b2
        if dp <= 0: continue
        g = gcd(dq, dp); dirs.add((dq // g, dp // g))
    return dirs
import time; t0 = time.time()
edge_sets = [hull_dirs(r * r) for r in rs]
print('hulls done', round(time.time() - t0, 1), 's; mean edges', np.mean([len(e) for e in edge_sets]))
# candidate directions: lambda in [0.5, 3], slope in [1, 20)
n_lo = (0.5 * r0 / 2) ** (2 / 3); n_hi = (3 * r0 / 2) ** (2 / 3)
cands = []
for q in range(1, int(math.sqrt(n_hi)) + 2):
    for p in range(q, min(20 * q, int(n_hi // q) + 2)):
        n = q * p
        if n < n_lo or n > n_hi or gcd(q, p) != 1 or p >= 20 * q: continue
        cands.append((q, p))
cands.sort(key=lambda v: v[0] * v[1])
nvals = np.array([q * p for q, p in cands], float); h = 2 * np.sqrt(nvals)
pairs = []
for i in range(len(cands)):
    j = i + 1
    while j < len(cands) and h[j] - h[i] < 1 / H:
        if nvals[j] != nvals[i]: pairs.append((i, j))
        j += 1
rng = np.random.default_rng(11); rng.shuffle(pairs); pairs = pairs[:NPAIR]
print('candidate directions', len(cands), 'near-resonant pure pairs available', len(pairs))
NG = 64
phi = (np.arange(NG) + 0.5) / NG; PHI, THT = np.meshgrid(phi, phi, indexing="ij")
def indicator(l, sv):
    first = np.zeros_like(PHI, bool); edge = np.zeros_like(PHI, bool)
    for m in range(int(l / 4 + 6) + 1):
        W = 2 * np.sqrt(2 * (m + PHI) / l); d = np.abs(((THT + m * sv) + 0.5) % 1.0 - 0.5)
        ne = d < W / 2; two = (1 - d) < W / 2
        edge |= ne & ~first & two; first |= ne
        if first.all(): break
    return edge.astype(float)
fcache = {}
def fprof(i):
    if i not in fcache:
        q, p = cands[i]; lam = 2 * (q * p) ** 1.5 / r0; sv = (pow(p, -1, q) / q) if q > 1 else 0.0
        fcache[i] = indicator(lam, sv).mean(axis=1)
    return fcache[i]
E = {}
def series(i):
    if i not in E:
        v = cands[i]; E[i] = np.array([1.0 if v in es else 0.0 for es in edge_sets])
    return E[i]
rows = []
for (i, j) in pairs:
    ev, ew = series(i), series(j)
    cov = float(np.mean(ev * ew) - ev.mean() * ew.mean())
    fv, fw = fprof(i), fprof(j); Pv, Pw = fv.mean(), fw.mean()
    dh = h[j] - h[i]
    # exact window average of the lagged cross-correlation, lag c(r) = {r * dh} (and -c)
    cs = (rs * dh) % 1.0
    xc = np.array([np.mean(fv * np.roll(fw, -k)) for k in range(NG)]) - Pv * Pw  # xc[k] = int fv(phi) fw(phi + k/NG) - PvPw
    pred_plus = float(np.mean(xc[(np.round(cs * NG).astype(int)) % NG]))
    pred_minus = float(np.mean(xc[(-np.round(cs * NG).astype(int)) % NG]))
    rows.append(dict(v=cands[i], w=cands[j], n_v=int(nvals[i]), n_w=int(nvals[j]), dh=float(dh), cov=cov, pred_plus=pred_plus, pred_minus=pred_minus,
                     P_real=[float(ev.mean()), float(ew.mean())], P_model=[float(Pv), float(Pw)], lag_sweep=float(H * dh)))
cov = np.array([r['cov'] for r in rows]); pp = np.array([r['pred_plus'] for r in rows]); pm = np.array([r['pred_minus'] for r in rows])
def fit(x, y):
    sl = float(np.sum(x * y) / np.sum(x * x)); cc = float(np.corrcoef(x, y)[0, 1]); return sl, cc, float(np.sqrt(np.mean((y - sl * x) ** 2)))
Preal = np.array([r['P_real'] for r in rows]).ravel(); Pmod = np.array([r['P_model'] for r in rows]).ravel()
summary = dict(Y0=Y0, H=H, NR=NR, npairs=len(rows), T=T,
               fit_plus=fit(pp, cov), fit_minus=fit(pm, cov), rms_cov=float(np.sqrt(np.mean(cov ** 2))), rms_pred=float(np.sqrt(np.mean(pp ** 2))),
               mean_cov=float(cov.mean()), mean_pred_plus=float(pp.mean()), mean_pred_minus=float(pm.mean()),
               P_real_vs_model_slope=float(np.sum(Preal * Pmod) / np.sum(Pmod ** 2)), P_corr=float(np.corrcoef(Preal, Pmod)[0, 1]),
               mean_P_real=float(Preal.mean()), mean_P_model=float(Pmod.mean()),
               noise_estimate=float(np.sqrt(np.mean(Preal * (1 - Preal)) ** 2 / (NR / 25))))
print(json.dumps({k: (np.round(v, 4).tolist() if isinstance(v, (list, tuple)) else round(v, 4)) for k, v in summary.items()}))
json.dump(dict(summary=summary, rows=rows), open(f'lockstep_{int(Y0)}_{int(H)}.json', 'w'), indent=1)
