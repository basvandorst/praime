"""Lemma D numerics: P(w) = Pr{ a Haar-random unimodular coset tau + L has >= 3 non-collinear
points in the ring rho - w/2 <= |p| <= rho + w/2 }.  Vectorised; y >= 64 contributes 0 exactly
(then ell_2 >= 8 > 2 rho).  usage: ring.py rho N_log2 seed"""
import numpy as np, sys, json
from scipy.stats import qmc
rho = float(sys.argv[1]); L = int(sys.argv[2]); seed = int(sys.argv[3])
N = 2 ** L
sob = qmc.Sobol(d=4, scramble=True, seed=seed); U = sob.random(N)
x = np.sin(np.pi / 3 * U[:, 0] - np.pi / 6); y = np.sqrt(1 - x * x) / np.maximum(U[:, 1], 1e-300)
t0, t1 = U[:, 2], U[:, 3]
keep = y < 64.0
x, y, t0, t1 = x[keep], y[keep], t0[keep], t1[keep]
ws = [0.2, 0.1, 0.05, 0.025, 0.0125]
res = {}
Rmax = rho + 0.1
out_cnt = {w: 0 for w in ws}
chunk = 20000
for s in range(0, len(x), chunk):
    xs, ys, a0, a1 = x[s:s+chunk], y[s:s+chunk], t0[s:s+chunk], t1[s:s+chunk]
    sy = np.sqrt(ys)
    # lattice coords (m, n): point = ((a0+m) + (a1+n) x)/sy , (a1+n) sy
    K2 = int(np.ceil(Rmax / np.sqrt(0.86))) + 1          # n range
    K1 = int(np.ceil(Rmax * 8.0)) + 1                      # m range (sy <= 8)
    nn = np.arange(-K2, K2 + 1); mm = np.arange(-K1, K1 + 1)
    nb = np.round(-a1).astype(int)
    Nn = nb[:, None] + nn[None, :]
    v = a1[:, None] + Nn
    py = v * sy[:, None]
    mb = np.round(-a0[:, None] - v * xs[:, None]).astype(int)
    Mm = mb[:, :, None] + mm[None, None, :]
    u = a0[:, None, None] + Mm + v[:, :, None] * xs[:, None, None]
    px = u / sy[:, None, None]
    r = np.sqrt(px * px + py[:, :, None] ** 2)
    Mi = Mm.reshape(len(xs), -1); Ni = np.broadcast_to(Nn[:, :, None], Mm.shape).reshape(len(xs), -1)
    rf = r.reshape(len(xs), -1)
    for w in ws:
        mask = (rf >= rho - w / 2) & (rf <= rho + w / 2)
        cnt = mask.sum(1)
        cand = np.where(cnt >= 3)[0]
        for i in cand:
            P = np.stack([Mi[i][mask[i]], Ni[i][mask[i]]], 1)
            d = P[1:] - P[0]
            cr = d[:, 0][:, None] * d[:, 1][None, :] - d[:, 1][:, None] * d[:, 0][None, :]
            if (cr != 0).any():
                out_cnt[w] += 1
tot = len(x)
for w in ws:
    res[w] = dict(n=out_cnt[w], P=out_cnt[w] / tot)
ws_ = np.array(ws); P_ = np.array([res[w]['P'] for w in ws])
ok = P_ > 0
slope = np.polyfit(np.log(ws_[ok]), np.log(P_[ok]), 1)[0] if ok.sum() >= 2 else float('nan')
print(json.dumps(dict(rho=rho, N=tot, res={str(k): v for k, v in res.items()}, slope=float(slope))))
