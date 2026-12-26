#!/usr/bin/env python3
"""Referee of h177 (Fresnel decomposition of the tilted part). Own code from the definitions.
Y = 1e11, blocks X = 2e4, 1.2e5, 3e5.  Items: partition/intervals, local law phase, closed form,
regimes, smooth-cell piece, identity V - sum rho = smooth + sum psi(Y/x) - C_tilt."""
import numpy as np, json, math, sys
from math import gcd
out = {}
Y = 10**11

def psi(u):
    return u - np.floor(u) - 0.5

def nearest_dist(v):
    return np.abs(v - np.round(v))

def cells(xs):
    """return a_x, k_x (minimiser), beta', gamma for integer array xs (exact beta' via integer mod)"""
    xs = np.asarray(xs, dtype=np.int64)
    x2 = xs * xs
    bp = (Y % x2) / x2.astype(np.float64)              # exact {Y/x^2}
    g = Y / xs.astype(np.float64) ** 3
    W = int(1.145 * g.min() ** (-1 / 3)) + 2
    best = np.full(len(xs), np.inf); kbest = np.zeros(len(xs), dtype=np.int64)
    for k in range(1, W + 1):
        v = k * k * g + nearest_dist(k * bp)
        m = v < best
        best[m] = v[m]; kbest[m] = k
    return 1.0 - best, kbest, bp, g

# rho(gamma) table
def rho_of(g, nb=200000):
    b = (np.arange(nb) + 0.5) / nb
    W = int(1.145 * g ** (-1 / 3)) + 2
    best = np.full(nb, np.inf)
    for k in range(1, W + 1):
        v = k * k * g + nearest_dist(k * b)
        np.minimum(best, v, out=best)
    return best.mean()

glog = np.linspace(math.log(1e-7), math.log(0.2), 120)
rtab = np.array([rho_of(math.exp(t)) for t in glog])
def rho_interp(g):
    return np.interp(np.log(g), glog, rtab)
out['rho_table_check_cprime'] = float(np.mean(rtab[:40] / np.exp(glog[:40] / 3)))

# F(c) = -(1/(pi sqrt2)) sum m^{-3/2} sin 2pi(mc+1/8)
M = np.arange(1, 20001, dtype=np.float64)
def F(c):
    c = np.atleast_1d(c)
    return -(1 / (math.pi * math.sqrt(2))) * np.array([(M ** -1.5 * np.sin(2 * math.pi * (M * cc + 0.125))).sum() for cc in c])
cgrid = (np.arange(4000) + 0.5) / 4000
Fg = F(cgrid)
out['F_rms'] = float(np.sqrt((Fg ** 2).mean())); out['F_max'] = float(np.abs(Fg).max())
# direct numerical check of F from the integral definition at a few c
def F_direct(c, U=400.0, n=4000000):
    u = (np.arange(n) + 0.5) / n * U
    du = U / n
    vals = psi(c + u * u)
    # oscillatory tail: use Cesaro-like averaging over last quarter to damp truncation
    s = 2 * (vals * du).sum()
    return s
out['F_direct_vs_series'] = [(float(c), float(F_direct(c)), float(F(c)[0])) for c in (0.1, 0.37, 0.8)]

def F_V(c, V, n=20000):
    u = (np.arange(n) + 0.5) / n * V
    return 2 * (psi(c + u * u) * (V / n)).sum()

blocks = {}
for X in (20000, 120000, 300000):
    xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
    a, k, bp, g = cells(xs)
    xf = xs.astype(np.float64)
    alpha = (Y % xs) / xf                               # exact {Y/x}
    L_x = (alpha >= a).astype(np.float64)               # vertex indicator (one-interval theorem)
    V = L_x.sum()
    one_minus_a = 1 - a
    psiYx = psi(Y / xf)                                 # float; Y/x up to 5e6, fine
    tilt_arg = alpha - a                                # {Y/x} - a  (mod 1 same as Y/x - a)
    tilt = psi(tilt_arg)
    C_tilt = tilt.sum()                                 # convention: C_tilt = sum psi(Y/x - a)
    # three-term identity per x: L = (1-a) + psi(alpha) - psi(alpha - a)
    ident_err = np.abs(L_x - (one_minus_a + psi(alpha) - tilt)).max()
    rho = rho_interp(g)
    smooth = (one_minus_a - rho).sum()
    rec = dict(X=X, n=len(xs), V=float(V), sum_rho=float(rho.sum()), V_minus_rho=float(V - rho.sum()),
               smooth_piece=float(smooth), sum_psiYx=float(psiYx.sum()), C_tilt=float(C_tilt),
               three_term_max_err=float(ident_err), K0_center=float(1.1447 * (Y / (1.5 * X) ** 3) ** (-1 / 3)))
    # passages: label (k, n, j)
    j = np.round(k * bp).astype(np.int64) % k
    n_lev = np.round(Y / xf ** 2 - j / k).astype(np.int64)
    lab = np.stack([k, n_lev, j], 1)
    # runs: count maximal runs per label
    change = np.any(lab[1:] != lab[:-1], axis=1)
    run_starts = np.concatenate([[0], np.nonzero(change)[0] + 1])
    run_ends = np.concatenate([run_starts[1:], [len(xs)]])
    keys = [tuple(lab[s]) for s in run_starts]
    from collections import Counter
    cnt = Counter(keys)
    multi = sum(1 for v in cnt.values() if v > 1)
    rec['passages_runs'] = len(run_starts); rec['labels_distinct'] = len(cnt); rec['labels_with_multiple_runs'] = multi
    rec['passages_per_Y13'] = len(cnt) / Y ** (1 / 3)
    # passage sums B (by label, summing all runs)
    B = {}
    for s, e, key in zip(run_starts, run_ends, keys):
        B[key] = B.get(key, 0.0) + tilt[s:e].sum()
    rec['sumB_minus_Ctilt'] = float(sum(B.values()) - C_tilt)
    # local law test on k=1 passages and closed forms for k=1,2,3,5
    law = {}
    for kk in (1, 2, 3, 5):
        errs_v = []; errs_old = []; preds = []; preds_res = []; meas = []; Vs = []
        for key, Bv in B.items():
            if key[0] != kk: continue
            kq, nn, jj = key
            if math.gcd(jj, kq) != 1 and kq > 1: continue
            Lv = nn + jj / kq
            xstar = math.sqrt(Y / Lv); gstar = Y / xstar ** 3
            c0 = (2 * math.sqrt(Y * Lv)) % 1.0
            c_old = (Y / xstar) % 1.0
            sel = np.all(lab == np.array(key), axis=1)
            xx = xf[sel]; t = xx - xstar
            if kk == 1 and sel.sum() > 20:
                lawv = (c0 - (jj / kq) * xx + gstar * t * t + kq * kq * gstar + 2 * kq * gstar * np.abs(t)) % 1.0
                lawo = (c_old - (jj / kq) * t + gstar * t * t + kq * kq * gstar + 2 * kq * gstar * np.abs(t)) % 1.0
                meas_arg = tilt_arg[sel] % 1.0
                d = nearest_dist(lawv - meas_arg); do = nearest_dist(lawo - meas_arg)
                errs_v.append(float(np.median(d))); errs_old.append(float(np.median(do)))
            T = (xx.max() - xx.min()) / 2
            Vv = math.sqrt(gstar) * T
            pred = gstar ** -0.5 / kq * sum(F_V((c0 - jj * r / kq) % 1.0, Vv) for r in range(kq))
            pred_res = gstar ** -0.5 * kq ** -1.5 * float(F((kq * c0) % 1.0)[0])
            preds.append(pred); preds_res.append(pred_res); meas.append(Bv); Vs.append(Vv)
        meas = np.array(meas); preds = np.array(preds); preds_res = np.array(preds_res)
        if len(meas):
            law[kk] = dict(npass=int(len(meas)), meanV=float(np.mean(Vs)),
                           sum_abs_meas=float(np.abs(meas).sum()), sum_abs_pred=float(np.abs(preds).sum()),
                           corr_V=float(np.corrcoef(meas, preds)[0, 1]) if len(meas) > 2 else None,
                           rms_resid_V=float(np.sqrt(((meas - preds) ** 2).mean())),
                           corr_res=float(np.corrcoef(meas, preds_res)[0, 1]) if len(meas) > 2 else None,
                           rms_resid_res=float(np.sqrt(((meas - preds_res) ** 2).mean())),
                           rms_meas=float(np.sqrt((meas ** 2).mean())),
                           median_phase_err_voronoi=float(np.median(errs_v)) if errs_v else None,
                           median_phase_err_Yxstar=float(np.median(errs_old)) if errs_old else None)
    rec['law'] = law
    # regimes: resolved vs narrow by k <= 0.44 gamma^{-1/6} (gamma at block centre)
    gc = Y / (1.5 * X) ** 3; k1 = 0.44 * gc ** (-1 / 6)
    Bk = np.array([(key[0], v) for key, v in B.items()])
    res = Bk[Bk[:, 0] <= k1]; nar = Bk[Bk[:, 0] > k1]
    rec['k1'] = k1
    rec['resolved'] = dict(npass=int(len(res)), sum_abs=float(np.abs(res[:, 1]).sum()), net=float(res[:, 1].sum()),
                           trivial_formula=float(0.36 * Y ** (5 / 12) * X ** -0.25))
    rec['narrow'] = dict(npass=int(len(nar)), sum_abs=float(np.abs(nar[:, 1]).sum()), net=float(nar[:, 1].sum()),
                         rms=float(np.sqrt((nar[:, 1] ** 2).mean())), count_formula=float(0.30 * Y ** (1 / 3)))
    rec['mu_block'] = float(0.6925 * Y ** (1 / 3) * math.log(2))
    blocks[X] = rec
    print(json.dumps(rec, indent=1, default=str), flush=True)
out['blocks'] = blocks
json.dump(out, open('/tmp/claude-1000/s/369893850648/scratchpad/gapH179/ref_h177.json', 'w'), indent=1, default=str)
print(json.dumps({k: v for k, v in out.items() if k != 'blocks'}, indent=1))
