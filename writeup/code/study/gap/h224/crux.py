#!/usr/bin/env python3
"""h224 item 1: is ell^(1/3) inherited from the passage masses, or is it run-level cancellation?

Reads h221's per-run arrays and compares |B_run| against three normalisations:
  (i)   ell^(1/2)                       -- the column-level random-sign law
  (ii)  sqrt(Q_in) = sqrt(sum B_pass^2) -- the random-sign law ACROSS PASSAGES
  (iii) A_in = sum |B_pass|             -- the triangle bound over passages
Also the composition npass(ell), E[B_pass^2|run](ell), k_mean(ell), and the mass-weighted gamma ell^2.

Error bars: bootstrap over Y (r_owner), since runs inside one Y are correlated.
Usage: crux.py out.json
"""
import sys, json, math
import numpy as np

SCALES = [('1e7', 1e7), ('1e8', 1e8), ('1e9', 1e9), ('1e10', 1e10), ('1e11', 1e11)]
H221 = '/home/bas/praime/writeup/code/study/gap/h221/r%s.npz'


def slope(x, y, w=None):
    """weighted least squares slope of log y on log x"""
    lx, ly = np.log(x), np.log(y)
    if w is None:
        w = np.ones_like(lx)
    W = w.sum()
    mx, my = (w * lx).sum() / W, (w * ly).sum() / W
    return float(((w * (lx - mx) * (ly - my)).sum()) / ((w * (lx - mx) ** 2).sum()))


def binstats(ell, vals, nb=8):
    """geometric bins in ell; returns per-bin (n, mean ell, mean of each val array)"""
    lo, hi = ell.min(), ell.max()
    edges = np.unique(np.geomspace(max(lo, 1.0), hi + 1, nb + 1))
    idx = np.clip(np.searchsorted(edges, ell, side='right') - 1, 0, len(edges) - 2)
    out = []
    for b in range(len(edges) - 1):
        m = idx == b
        if m.sum() < 25:
            continue
        row = {'n': int(m.sum()), 'ell': float(ell[m].mean())}
        for name, v in vals.items():
            row[name] = float(v[m].mean())
        out.append(row)
    return out


def boot_slope(ell, y, owner, nboot=200, seed=11):
    """bootstrap the pooled log-log slope over Y-groups"""
    rng = np.random.default_rng(seed)
    uo = np.unique(owner)
    sl = []
    for _ in range(nboot):
        pick = rng.choice(uo, size=uo.size, replace=True)
        sel = np.concatenate([np.flatnonzero(owner == o) for o in pick])
        e, v = ell[sel], y[sel]
        g = v > 0
        if g.sum() < 50:
            continue
        sl.append(slope(e[g], v[g]))
    return float(np.mean(sl)), float(np.std(sl))


def main():
    res = {}
    for tag, Yc in SCALES:
        d = np.load(H221 % tag)
        meta = d['meta']
        K0, lnK0 = float(meta[3]), float(meta[4])
        ell = d['r_ell']; Br = np.abs(d['r_Br']); Q = d['r_Q_in']; A = d['r_A_in']
        npass = d['r_npass']; kmean = d['r_kmean']; owner = d['r_owner']
        x0 = d['r_x0']
        sQ = np.sqrt(np.maximum(Q, 0.0))
        gam = Yc / x0 ** 3.0                      # gamma at the run's first column
        gl2 = gam * ell ** 2

        ok = (ell >= 2) & (sQ > 0) & (A > 0)
        e, b, s, a, npa, km, ow = ell[ok], Br[ok], sQ[ok], A[ok], npass[ok], kmean[ok], owner[ok]

        # pooled log-log slopes (the exponent p of 264, and the three normalisations)
        p_ell = slope(e, np.maximum(b, 1e-12))
        q_sQ = slope(e, s)
        s_np = slope(e, npa)
        m_pp = slope(e, Q[ok] / np.maximum(npa, 1.0))      # E[B_pass^2 | run] vs ell
        k_sl = slope(e, np.maximum(km, 1.0))
        p_b, p_sd = boot_slope(e, np.maximum(b, 1e-12), ow)
        q_b, q_sd = boot_slope(e, s, ow)
        s_b, s_sd = boot_slope(e, npa, ow)
        k_b, k_sd = boot_slope(e, np.maximum(km, 1.0), ow)

        # the crux: slope of log|B_run| on log sqrt(Q_in)
        cr = slope(s, np.maximum(b, 1e-12))

        # binned ratios
        bins = binstats(e, {'B': b, 'sQ': s, 'A': a, 'npass': npa,
                            'rt2': b / s, 'rt1': b / np.sqrt(e), 'rt3': b / a,
                            'kmean': km, 'pp': Q[ok] / np.maximum(npa, 1.0)}, nb=8)

        # correlations
        c_lk = float(np.corrcoef(np.log(e), np.log(np.maximum(km, 1.0)))[0, 1])

        # mass-weighted gamma ell^2 (P7)
        w = Br[ok]
        order = np.argsort(gl2[ok])
        cw = np.cumsum(w[order]) / w.sum()
        med_gl2 = float(gl2[ok][order][np.searchsorted(cw, 0.5)])

        res[tag] = dict(Y=Yc, K0=K0, lnK0=lnK0, nruns=int(ok.sum()), nY=int(meta[2]),
                        p_ell=p_ell, p_boot=[p_b, p_sd], q_sQ=q_sQ, q_boot=[q_b, q_sd],
                        s_npass=s_np, s_boot=[s_b, s_sd], m_perpass=m_pp,
                        k_slope=k_sl, k_boot=[k_b, k_sd], corr_logell_logk=c_lk,
                        crux_slope_B_on_sQ=cr,
                        ratio2_all=float(b.sum() / s.sum()),
                        R_in=float(math.sqrt(d['Qr'].sum() / d['Qp'].sum())),
                        med_gamma_ell2_massw=med_gl2,
                        geo=float((d['r_ell'] ** (1 / 3)).sum() / d['meta'][2] / Yc ** (1 / 3)),
                        bins=bins)
        print(f"{tag}: nruns={ok.sum():6d}  p(ell)={p_ell:.3f}+-{p_sd:.3f}  q(sqrtQ)={q_sQ:.3f}+-{q_sd:.3f}  "
              f"s(npass)={s_np:.3f}+-{s_sd:.3f}  perpass={m_pp:+.3f}  "
              f"B~sqrtQ slope={cr:.3f}  B/sqrtQ={b.sum()/s.sum():.3f}  "
              f"k slope={k_sl:.3f}+-{k_sd:.3f} corr={c_lk:.3f}  med(g*l^2)={med_gl2:.3f}")
    json.dump(res, open(sys.argv[1], 'w'), indent=1)


main()
