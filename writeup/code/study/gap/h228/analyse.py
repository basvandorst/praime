#!/usr/bin/env python3
"""h228: metrics from cls.py output.

Per scale:  Z^2 = S_tot^2 / sum_c S_c^2 (mean, with SE), the 263-style ratio sum_c|S_c|/|S_tot|
(median, p90, p99, max), the correlation matrix of the class sums over random Y, the off-diagonal
share (Var(S_tot) - sum_c Var(S_c)) / sum_c Var(S_c), the raw and theta-reweighted sum B^2 /
sum (ell/12), and the per-class B^2/(ell/12) ordering.  Both labellings ('s' start, 'm' mean).

Usage: analyse.py out.json in1.json in2.json ...
"""
import sys, json, math
import numpy as np


def metrics(d, tag):
    rows = d['rows']
    labs = sorted(rows[0]['cls_' + tag].keys())
    S = np.array([[r['cls_' + tag][L]['S'] for L in labs] for r in rows])      # nY x nclass
    Stot = np.array([r['Stot'] for r in rows])
    n = len(rows)
    rec = float(np.max(np.abs(S.sum(axis=1) - Stot)))
    z2 = Stot ** 2 / np.maximum((S ** 2).sum(axis=1), 1e-300)
    ratio = np.abs(S).sum(axis=1) / np.maximum(np.abs(Stot), 1e-300)
    var_c = S.var(axis=0, ddof=1)
    off = (Stot.var(ddof=1) - var_c.sum()) / var_c.sum()
    C = np.corrcoef(S.T)
    iu = np.triu_indices(len(labs), 1)
    B2 = np.array([[r['cls_' + tag][L]['B2'] for L in labs] for r in rows]).sum(axis=0)
    L12 = np.array([[r['cls_' + tag][L]['L12'] for L in labs] for r in rows]).sum(axis=0)
    cnt = np.array([[r['cls_' + tag][L]['n'] for L in labs] for r in rows]).sum(axis=0)
    return dict(labs=labs, nY=n, recon=rec,
                z2=float(z2.mean()), z2_se=float(z2.std(ddof=1) / math.sqrt(n)),
                z2_med=float(np.median(z2)),
                ratio_med=float(np.median(ratio)), ratio_p90=float(np.percentile(ratio, 90)),
                ratio_p99=float(np.percentile(ratio, 99)), ratio_max=float(ratio.max()),
                off=float(off), maxcorr=float(np.max(np.abs(C[iu]))) if len(labs) > 1 else 0.0,
                corr={f'{labs[i]}|{labs[j]}': float(C[i, j]) for i, j in zip(*iu)},
                cls_ratio={labs[i]: float(B2[i] / L12[i]) for i in range(len(labs))},
                cls_n={labs[i]: int(cnt[i]) for i in range(len(labs))},
                cls_share={labs[i]: float(cnt[i] / cnt.sum()) for i in range(len(labs))})


def main():
    out, ins = sys.argv[1], sys.argv[2:]
    res = []
    for fn in ins:
        d = json.load(open(fn))
        rows = d['rows']
        r = {'Yc': d['Yc'], 'impl': d['impl'], 'kmax': d['kmax'], 'nY': d['nY'], 'file': fn}
        B2 = sum(x['sumB2'] for x in rows); L12 = sum(x['sumL12'] for x in rows)
        r['raw_B2_L12'] = B2 / L12
        # theta-reweighting: equal weight per theta bin (uniform theta)
        tb2 = np.array([x['tb_B2'] for x in rows]).sum(axis=0)
        tl = np.array([x['tb_L12'] for x in rows]).sum(axis=0)
        tn = np.array([x['tb_n'] for x in rows]).sum(axis=0)
        ok = tn > 0
        # per-bin ratio, then unweighted mean over occupied bins = uniform theta average
        per = tb2[ok] / tl[ok]
        r['nbin_occ'] = int(ok.sum())
        r['rw_B2_L12'] = float(per.mean())
        r['rw_B2_L12_se'] = float(per.std(ddof=1) / math.sqrt(ok.sum()))
        r['bin_ratio'] = [float(v) for v in per]
        r['nfrag'] = float(np.mean([x['nfrag'] for x in rows]))
        r['ell'] = float(np.mean([x['ellmean'] for x in rows]))
        r['sumB_over_V'] = float(np.mean([x['sumB'] / x['V'] for x in rows]))
        for tag in ('s', 'm'):
            r['m_' + tag] = metrics(d, tag)
        res.append(r)
        m = r['m_s']
        print(f"Y={r['Yc']:.0e} kmax={r['kmax']} impl={r['impl']} nY={r['nY']} "
              f"nfrag={r['nfrag']:.1f} | recon={m['recon']:.2e} "
              f"Z2={m['z2']:.4f}+-{m['z2_se']:.4f} (med {m['z2_med']:.3f}) | "
              f"ratio med={m['ratio_med']:.2f} p99={m['ratio_p99']:.1f} max={m['ratio_max']:.0f} | "
              f"off={m['off']:+.4f} maxcorr={m['maxcorr']:.3f} | "
              f"rawB2/L12={r['raw_B2_L12']:.3f} rw={r['rw_B2_L12']:.3f}+-{r['rw_B2_L12_se']:.3f}")
        print(f"     classes {m['cls_n']}  share {({k: round(v,3) for k,v in m['cls_share'].items()})}")
        print(f"     per-class B2/(ell/12) {({k: round(v,3) for k,v in m['cls_ratio'].items()})}")
        print(f"     corr {({k: round(v,3) for k,v in m['corr'].items()})}")
        mm = r['m_m']
        print(f"     [mean-beta' labels] Z2={mm['z2']:.4f} ratio med={mm['ratio_med']:.2f} "
              f"off={mm['off']:+.4f} maxcorr={mm['maxcorr']:.3f} "
              f"per-class {({k: round(v,3) for k,v in mm['cls_ratio'].items()})}")
    json.dump(res, open(out, 'w'), indent=1)


main()
