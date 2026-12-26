#!/usr/bin/env python3
"""h216: frequency spacing and passage-start regularity INSIDE a class.

nu_theta = 2 sqrt(L), L = n + j/k (section 248/250 frequencies, phase linear in u = sqrt Y).
P3: is the minimal gap inside class jmin = j about j times the global minimal gap?
P6: are the passage starts x_0 inside a class an arithmetic progression (CV of their gaps)?

Usage: freq.py Y X nY seed out.json
"""
import sys, json, math
import numpy as np

sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h216')
from cls import passages, EDGES, NAMES
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core


def gaps(v):
    v = np.unique(np.sort(v))
    return np.diff(v) if v.size > 1 else np.array([np.nan])


def main():
    Yc, X, nY, seed, out = (int(float(sys.argv[1])), int(sys.argv[2]),
                            int(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
    xs, x2 = core.block(X)
    rng = np.random.default_rng(seed)
    Ys = np.unique(rng.integers(Yc, Yc + int(0.01 * Yc), size=nY))
    gmin, gmean, rng_nu = [], [], []
    cmin = {n: [] for n in NAMES}
    cmean = {n: [] for n in NAMES}
    ccv = {n: [] for n in NAMES}
    cn = {n: [] for n in NAMES}
    allcv = []
    for Y in Ys:
        d = passages(int(Y), xs, x2)
        if d is None:
            continue
        L = d['nn'].astype(np.float64) + d['jm'] * 0  # placeholder, rebuilt below
        # rebuild j (not jmin) for L = n + j/k
        # jm is min(j, k-j); L needs the true j, recomputed from the passage start
        x0 = d['x0']; k = d['k']; n = d['nn']
        r0 = (int(Y) % (x0.astype(np.int64) ** 2))
        jtrue = np.rint(k * r0 / (x0.astype(np.float64) ** 2)).astype(np.int64) % k
        L = n.astype(np.float64) + jtrue / k
        nu = 2.0 * np.sqrt(L)
        g = gaps(nu)
        gmin.append(float(np.nanmin(g))); gmean.append(float(np.nanmean(g)))
        rng_nu.append(float(nu.max() - nu.min()))
        xg = np.diff(np.sort(x0.astype(np.float64)))
        allcv.append(float(xg.std() / xg.mean()) if xg.size > 2 else np.nan)
        for (lo, hi), nm in zip(EDGES, NAMES):
            m = (d['jm'] >= lo) & (d['jm'] <= hi)
            if m.sum() < 4:
                continue
            gc = gaps(nu[m])
            cmin[nm].append(float(np.nanmin(gc)))
            cmean[nm].append(float(np.nanmean(gc)))
            cn[nm].append(int(m.sum()))
            xc = np.diff(np.sort(x0[m].astype(np.float64)))
            if xc.size > 2:
                ccv[nm].append(float(xc.std() / xc.mean()))
    res = dict(Y=Yc, X=X, nY=len(gmin),
               global_min_gap=float(np.median(gmin)),
               global_mean_gap=float(np.median(gmean)),
               nu_range=round(float(np.median(rng_nu)), 4),
               Yinv13=Yc ** (-1 / 3),
               min_gap_over_Yinv13=round(float(np.median(gmin)) / Yc ** (-1 / 3), 4),
               cv_starts_all=round(float(np.nanmedian(allcv)), 4))
    cls = {}
    for nm in NAMES:
        if len(cmin[nm]) < 5:
            continue
        cls[nm] = dict(n=round(float(np.mean(cn[nm])), 2),
                       min_gap=float(np.median(cmin[nm])),
                       min_gap_ratio=round(float(np.median(cmin[nm])) / float(np.median(gmin)), 3),
                       mean_gap_ratio=round(float(np.median(cmean[nm])) / float(np.median(gmean)), 3),
                       cv_starts=round(float(np.nanmedian(ccv[nm])), 4))
    res['classes'] = cls
    json.dump(res, open(out, 'w'), indent=1)
    print(json.dumps(res, indent=1))


main()
