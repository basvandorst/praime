#!/usr/bin/env python3
"""h224: the two populations of runs, and the exponent inside each.

The binned table of crux.py shows npass == 1 for short runs and npass >> 1 for long ones, with a gap
between.  Here: the run-length histogram, the split, the within-population exponents with bootstrap
bars over Y, and each population's share of sum|B_run|.

Usage: pops.py crux_in.json out.json
"""
import sys, json, math
import numpy as np

SCALES = [('1e7', 1e7), ('1e8', 1e8), ('1e9', 1e9), ('1e10', 1e10), ('1e11', 1e11)]
H221 = '/home/bas/praime/writeup/code/study/gap/h221/r%s.npz'


def slope_boot(ell, y, owner, nboot=200, seed=7):
    rng = np.random.default_rng(seed)
    uo = np.unique(owner); sl = []
    lx0, ly0 = np.log(ell), np.log(np.maximum(y, 1e-12))
    for _ in range(nboot):
        pick = rng.choice(uo, size=uo.size, replace=True)
        sel = np.concatenate([np.flatnonzero(owner == o) for o in pick])
        lx, ly = lx0[sel], ly0[sel]
        if lx.size < 40 or lx.std() < 1e-9:
            continue
        sl.append(float(np.polyfit(lx, ly, 1)[0]))
    if not sl:
        return float('nan'), float('nan')
    return float(np.mean(sl)), float(np.std(sl))


def main():
    res = {}
    for tag, Yc in SCALES:
        d = np.load(H221 % tag)
        meta = d['meta']; nY = int(meta[2]); K0 = float(meta[3])
        ell = d['r_ell']; B = np.abs(d['r_Br']); npass = d['r_npass']
        Q = d['r_Q_in']; owner = d['r_owner']; km = d['r_kmean']; x0 = d['r_x0']
        cell = (Yc / x0 ** 3.0) ** -0.5                    # gamma^(-1/2) at the run's first column

        # histogram of run lengths: show the gap
        hb = np.geomspace(1, max(ell.max(), 2) * 1.01, 25)
        hist = np.histogram(ell, bins=hb)[0]
        histmass = np.histogram(ell, bins=hb, weights=B)[0]

        single = npass <= 1.0                              # run == one passage
        multi = ~single
        tot = B.sum()
        out = dict(Y=Yc, K0=K0, nY=nY, nruns=int(ell.size), cell_med=float(np.median(cell)),
                   hist_edges=[float(v) for v in hb], hist=[int(v) for v in hist],
                   hist_mass=[float(v) for v in histmass],
                   frac_single=float(single.mean()), mass_single=float(B[single].sum() / tot),
                   ell_max_single=float(ell[single].max()) if single.any() else 0.0,
                   ell_min_multi=float(ell[multi].min()) if multi.any() else 0.0,
                   n_single=int(single.sum()), n_multi=int(multi.sum()))
        for name, m in (('single', single), ('multi', multi)):
            if m.sum() < 40:
                out[name] = None
                continue
            e, b, nn, q, ow = ell[m], B[m], npass[m], np.sqrt(np.maximum(Q[m], 0)), owner[m]
            p, psd = slope_boot(e, b, ow)
            qs, qsd = slope_boot(e, q, ow)
            ns, nsd = slope_boot(e, nn, ow)
            out[name] = dict(n=int(m.sum()), ell_mean=float(e.mean()), ell_med=float(np.median(e)),
                             mass=float(b.sum()), mass_share=float(b.sum() / tot),
                             p_B=[p, psd], p_sqrtQ=[qs, qsd], p_npass=[ns, nsd],
                             B_over_sqrtQ=float(b.sum() / q.sum()),
                             B_over_sqrt_ell=float((b / np.sqrt(e)).mean()),
                             kmean=float(km[m].mean()),
                             frac_below_cell=float((e < cell[m]).mean()),
                             mass_below_cell=float(b[e < cell[m]].sum() / b.sum()))
        res[tag] = out
        s, mm = out['single'], out['multi']
        print(f"{tag}: nruns={ell.size:6d} single={out['frac_single']:.3f} (mass {out['mass_single']:.3f}) "
              f"max_ell_single={out['ell_max_single']:.0f} min_ell_multi={out['ell_min_multi']:.0f} "
              f"cell={out['cell_med']:.1f}")
        if s:
            print(f"    single: n={s['n']:6d} ellbar={s['ell_mean']:8.1f} p(B)={s['p_B'][0]:+.3f}+-{s['p_B'][1]:.3f} "
                  f"mass={s['mass_share']:.3f} kmean={s['kmean']:.1f}")
        if mm:
            print(f"    multi : n={mm['n']:6d} ellbar={mm['ell_mean']:8.1f} p(B)={mm['p_B'][0]:+.3f}+-{mm['p_B'][1]:.3f} "
                  f"p(sqrtQ)={mm['p_sqrtQ'][0]:.3f} p(npass)={mm['p_npass'][0]:.3f} "
                  f"B/sqrtQ={mm['B_over_sqrtQ']:.3f} mass={mm['mass_share']:.3f} kmean={mm['kmean']:.1f}")
    json.dump(res, open(sys.argv[2], 'w'), indent=1)


main()
