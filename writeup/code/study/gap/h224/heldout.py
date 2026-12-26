#!/usr/bin/env python3
"""h224: score the held-out 1e12 run (and the 1e10 reproduction) against PREDICTION2.txt.

Usage: heldout.py file.npz label out.json
"""
import sys, json, math
import numpy as np


def slope_boot(ell, y, owner, nboot=200, seed=3):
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
    return (float(np.mean(sl)), float(np.std(sl))) if sl else (float('nan'), float('nan'))


def main():
    d = np.load(sys.argv[1]); label = sys.argv[2]
    nYs = d['V'].size; K0 = float(d['meta'][3]); Yc = float(d['meta'][0])
    ell = d['r_ell']; B = np.abs(d['r_Br']); npass = d['r_npass']
    Q = d['r_Q_in']; owner = d['r_owner'].astype(np.int64); km = d['r_kmean']; V = d['V']
    single = npass <= 1.0
    ms = np.bincount(owner, weights=B * single, minlength=nYs) / V
    mm = np.bincount(owner, weights=B * (~single), minlength=nYs) / V
    ns = np.bincount(owner, weights=single.astype(float), minlength=nYs)
    nm = np.bincount(owner, weights=(~single).astype(float), minlength=nYs)

    def mv(a):
        return float(a.mean()), float(a.std() / math.sqrt(a.size))
    frag, bulk, tot = mv(ms), mv(mm), mv(ms + mm)
    out = dict(label=label, Y=Yc, K0=K0, nY=nYs, tot=tot, frag=frag, bulk=bulk,
               frag_over_bulk=frag[0] / bulk[0], nfrag=mv(ns), nbulk=mv(nm),
               ell_frag=float((ell * single).sum() / max(single.sum(), 1)),
               ell_bulk=float((ell * ~single).sum() / max((~single).sum(), 1)),
               count_share_single=float(single.mean()),
               mass_share_single=float(B[single].sum() / B.sum()),
               kmean_frag=float(km[single].mean()), kmean_bulk=float(km[~single].mean()))
    for name, m in (('single', single), ('multi', ~single)):
        e, b, ow = ell[m], B[m], owner[m]
        q = np.sqrt(np.maximum(Q[m], 0)); nn = npass[m]
        p, sd = slope_boot(e, b, ow)
        qs, qsd = slope_boot(e, q, ow)
        ns_, nsd = slope_boot(e, nn, ow)
        out[name] = dict(n=int(m.sum()), p_B=[p, sd], p_sqrtQ=[qs, qsd], p_npass=[ns_, nsd],
                         B_over_sqrtQ=float(b.sum() / max(q.sum(), 1e-12)),
                         ell_mean=float(e.mean()))
    print(f"{label}: tot={tot[0]:.5f}+-{tot[1]:.5f} frag={frag[0]:.5f}+-{frag[1]:.5f} "
          f"bulk={bulk[0]:.5f}+-{bulk[1]:.5f} frag/bulk={out['frag_over_bulk']:.3f}")
    print(f"   Nfrag={out['nfrag'][0]:.1f} Nbulk={out['nbulk'][0]:.1f} ell_frag={out['ell_frag']:.1f} "
          f"count_single={out['count_share_single']:.3f} mass_single={out['mass_share_single']:.3f}")
    for name in ('single', 'multi'):
        o = out[name]
        print(f"   {name:6s}: n={o['n']:6d} p(B)={o['p_B'][0]:+.3f}+-{o['p_B'][1]:.3f} "
              f"p(sqrtQ)={o['p_sqrtQ'][0]:+.3f} p(npass)={o['p_npass'][0]:+.3f} "
              f"B/sqrtQ={o['B_over_sqrtQ']:.3f} ellbar={o['ell_mean']:.1f}")
    json.dump(out, open(sys.argv[3], 'w'), indent=1)


main()
