#!/usr/bin/env python3
"""h224 item 4: the flat 0.0933 is a crossover between a rising fragment term and a falling bulk term.

Per Y: split sum|B_run| into the single-passage (fragment) and multi-passage (bulk) parts, divide by
mu = V, and fit each part's exponent in Y.  Bootstrap over Y within each scale.

Usage: split.py out.json
"""
import sys, json, math
import numpy as np

SCALES = [('1e7', 1e7), ('1e8', 1e8), ('1e9', 1e9), ('1e10', 1e10), ('1e11', 1e11)]
H221 = '/home/bas/praime/writeup/code/study/gap/h221/r%s.npz'


def main():
    rows = []
    for tag, Yc in SCALES:
        d = np.load(H221 % tag)
        nY = int(d['meta'][2]); K0 = float(d['meta'][3])
        ell = d['r_ell']; B = np.abs(d['r_Br']); npass = d['r_npass']; owner = d['r_owner']
        V = d['V']                                   # mu per Y
        single = npass <= 1.0
        nYs = V.size
        # per-Y sums
        ms = np.bincount(owner.astype(np.int64), weights=B * single, minlength=nYs)
        mm = np.bincount(owner.astype(np.int64), weights=B * (~single), minlength=nYs)
        ns = np.bincount(owner.astype(np.int64), weights=single.astype(float), minlength=nYs)
        nm = np.bincount(owner.astype(np.int64), weights=(~single).astype(float), minlength=nYs)
        ls = np.bincount(owner.astype(np.int64), weights=ell * single, minlength=nYs)
        lm = np.bincount(owner.astype(np.int64), weights=ell * (~single), minlength=nYs)
        rs, rm, rt = ms / V, mm / V, (ms + mm) / V

        def mv(a):
            return float(a.mean()), float(a.std() / math.sqrt(a.size))
        rows.append(dict(tag=tag, Y=Yc, K0=K0, nY=nYs,
                         tot=mv(rt), frag=mv(rs), bulk=mv(rm),
                         nfrag=mv(ns), nbulk=mv(nm),
                         ellfrag=float(ls.sum() / max(ns.sum(), 1)),
                         ellbulk=float(lm.sum() / max(nm.sum(), 1)),
                         colfrag=mv(ls), colbulk=mv(lm), mu=float(V.mean())))
        r = rows[-1]
        print(f"{tag}: mu={r['mu']:9.1f} tot={r['tot'][0]:.5f}+-{r['tot'][1]:.5f} "
              f"frag={r['frag'][0]:.5f}+-{r['frag'][1]:.5f} bulk={r['bulk'][0]:.5f}+-{r['bulk'][1]:.5f} "
              f"Nfrag={r['nfrag'][0]:7.2f} Nbulk={r['nbulk'][0]:6.2f} "
              f"ellfrag={r['ellfrag']:6.1f} ellbulk={r['ellbulk']:9.1f}")

    lY = np.log(np.array([r['Y'] for r in rows]))
    out = dict(rows=rows)
    for key in ('tot', 'frag', 'bulk', 'nfrag', 'nbulk'):
        v = np.array([r[key][0] for r in rows])
        e = np.array([max(r[key][1], 1e-12) for r in rows])
        w = 1.0 / (e / v) ** 2
        p = np.polyfit(lY, np.log(v), 1, w=np.sqrt(w))
        # jackknife over the five scales
        js = [float(np.polyfit(np.delete(lY, i), np.log(np.delete(v, i)), 1)[0]) for i in range(len(v))]
        out['exp_' + key] = [float(p[0]), float(np.std(js) * 2)]
        print(f"  exponent of {key:6s} in Y: {p[0]:+.4f}  (jackknife spread {np.std(js)*2:.4f})")
    # the two terms' crossover
    f = np.array([r['frag'][0] for r in rows]); b = np.array([r['bulk'][0] for r in rows])
    print(f"  frag/bulk ratio: {' '.join(f'{x:.3f}' for x in f/b)}")
    out['frag_over_bulk'] = [float(x) for x in f / b]
    json.dump(out, open(sys.argv[1], 'w'), indent=1)


main()
