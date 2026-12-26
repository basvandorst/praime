#!/usr/bin/env python3
"""h216: h214's overlap test.  Differenced kernel  psi(alpha) - psi(alpha+b)
  = (2/pi) sum_m (1/m) sin(pi m b) cos(2 pi m (alpha + b/2)),
coefficient magnitude c_m = (2/pi m)|sin(pi m b)| ~ min(2/pi m, 2 b).

Q1: the m = 1 share of the differenced l^1 mass (registered: ~ 1/ln(1/b)).
Q2: does the r = 1 van der Corput saving SURVIVE the damping (compound) or not (trade)?
    ratio_m = |W_m| / l1_m with W_m the signed sum.  Section 255: undifferenced ratio_1 is
    13-26x below ratio_{m>=2}.  Compound  <=> the differenced ratio_1 keeps that factor.

Usage: diffk.py Y X nY seed out.json
"""
import sys, json, math
import numpy as np

sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core

MS = [1, 2, 3, 4, 6, 8, 12, 16, 24, 32]


def main():
    Yc, X, nY, seed, out = (int(float(sys.argv[1])), int(sys.argv[2]),
                            int(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
    xs, x2 = core.block(X)
    rng = np.random.default_rng(seed)
    Ys = np.unique(rng.integers(Yc, Yc + int(0.01 * Yc), size=nY))
    acc = {m: dict(W=[], l1=[], Wu=[], l1u=[]) for m in MS}
    bbar, share1, share1u, mus = [], [], [], []
    for Y in Ys:
        Y = int(Y)
        a, k, g, alpha, _, _ = core.minim(Y, xs, x2)
        b = 1.0 - a
        nar = k > 0.44 * g ** (-1 / 6)
        al, bb = alpha[nar], b[nar]
        if al.size == 0:
            continue
        mus.append(float((alpha >= a).sum()))
        bbar.append(float(bb.mean()))
        tot_d = 0.0
        tot_u = 0.0
        c1d = c1u = None
        for m in MS:
            s = np.sin(math.pi * m * bb)
            cd = (2.0 / (math.pi * m)) * np.abs(s)                       # differenced
            Wd = float(((2.0 / (math.pi * m)) * s *
                        np.cos(2 * math.pi * m * (al + bb / 2))).sum())
            cu = np.full(al.shape, 1.0 / (math.pi * m))                  # undifferenced
            Wu = float((-(1.0 / (math.pi * m)) * np.sin(2 * math.pi * m * al)).sum())
            acc[m]['W'].append(Wd); acc[m]['l1'].append(float(cd.sum()))
            acc[m]['Wu'].append(Wu); acc[m]['l1u'].append(float(cu.sum()))
            tot_d += float(cd.sum()); tot_u += float(cu.sum())
            if m == 1:
                c1d, c1u = float(cd.sum()), float(cu.sum())
        share1.append(c1d / tot_d); share1u.append(c1u / tot_u)
    nn = len(bbar)
    bm = float(np.mean(bbar))
    res = dict(Y=Yc, X=X, nY=nn, mu=round(float(np.mean(mus)), 2),
               bbar=round(bm, 5), K0=round(1.1447 * Yc ** (1 / 6), 3),
               one_over_b=round(1 / bm, 2),
               share_m1_differenced=round(float(np.mean(share1)), 4),
               share_m1_undifferenced=round(float(np.mean(share1u)), 4),
               pred_1_over_ln_inv_b=round(1 / math.log(1 / bm), 4),
               note='shares over the truncated set m in ' + str(MS))
    tab = {}
    for m in MS:
        W = np.array(acc[m]['W']); l1 = np.array(acc[m]['l1'])
        Wu = np.array(acc[m]['Wu']); l1u = np.array(acc[m]['l1u'])
        rms = float(np.sqrt((W ** 2).mean())); rmsu = float(np.sqrt((Wu ** 2).mean()))
        tab[str(m)] = dict(
            l1=round(float(l1.mean()), 4), rms_W=round(rms, 4),
            ratio_diff=round(rms / float(l1.mean()), 5),
            l1_undiff=round(float(l1u.mean()), 4), rms_Wu=round(rmsu, 4),
            ratio_undiff=round(rmsu / float(l1u.mean()), 5),
            damping=round(float(l1.mean()) / float(l1u.mean()), 4))
    res['by_m'] = tab
    r = {m: tab[str(m)] for m in MS}
    res['vdC_factor_undiff'] = round(
        float(np.mean([r[m]['ratio_undiff'] for m in MS if m >= 2])) / r[1]['ratio_undiff'], 3)
    res['vdC_factor_diff'] = round(
        float(np.mean([r[m]['ratio_diff'] for m in MS if m >= 2])) / r[1]['ratio_diff'], 3)
    json.dump(res, open(out, 'w'), indent=1)
    print(json.dumps(res, indent=1))


main()
