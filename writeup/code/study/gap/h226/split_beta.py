#!/usr/bin/env python3
"""h226: is the positive within-fragment correlation the small-denominator neighbour?
Split fragments by the nearest j0/k0 with k0 <= 3 of their beta', compare lag-1 corr and c_f."""
import sys, math, json
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core
res = []
for Y0 in (10 ** 10, 10 ** 12):
    X = int(math.isqrt(Y0) // 2); xs, x2 = core.block(X)
    rng = np.random.default_rng(99)
    G = {}
    for Y in rng.integers(Y0, int(1.2 * Y0), size=6):
        Y = int(Y)
        a, k, g, alpha, _, _ = core.minim(Y, xs, x2)
        t = alpha - a; psi = (t - np.floor(t)) - 0.5
        beta = (Y % x2) / x2.astype(np.float64)
        nar = k > 0.44 * g ** (-1 / 6)
        xn = xs[nar]; pn = psi[nar]; kn = k[nar]; bn = beta[nar]; x2n = x2[nar]
        rn = Y % x2n; jn = np.rint(kn * rn / x2n.astype(np.float64)).astype(np.int64) % kn
        nn = Y // x2n
        gap = np.diff(xn) != 1
        sr = np.flatnonzero(np.concatenate(([True], gap)))
        sp = np.flatnonzero(np.concatenate(([True], gap | (np.diff(kn) != 0) | (np.diff(nn) != 0) | (np.diff(jn) != 0))))
        ends = np.append(sr[1:], xn.size)
        npass = np.bincount(np.searchsorted(sr, sp, side='right') - 1, minlength=sr.size)
        for i in np.flatnonzero(npass == 1):
            s, e = sr[i], ends[i]
            p = pn[s:e]
            if p.size < 3: continue
            b = bn[s]
            # nearest j0/k0 with k0 <= 3
            cands = [0.0, 1.0, 0.5, 1/3, 2/3]
            lab = min(range(len(cands)), key=lambda q: abs(b - cands[q]))
            lab = {0: '0/1', 1: '0/1', 2: '1/2', 3: '1/3', 4: '1/3'}[lab]
            d = G.setdefault(lab, {'ss': 0.0, 'lg': 0.0, 'np': 0.0, 'B': [], 'el': []})
            d['ss'] += float((p * p).sum()); d['lg'] += float((p[:-1] * p[1:]).sum())
            d['np'] += p.size - 1; d['B'].append(abs(p.sum())); d['el'].append(float(p.size))
    print(f"Y={Y0:.0e}")
    row = {'Y': float(Y0)}
    for lab, d in sorted(G.items()):
        B = np.array(d['B']); el = np.array(d['el'])
        rms = math.sqrt(d['ss'] / el.sum())
        lag1 = d['lg'] / d['np'] / rms ** 2
        cf = B.mean() / np.sqrt(el).mean()
        print(f"   beta' near {lab}: n={B.size:4d} mean ell={el.mean():5.2f} lag1={lag1:+.4f} "
              f"c_f={cf:.4f} (indep {math.sqrt(2/math.pi)*rms:.4f})")
        row[lab] = dict(n=int(B.size), ell=float(el.mean()), lag1=lag1, cf=float(cf))
    res.append(row)
json.dump(res, open('split_beta.json', 'w'), indent=1)
