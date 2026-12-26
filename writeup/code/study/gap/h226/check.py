#!/usr/bin/env python3
"""h226: why the lattice model gives c_f = 0.18 and h224 reports 0.33 -- measure the real fragments.

Per fragment: |B|, ell, k, the per-column rms of psi inside it, and the lag-1 autocorrelation of psi
along the fragment.  Reports E|B|/E sqrt(ell), E[|B|/sqrt ell], and the implied per-column rms.
"""
import sys, math, json
import numpy as np

sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core

out = []
for Y0 in (10 ** 10, 10 ** 12):
    X = int(math.isqrt(Y0) // 2)
    xs, x2 = core.block(X)
    rng = np.random.default_rng(99)
    acc = {k: [] for k in ('B', 'ell', 'k', 'ssq', 'lag1', 'npsi')}
    for Y in rng.integers(Y0, int(1.2 * Y0), size=6):
        Y = int(Y)
        a, k, g, alpha, _, _ = core.minim(Y, xs, x2)
        t = alpha - a
        psi = (t - np.floor(t)) - 0.5
        nar = k > 0.44 * g ** (-1 / 6)
        xn = xs[nar]; pn = psi[nar]; kn = k[nar]; x2n = x2[nar]
        rn = Y % x2n
        jn = np.rint(kn * rn / x2n.astype(np.float64)).astype(np.int64) % kn
        nn = Y // x2n
        gap = np.diff(xn) != 1
        sr = np.flatnonzero(np.concatenate(([True], gap)))
        sp = np.flatnonzero(np.concatenate(([True], gap | (np.diff(kn) != 0) | (np.diff(nn) != 0)
                                            | (np.diff(jn) != 0))))
        ends = np.append(sr[1:], xn.size)
        ridx = np.searchsorted(sr, sp, side='right') - 1
        npass = np.bincount(ridx, minlength=sr.size)
        for i in np.flatnonzero(npass == 1):
            s, e = sr[i], ends[i]
            p = pn[s:e]
            if p.size < 3:
                continue
            acc['B'].append(abs(p.sum())); acc['ell'].append(float(p.size))
            acc['k'].append(float(kn[s])); acc['ssq'].append(float((p * p).sum()))
            acc['lag1'].append(float((p[:-1] * p[1:]).sum()))
            acc['npsi'].append(float(p.size - 1))
    A = {k: np.array(v) for k, v in acc.items()}
    n = A['B'].size
    cf_ratio_of_means = A['B'].mean() / np.sqrt(A['ell']).mean()
    cf_mean_of_ratios = (A['B'] / np.sqrt(A['ell'])).mean()
    rms_col = math.sqrt(A['ssq'].sum() / A['ell'].sum())
    lag1 = A['lag1'].sum() / A['npsi'].sum() / (rms_col ** 2)
    rms_B = math.sqrt((A['B'] ** 2).sum() / n)
    rms_over_sqrt = math.sqrt((A['B'] ** 2 / A['ell']).mean())
    d = dict(Y=float(Y0), n=int(n), ell_mean=float(A['ell'].mean()),
             cf_ratio_of_means=float(cf_ratio_of_means), cf_mean_of_ratios=float(cf_mean_of_ratios),
             rms_col=rms_col, lag1=lag1, rms_B=rms_B, rms_over_sqrt_ell=float(rms_over_sqrt),
             sawtooth_rms=1 / math.sqrt(12))
    out.append(d)
    print(f"Y={Y0:.0e} n_frag={n} mean ell={d['ell_mean']:.2f}")
    print(f"   E|B|/E sqrt(ell) = {cf_ratio_of_means:.4f}   E[|B|/sqrt ell] = {cf_mean_of_ratios:.4f}"
          f"   sqrt(E[B^2/ell]) = {rms_over_sqrt:.4f}")
    print(f"   per-column rms psi = {rms_col:.4f} (sawtooth 1/sqrt12 = {1/math.sqrt(12):.4f}), "
          f"lag-1 corr = {lag1:+.4f}")
    print(f"   independent-sign prediction E|B| = sqrt(2/pi)*rms*sqrt(ell) -> c_f = "
          f"{math.sqrt(2/math.pi)*rms_col:.4f}")
json.dump(out, open('check.json', 'w'), indent=1)
