"""h276: B_bulk against k_b with a real error bar, and the N_f / l_f orders, from ONE pass per Y.

Section 276 computed B_bulk = 12 Q_b/(N_b l_b) by mixing h232's Q (seed 2027) with h226's
populations (seed 5101).  Here both come from the same pass at the same Y, so the ratio is an
estimand rather than a cross-sample quotient.  Exact integer fractional parts throughout
(core.minim = h210/safe.py's stopping rule with integer (Y mod x^2)/x^2).
"""
import sys, math, json
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core

CP = 0.692543 * math.log(2)          # c' ln2 = 0.4800343, mu = CP * Y^(1/3)


def one(Y, xs, x2):
    a, k, g, alpha = core.minim(Y, xs, x2)[:4]
    t = alpha - a
    psi = (t - np.floor(t)) - 0.5
    nar = k > 0.44 * g ** (-1 / 6)
    if not nar.any():
        return None
    xn = xs[nar]; pn = psi[nar]; kn = k[nar]; x2n = x2[nar]
    rn = Y % x2n
    jn = np.rint(kn * rn / x2n.astype(np.float64)).astype(np.int64) % kn
    nn = Y // x2n
    gap = np.diff(xn) != 1
    sr = np.flatnonzero(np.concatenate(([True], gap)))
    sp = np.flatnonzero(np.concatenate(([True], gap | (np.diff(kn) != 0)
                                        | (np.diff(nn) != 0) | (np.diff(jn) != 0))))
    Br = np.add.reduceat(pn, sr)
    Bp = np.add.reduceat(pn, sp)
    ends = np.append(sr[1:], xn.size)
    ell = (ends - sr).astype(np.float64)
    ridx = np.searchsorted(sr, sp, side='right') - 1
    npass = np.bincount(ridx, minlength=sr.size).astype(np.float64)
    plen = np.diff(np.append(sp, xn.size)).astype(np.float64)
    kmean = np.bincount(ridx, weights=plen * kn[sp], minlength=sr.size) / np.maximum(ell, 1e-30)
    f = npass == 1.0; b = ~f
    ab = np.abs(Br)
    return dict(
        Nf=float(f.sum()), Nb=float(b.sum()),
        Lf=float(ell[f].mean()) if f.any() else 0.0,
        Lb=float(ell[b].mean()) if b.any() else 0.0,
        Kf=float(kmean[f].mean()) if f.any() else 0.0,
        Kb=float(kmean[b].mean()) if b.any() else 0.0,
        Qf=float((Br[f] ** 2).sum()), Qb=float((Br[b] ** 2).sum()),
        Mf=float(ab[f].sum()), Mb=float(ab[b].sum()),
        Lmax_f=float(ell[f].max()) if f.any() else 0.0,
        nnar=float(xn.size))


def scale(Yc, nY, seed, label, wfrac=1.0):
    """wfrac = 0.2 reproduces h226/h232's 20 % window above Yc; 1.0 is a full octave."""
    X = int(math.isqrt(int(Yc)) // 2)
    xs, x2 = core.block(X)
    rng = np.random.default_rng(seed)
    rows = []
    # random Y in [Yc, 2Yc), never on a grid commensurate with the periods
    hi = int(Yc) + max(2, int(wfrac * int(Yc)))
    for _ in range(nY):
        Y = int(rng.integers(int(Yc), hi))
        r = one(Y, xs, x2)
        if r is not None:
            r['Y'] = Y
            r['mu'] = CP * Y ** (1 / 3)
            rows.append(r)
    return dict(label=label, Yc=float(Yc), X=X, nY=len(rows), seed=seed,
                wfrac=wfrac, rows=rows)


def agg(d, nboot=600, seed=11):
    """ratio-of-means estimators with a bootstrap over Y"""
    R = d['rows']; m = len(R)
    g = lambda key, idx: np.array([R[i][key] for i in idx], float)
    rng = np.random.default_rng(seed)

    def stat(idx):
        Nb_, Lb_, Qb_ = g('Nb', idx).mean(), g('Lb', idx).mean(), g('Qb', idx).mean()
        Nf_, Lf_, Qf_ = g('Nf', idx).mean(), g('Lf', idx).mean(), g('Qf', idx).mean()
        return (12 * Qb_ / (Nb_ * Lb_), 12 * Qf_ / (Nf_ * Lf_),
                g('Kb', idx).mean(), g('Kf', idx).mean(), Nf_, Lf_,
                g('Lf', idx).mean() / g('Kf', idx).mean(),
                (g('Mf', idx) / g('mu', idx)).mean(), (g('Mb', idx) / g('mu', idx)).mean(),
                ((g('Mf', idx) + g('Mb', idx)) / g('mu', idx)).mean(),
                g('Lmax_f', idx).mean())
    base = stat(np.arange(m))
    bs = np.array([stat(rng.integers(0, m, m)) for _ in range(nboot)])
    se = bs.std(axis=0, ddof=1)
    keys = ('Bkb', 'Bkf', 'Kb', 'Kf', 'Nf', 'Lf', 'rho', 'share_f', 'share_b', 'share_t', 'Lmaxf')
    return {k: {'v': float(v), 'se': float(s)} for k, v, s in zip(keys, base, se)}


if __name__ == '__main__':
    out = {}
    spec = json.loads(sys.argv[1])
    for label, Yc, nY, seed, wfrac in spec:
        d = scale(Yc, nY, seed, label, wfrac)
        a = agg(d)
        out[label] = {'Yc': float(Yc), 'nY': d['nY'], 'X': d['X'], 'seed': seed,
                      'wfrac': wfrac, **a}
        print('%-8s nY=%3d  Bkb=%.5f+-%.5f  Kb=%.3f+-%.3f  Bkb*sqrt(Kb)=%.4f  '
              'rho=%.4f+-%.4f  share_t=%.4f+-%.4f'
              % (label, d['nY'], a['Bkb']['v'], a['Bkb']['se'], a['Kb']['v'], a['Kb']['se'],
                 a['Bkb']['v'] * math.sqrt(a['Kb']['v']), a['rho']['v'], a['rho']['se'],
                 a['share_t']['v'], a['share_t']['se']), flush=True)
        out[label]['rows'] = d['rows']
        json.dump(out, open(sys.argv[2], 'w'))
