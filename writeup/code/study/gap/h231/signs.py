#!/usr/bin/env python3
"""h231: the SIGNS of the fragment sums.  One scale per call.

For each random Y on a 20 % window above Yc, over the block x in (X, 2X], X = isqrt(Y)//2:
fragments = maximal contiguous narrow runs with npass == 1.  Per fragment records
(ell, theta, c, gamma, B) and the m=1 reduction -(1/pi) D sin(2 pi c_mid).

Emits per Y: tautology residual, sign totals, phase sums sum e(c), sum e(c_mid), discrepancies,
and per-(class, c-bin) signed cells.

Usage: signs.py Yc nY seed out.json [--impl mine]
"""
import sys, math, json
import numpy as np

sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h224')
import core

NB = 12   # c-bins
KM = 3    # class denominators


def classes(beta, kmax=KM):
    """label index: 0 for beta' near 0/1, 1 for near 1/2, 2 for near 1/3 or 2/3, 3 other."""
    lab = np.full(beta.shape, 3, dtype=np.int64)
    d0 = np.minimum(beta, 1.0 - beta)
    d2 = np.abs(beta - 0.5)
    d3 = np.minimum(np.abs(beta - 1/3), np.abs(beta - 2/3))
    best = np.minimum(np.minimum(d0, d2), d3)
    lab = np.where(best == d0, 0, lab)
    lab = np.where(best == d2, 1, lab)
    lab = np.where(best == d3, 2, lab)
    return lab


def disc(u):
    """Star discrepancy of u in [0,1) against uniform."""
    if u.size == 0:
        return float('nan')
    v = np.sort(u % 1.0); n = v.size
    i = np.arange(1, n + 1)
    return float(max(np.max(i / n - v), np.max(v - (i - 1) / n)))


def one(Y, xs, x2, impl):
    if impl == 'mine':
        import mine
        a, k = mine.minim_mine(Y, xs, x2)
        xf = xs.astype(np.float64)
        g = Y / xf ** 3.0
        alpha = (Y % xs) / xf
    else:
        a, k, g, alpha, _, _ = core.minim(Y, xs, x2)
    t = alpha - a
    psi = (t - np.floor(t)) - 0.5
    V = float((alpha >= a).sum())
    beta = (Y % x2) / x2.astype(np.float64)
    nar = k > 0.44 * g ** (-1 / 6)
    if not nar.any():
        return None
    xn = xs[nar]; pn = psi[nar]; kn = k[nar]; bn = beta[nar]; x2n = x2[nar]; gn = g[nar]
    an = alpha[nar]
    rn = Y % x2n
    jn = np.rint(kn * rn / x2n.astype(np.float64)).astype(np.int64) % kn
    nn = Y // x2n
    gap = np.diff(xn) != 1
    newr = np.concatenate(([True], gap))
    newp = np.concatenate(([True], gap | (np.diff(kn) != 0) | (np.diff(nn) != 0) | (np.diff(jn) != 0)))
    sr = np.flatnonzero(newr); sp = np.flatnonzero(newp)
    B = np.add.reduceat(pn, sr)
    ends = np.append(sr[1:], xn.size)
    ell = (ends - sr).astype(np.float64)
    ridx = np.searchsorted(sr, sp, side='right') - 1
    npass = np.bincount(ridx, minlength=sr.size).astype(np.float64)
    f = npass == 1.0
    if not f.any():
        return None
    st = sr[f]; en = ends[f]
    Bf = B[f]; Lf = ell[f]
    c = an[st]                      # starting phase alpha at x0 (section 258)
    th = (-bn[st]) % 1.0            # theta = -beta' mod 1
    gf = gn[st]
    # P1: rebuild B from (ell, theta, c, gamma)
    Lmax = int(Lf.max())
    H = np.arange(Lmax, dtype=np.float64)
    M = (c[:, None] + H[None, :] * th[:, None] + gf[:, None] * H[None, :] ** 2)
    mask = H[None, :] < Lf[:, None]
    P = ((M - np.floor(M)) - 0.5) * mask
    Brec = P.sum(axis=1)
    resid = np.abs(Brec - Bf)
    # m = 1 reduction
    cm = (c + (Lf - 1) * th / 2.0 + gf * (Lf - 1) * (2 * Lf - 1) / 6.0) % 1.0
    sden = np.sin(np.pi * th)
    D = np.where(np.abs(sden) > 1e-12, np.sin(np.pi * Lf * th) / np.where(np.abs(sden) > 1e-12, sden, 1.0), Lf)
    pred = -(1.0 / np.pi) * D * np.sin(2 * np.pi * cm)
    sg = np.sign(Bf); sgp = np.sign(pred)
    lab = classes(bn[st])
    cb = np.minimum((cm * NB).astype(np.int64), NB - 1)
    cells = {}
    for L in range(4):
        for b in range(NB):
            m = (lab == L) & (cb == b)
            if m.sum():
                cells[f'{L}_{b}'] = [int(m.sum()), float(Bf[m].sum()), float(np.abs(Bf[m]).sum())]
    n = Bf.size
    return {'Y': float(Y), 'V': V, 'nfrag': n, 'Cnar': float(pn.sum()),
            'resid_max': float(resid.max()), 'resid_med': float(np.median(resid)),
            'frac_ok': float((resid <= 1e-9).mean()),
            'sumB': float(np.abs(Bf).sum()), 'Stot': float(Bf.sum()),
            'sgn_sum': float(sg.sum()), 'sgn_agree': float((sg == sgp).mean()),
            'corr_pred': float(np.corrcoef(Bf, pred)[0, 1]) if n > 2 else float('nan'),
            'ec_re': float(np.cos(2 * np.pi * c).sum()), 'ec_im': float(np.sin(2 * np.pi * c).sum()),
            'ecm_re': float(np.cos(2 * np.pi * cm).sum()), 'ecm_im': float(np.sin(2 * np.pi * cm).sum()),
            'Dc': disc(c), 'Dcm': disc(cm), 'Dth': disc(th),
            'ellmean': float(Lf.mean()), 'cells': cells}


def main():
    Yc, nY, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    impl = 'mine' if '--impl' in sys.argv and sys.argv[sys.argv.index('--impl') + 1] == 'mine' else 'core'
    X = int(math.isqrt(Yc) // 2)
    xs, x2 = core.block(X)
    rng = np.random.default_rng(seed)
    Ys = np.unique(rng.integers(Yc, Yc + int(0.2 * Yc), size=nY))
    rows = [r for r in (one(int(Y), xs, x2, impl) for Y in Ys) if r is not None]
    json.dump({'Yc': float(Yc), 'X': float(X), 'impl': impl, 'seed': seed, 'NB': NB,
               'nY': len(rows), 'rows': rows}, open(out, 'w'))
    N = np.array([r['nfrag'] for r in rows], dtype=float)
    sg = np.array([r['sgn_sum'] for r in rows])
    ecm = np.hypot([r['ecm_re'] for r in rows], [r['ecm_im'] for r in rows])
    ec = np.hypot([r['ec_re'] for r in rows], [r['ec_im'] for r in rows])
    print(f"Y={Yc:.1e} X={X} nY={len(rows)} impl={impl} nfrag/Y={N.mean():.1f} ell={np.mean([r['ellmean'] for r in rows]):.2f}")
    print(f"  P1 frac_ok={np.mean([r['frac_ok'] for r in rows]):.4f} resid_med={np.median([r['resid_med'] for r in rows]):.2e}")
    print(f"  P2 sign_agree={np.mean([r['sgn_agree'] for r in rows]):.4f} corr={np.nanmean([r['corr_pred'] for r in rows]):.4f}")
    print(f"  P3 D*(c)={np.mean([r['Dc'] for r in rows]):.4f} |sum e(c)|/sqrtN={np.mean(ec/np.sqrt(N)):.3f}")
    print(f"  P4 D*(c_mid)={np.mean([r['Dcm'] for r in rows]):.4f} |sum e(c_mid)|/sqrtN={np.mean(ecm/np.sqrt(N)):.3f}")
    print(f"  P5 |sum sgn|/sqrtN={np.mean(np.abs(sg)/np.sqrt(N)):.3f} pooled={abs(sg.sum())/math.sqrt(N.sum()):.3f}")
    print(f"  D*(theta)={np.mean([r['Dth'] for r in rows]):.4f}")


main()
