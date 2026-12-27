#!/usr/bin/env python3
"""h231 (revised after P1's failure): the SIGNS of fragment sums, model-free.

P1 as registered fails: the sawtooth argument is u = alpha - a and a_x is NOT frozen inside a
fragment, so B is a function of (ell, theta, c, gamma) only up to the threshold drift.  Here:
 - exact decomposition (by construction),
 - frozen-a reconstruction residual, quantified,
 - model-free first harmonic Z = sum_h e(u_h), B ~ -Im(Z)/pi, phase phi = arg(Z)/2pi,
 - discrepancies of c = (alpha-a)|_{x0}, of phi, and sign totals against the sign-flip null.

Usage: signs2.py Yc nY seed out.json
"""
import sys, math, json
import numpy as np

sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core

NB = 12


def disc(u):
    if u.size == 0:
        return float('nan')
    v = np.sort(u % 1.0); n = v.size
    i = np.arange(1, n + 1)
    return float(max(np.max(i / n - v), np.max(v - (i - 1) / n)))


def one(Y, xs, x2):
    a, k, g, alpha, _, _ = core.minim(Y, xs, x2)
    t = alpha - a
    u_all = t - np.floor(t)
    psi = u_all - 0.5
    V = float((alpha >= a).sum())
    beta = (Y % x2) / x2.astype(np.float64)
    nar = k > 0.44 * g ** (-1 / 6)
    if not nar.any():
        return None
    xn = xs[nar]; pn = psi[nar]; kn = k[nar]; bn = beta[nar]; x2n = x2[nar]
    gn = g[nar]; an = alpha[nar]; aa = a[nar]; un = u_all[nar]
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
    st = sr[f]; en = ends[f]; Bf = B[f]; Lf = ell[f]
    c = un[st]; th = (-bn[st]) % 1.0; gf = gn[st]
    # frozen-a reconstruction from (ell, theta, c, gamma)
    Lmax = int(Lf.max()); H = np.arange(Lmax, dtype=np.float64)
    M = c[:, None] + H[None, :] * th[:, None] + gf[:, None] * H[None, :] ** 2
    mask = H[None, :] < Lf[:, None]
    Brec = (((M - np.floor(M)) - 0.5) * mask).sum(axis=1)
    rfro = np.abs(Brec - Bf)
    # model-free first harmonic on the true arguments
    E = np.exp(2j * np.pi * un)
    Zr = np.add.reduceat(E.real, sr)[f]
    Zi = np.add.reduceat(E.imag, sr)[f]
    Z = Zr + 1j * Zi
    pred = -Zi / np.pi
    phi = (np.angle(Z) / (2 * np.pi)) % 1.0
    sg = np.sign(Bf); sgp = np.sign(pred)
    cb = np.minimum((phi * NB).astype(np.int64), NB - 1)
    cells = {}
    for b in range(NB):
        m = cb == b
        if m.sum():
            cells[str(b)] = [int(m.sum()), float(Bf[m].sum()), float(np.abs(Bf[m]).sum())]
    n = Bf.size
    return {'Y': float(Y), 'V': V, 'nfrag': n, 'Cnar': float(pn.sum()),
            'rfro_med': float(np.median(rfro)), 'rfro_max': float(rfro.max()),
            'rfro_rel': float(np.median(rfro) / np.median(np.abs(Bf))),
            'sumB': float(np.abs(Bf).sum()), 'Stot': float(Bf.sum()),
            'sgn_sum': float(sg.sum()), 'sgn_agree': float((sg == sgp).mean()),
            'corr_pred': float(np.corrcoef(Bf, pred)[0, 1]) if n > 2 else float('nan'),
            'ec_re': float(np.cos(2 * np.pi * c).sum()), 'ec_im': float(np.sin(2 * np.pi * c).sum()),
            'ep_re': float(np.cos(2 * np.pi * phi).sum()), 'ep_im': float(np.sin(2 * np.pi * phi).sum()),
            'Dc': disc(c), 'Dphi': disc(phi), 'Dth': disc(th),
            'ellmean': float(Lf.mean()), 'cells': cells}


def main():
    Yc, nY, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    X = int(math.isqrt(Yc) // 2)
    xs, x2 = core.block(X)
    rng = np.random.default_rng(seed)
    Ys = np.unique(rng.integers(Yc, Yc + int(0.2 * Yc), size=nY))
    rows = [r for r in (one(int(Y), xs, x2) for Y in Ys) if r is not None]
    json.dump({'Yc': float(Yc), 'X': float(X), 'seed': seed, 'NB': NB,
               'nY': len(rows), 'rows': rows}, open(out, 'w'))
    N = np.array([r['nfrag'] for r in rows], dtype=float)
    sg = np.array([r['sgn_sum'] for r in rows])
    Ntot = N.sum()
    ep = np.hypot(np.sum([r['ep_re'] for r in rows]), np.sum([r['ep_im'] for r in rows]))
    ec = np.hypot(np.sum([r['ec_re'] for r in rows]), np.sum([r['ec_im'] for r in rows]))
    print(f"Y={Yc:.1e} X={X} nY={len(rows)} nfrag/Y={N.mean():.1f} Ntot={Ntot:.0f} ell={np.mean([r['ellmean'] for r in rows]):.2f}")
    print(f"  frozen-a resid med={np.median([r['rfro_med'] for r in rows]):.4f} rel={np.median([r['rfro_rel'] for r in rows]):.4f}")
    print(f"  m=1 (model-free) sign_agree={np.mean([r['sgn_agree'] for r in rows]):.4f} corr={np.nanmean([r['corr_pred'] for r in rows]):.4f}")
    print(f"  D*(c)={np.mean([r['Dc'] for r in rows]):.4f}  D*(phi)={np.mean([r['Dphi'] for r in rows]):.4f}  D*(theta)={np.mean([r['Dth'] for r in rows]):.4f}")
    print(f"  POOLED |sum e(c)|/sqrtN={ec/math.sqrt(Ntot):.3f}  |sum e(phi)|/sqrtN={ep/math.sqrt(Ntot):.3f}  |sum sgn|/sqrtN={abs(sg.sum())/math.sqrt(Ntot):.3f}")
    print(f"  per-Y |sum sgn|/sqrtN mean={np.mean(np.abs(sg)/np.sqrt(N)):.3f}")


main()
