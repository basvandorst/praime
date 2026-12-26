#!/usr/bin/env python3
"""h226: fragment / bulk population statistics of the narrow runs, one scale per call.

Per random Y on a 20 % window above Yc, over the block x in (X, 2X], X = isqrt(Y)//2:
  N_frag, N_bulk, ell_frag, ell_bulk, kbar_frag, kbar_bulk, mass_frag, mass_bulk, mu = V',
with the fragment/bulk split on n_pass == 1 (section 267's four coincident cuts).

Usage: frag.py Yc nY seed out.json [--impl mine]
"""
import sys, math, json
import numpy as np

sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h224')
import core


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
    nar = k > 0.44 * g ** (-1 / 6)
    if not nar.any():
        return None
    xn = xs[nar]; psin = psi[nar]; kn = k[nar]; x2n = x2[nar]
    rn = Y % x2n
    jn = np.rint(kn * rn / x2n.astype(np.float64)).astype(np.int64) % kn
    nn = Y // x2n
    gap = np.diff(xn) != 1
    newr = np.concatenate(([True], gap))
    newp = np.concatenate(([True], gap | (np.diff(kn) != 0) | (np.diff(nn) != 0) | (np.diff(jn) != 0)))
    sr = np.flatnonzero(newr); sp = np.flatnonzero(newp)
    Br = np.add.reduceat(psin, sr)
    Bp = np.add.reduceat(psin, sp)
    ends = np.append(sr[1:], xn.size)
    ell = (ends - sr).astype(np.float64)
    ridx = np.searchsorted(sr, sp, side='right') - 1
    npass = np.bincount(ridx, minlength=sr.size).astype(np.float64)
    plen = np.diff(np.append(sp, xn.size)).astype(np.float64)
    kmean = np.bincount(ridx, weights=plen * kn[sp], minlength=sr.size) / np.maximum(ell, 1e-30)
    Qin = np.bincount(ridx, weights=Bp * Bp, minlength=sr.size)
    f = npass == 1.0
    b = ~f
    ab = np.abs(Br)
    out = dict(V=V, nrun=float(sr.size),
               Nf=float(f.sum()), Nb=float(b.sum()),
               Mf=float(ab[f].sum()), Mb=float(ab[b].sum()),
               Lf=float(ell[f].mean()) if f.any() else 0.0,
               Lb=float(ell[b].mean()) if b.any() else 0.0,
               Kf=float(kmean[f].mean()) if f.any() else 0.0,
               Kb=float(kmean[b].mean()) if b.any() else 0.0,
               npb=float(npass[b].mean()) if b.any() else 0.0,
               Qb=float(np.sqrt(Qin[b]).mean()) if b.any() else 0.0,
               nnar=float(xn.size), Cnar=float(psin.sum()), Ap=float(np.abs(Bp).sum()))
    return out


def main():
    Yc, nY, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    impl = 'mine' if '--impl' in sys.argv and sys.argv[sys.argv.index('--impl') + 1] == 'mine' else 'core'
    X = int(math.isqrt(Yc) // 2)
    xs, x2 = core.block(X)
    rng = np.random.default_rng(seed)
    Ys = np.unique(rng.integers(Yc, Yc + int(0.2 * Yc), size=nY))
    rows = [r for r in (one(int(Y), xs, x2, impl) for Y in Ys) if r is not None]
    keys = list(rows[0])
    arr = {k: np.array([r[k] for r in rows]) for k in keys}
    n = len(rows)
    res = {'Yc': float(Yc), 'X': float(X), 'nY': n, 'impl': impl, 'seed': seed}
    g0 = Yc / (X + 1.0) ** 3
    res['gamma0'] = g0
    res['g13'] = g0 ** (-1 / 3)
    res['g12'] = g0 ** (-1 / 2)
    res['K0'] = 1.1447 * g0 ** (-1 / 3)
    for k in keys:
        res[k] = float(arr[k].mean())
        res[k + '_se'] = float(arr[k].std(ddof=1) / math.sqrt(n)) if n > 1 else 0.0
    # mass shares relative to mu = V'
    for nm, num in (('fshare', 'Mf'), ('bshare', 'Mb')):
        v = arr[num] / arr['V']
        res[nm] = float(v.mean()); res[nm + '_se'] = float(v.std(ddof=1) / math.sqrt(n)) if n > 1 else 0.0
    v = (arr['Mf'] + arr['Mb']) / arr['V']
    res['tshare'] = float(v.mean()); res['tshare_se'] = float(v.std(ddof=1) / math.sqrt(n)) if n > 1 else 0.0
    v = arr['Ap'] / arr['V']
    res['pshare'] = float(v.mean())
    json.dump(res, open(out, 'w'), indent=1)
    print(f"Y={Yc:.1e} X={X} nY={n} K0={res['K0']:.2f} | Nf={res['Nf']:.1f}+-{res['Nf_se']:.1f} "
          f"Nb={res['Nb']:.2f}+-{res['Nb_se']:.2f} Lf={res['Lf']:.2f}+-{res['Lf_se']:.2f} "
          f"Lb={res['Lb']:.0f} Kf={res['Kf']:.2f} Kb={res['Kb']:.2f} | "
          f"Nf/g12={res['Nf']/res['g12']:.4f} Lf/g13={res['Lf']/res['g13']:.4f} "
          f"Nb/g13={res['Nb']/res['g13']:.4f} Kf/K0={res['Kf']/res['K0']:.4f} | "
          f"frag={res['fshare']:.5f} bulk={res['bshare']:.5f} tot={res['tshare']:.5f} "
          f"pass={res['pshare']:.4f}")


main()
