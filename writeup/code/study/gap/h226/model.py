#!/usr/bin/env python3
"""h226: (a) the per-fragment rho = ell/k distribution (is rho < 1 structural?),
         (b) item 3: derive the fragment law |B| = c_f sqrt(ell) in the lattice model.

(b) model: B(c) = sum_{h<ell} psi(c + h*j/k + gamma h^2), ell = round(rho*k), averaged over c
    (exact in closed form for the variance, fine grid for E|B|) and over j coprime to k.
    Diagonal variance is ell/12; the model's E[B^2] and E|B|/sqrt(ell) are compared with h224's 0.33.
"""
import sys, math, json
import numpy as np

sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core


def rho_dist(Y):
    X = int(math.isqrt(Y) // 2)
    xs, x2 = core.block(X)
    a, k, g, alpha, _, _ = core.minim(Y, xs, x2)
    nar = k > 0.44 * g ** (-1 / 6)
    xn = xs[nar]; kn = k[nar]; x2n = x2[nar]
    rn = Y % x2n
    jn = np.rint(kn * rn / x2n.astype(np.float64)).astype(np.int64) % kn
    nn = Y // x2n
    gap = np.diff(xn) != 1
    sr = np.flatnonzero(np.concatenate(([True], gap)))
    sp = np.flatnonzero(np.concatenate(([True], gap | (np.diff(kn) != 0) | (np.diff(nn) != 0)
                                        | (np.diff(jn) != 0))))
    ends = np.append(sr[1:], xn.size)
    ell = (ends - sr).astype(np.float64)
    ridx = np.searchsorted(sr, sp, side='right') - 1
    npass = np.bincount(ridx, minlength=sr.size).astype(np.float64)
    kfirst = kn[sr].astype(np.float64)
    f = npass == 1.0
    r = ell[f] / kfirst[f]
    return dict(Y=float(Y), n=int(f.sum()), mean=float(r.mean()), med=float(np.median(r)),
                q90=float(np.quantile(r, 0.9)), q99=float(np.quantile(r, 0.99)),
                mx=float(r.max()), frac_ge1=float((r >= 1).mean()))


def model(k, rho, gam, ngrid=4096):
    """E|B| and E[B^2] over c, averaged over j coprime to k, for ell = round(rho k)."""
    ell = max(1, int(round(rho * k)))
    h = np.arange(ell)
    c = np.arange(ngrid) / ngrid
    tot1 = tot2 = 0.0
    nj = 0
    for j in range(1, k):
        if math.gcd(j, k) != 1:
            continue
        ph = (h * j / k + gam * h * h) % 1.0
        t = (c[:, None] + ph[None, :]) % 1.0
        B = (t - 0.5).sum(axis=1)
        tot1 += np.abs(B).mean(); tot2 += (B * B).mean()
        nj += 1
    return ell, tot1 / nj, tot2 / nj


out = {'rho': [], 'model': []}
for Y in (10 ** 10, 10 ** 12):
    d = rho_dist(Y)
    out['rho'].append(d)
    print(f"rho dist Y={Y:.0e}: n={d['n']} mean={d['mean']:.4f} med={d['med']:.4f} "
          f"q90={d['q90']:.4f} q99={d['q99']:.4f} max={d['mx']:.4f} frac(rho>=1)={d['frac_ge1']:.4f}")

print("\nlattice model (item 3):  k, rho, gamma*ell^2 -> ell, E|B|, E|B|/sqrt(ell), E[B^2]/(ell/12)")
for k, rho in ((27, 0.34), (41, 0.36), (60, 0.37), (84, 0.374), (60, 0.5), (60, 0.9)):
    for gl2 in (0.0, 0.5, 1.0):
        ell0 = max(1, int(round(rho * k)))
        gam = gl2 / ell0 ** 2
        ell, e1, e2 = model(k, rho, gam)
        print(f"  k={k:3d} rho={rho:.3f} g*l^2={gl2:.1f} -> ell={ell:3d} E|B|={e1:.4f} "
              f"c_f={e1/math.sqrt(ell):.4f} E[B^2]/(ell/12)={e2/(ell/12):.4f}")
        out['model'].append(dict(k=k, rho=rho, gl2=gl2, ell=ell, EB=e1,
                                 cf=e1 / math.sqrt(ell), ratio=e2 / (ell / 12)))
json.dump(out, open('model.json', 'w'), indent=1)
