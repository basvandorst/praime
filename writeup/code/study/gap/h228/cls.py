#!/usr/bin/env python3
"""h228: signed fragment sums per beta'-class, one scale per call.

For each random Y on a 20 % window above Yc, over the block x in (X, 2X], X = isqrt(Y)//2:
fragments = maximal contiguous narrow runs with npass == 1 (section 267), each with
B = sum of psi over its columns, length ell, beta' at its start and its mean beta'.
Classes: nearest j0/k0 with k0 <= kmax (h226's split_beta.py convention at kmax = 3).

Emits per Y: the signed class sums (both labellings), S_tot, sum|B|, sum B^2, sum ell/12,
class counts, per-class B^2 and ell totals, and theta-binned (B^2, ell) for the reweighting test.

Usage: cls.py Yc nY seed out.json [--impl mine] [--kmax 3] [--nbin 20]
"""
import sys, math, json
import numpy as np

sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h224')
import core


def candidates(kmax):
    """(value, label) for every j/k in [0,1] with k <= kmax, plus 1; label is the denominator."""
    out = [(0.0, '0/1'), (1.0, '0/1')]
    for k in range(2, kmax + 1):
        for j in range(1, k):
            if math.gcd(j, k) == 1:
                out.append((j / k, f'1/{k}'))
    return out


def one(Y, xs, x2, impl, cands, nbin):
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
    xn = xs[nar]; pn = psi[nar]; kn = k[nar]; bn = beta[nar]; x2n = x2[nar]
    rn = Y % x2n
    jn = np.rint(kn * rn / x2n.astype(np.float64)).astype(np.int64) % kn
    nn = Y // x2n
    gap = np.diff(xn) != 1
    newr = np.concatenate(([True], gap))
    newp = np.concatenate(([True], gap | (np.diff(kn) != 0) | (np.diff(nn) != 0) | (np.diff(jn) != 0)))
    sr = np.flatnonzero(newr); sp = np.flatnonzero(newp)
    Br = np.add.reduceat(pn, sr)
    ends = np.append(sr[1:], xn.size)
    ell = (ends - sr).astype(np.float64)
    ridx = np.searchsorted(sr, sp, side='right') - 1
    npass = np.bincount(ridx, minlength=sr.size).astype(np.float64)
    f = npass == 1.0
    if not f.any():
        return None
    Bf = Br[f]; Lf = ell[f]
    st = sr[f]; en = ends[f]
    b_start = bn[st]
    b_mean = np.array([bn[s:e].mean() for s, e in zip(st, en)])
    # theta = -beta' mod 1
    th_start = (-b_start) % 1.0
    vals = np.array([c[0] for c in cands])
    labs = [c[1] for c in cands]
    res = {'Y': float(Y), 'V': V, 'nfrag': int(Bf.size),
           'sumB': float(np.abs(Bf).sum()), 'sumB2': float((Bf * Bf).sum()),
           'sumL12': float((Lf / 12.0).sum()), 'Stot': float(Bf.sum()),
           'ellmean': float(Lf.mean()), 'nnar': int(xn.size), 'Cnar': float(pn.sum())}
    for tag, bb in (('s', b_start), ('m', b_mean)):
        idx = np.argmin(np.abs(bb[:, None] - vals[None, :]), axis=1)
        lab = np.array([labs[i] for i in idx])
        d = {}
        for L in sorted(set(labs)):
            m = lab == L
            d[L] = dict(n=int(m.sum()), S=float(Bf[m].sum()), A=float(np.abs(Bf[m]).sum()),
                        B2=float((Bf[m] * Bf[m]).sum()), L12=float((Lf[m] / 12.0).sum()))
        res['cls_' + tag] = d
    # theta bins for the reweighting test (uniform in theta)
    bi = np.minimum((th_start * nbin).astype(np.int64), nbin - 1)
    res['tb_B2'] = [float((Bf[bi == i] ** 2).sum()) for i in range(nbin)]
    res['tb_L12'] = [float((Lf[bi == i] / 12.0).sum()) for i in range(nbin)]
    res['tb_n'] = [int((bi == i).sum()) for i in range(nbin)]
    return res


def main():
    Yc, nY, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    impl = 'mine' if '--impl' in sys.argv and sys.argv[sys.argv.index('--impl') + 1] == 'mine' else 'core'
    kmax = int(sys.argv[sys.argv.index('--kmax') + 1]) if '--kmax' in sys.argv else 3
    nbin = int(sys.argv[sys.argv.index('--nbin') + 1]) if '--nbin' in sys.argv else 20
    X = int(math.isqrt(Yc) // 2)
    xs, x2 = core.block(X)
    rng = np.random.default_rng(seed)
    Ys = np.unique(rng.integers(Yc, Yc + int(0.2 * Yc), size=nY))
    cands = candidates(kmax)
    rows = [r for r in (one(int(Y), xs, x2, impl, cands, nbin) for Y in Ys) if r is not None]
    json.dump({'Yc': float(Yc), 'X': float(X), 'impl': impl, 'kmax': kmax, 'nbin': nbin,
               'seed': seed, 'nY': len(rows), 'rows': rows}, open(out, 'w'))
    S = np.array([r['Stot'] for r in rows])
    print(f"Y={Yc:.1e} X={X} nY={len(rows)} kmax={kmax} impl={impl} "
          f"nfrag={np.mean([r['nfrag'] for r in rows]):.1f} "
          f"ell={np.mean([r['ellmean'] for r in rows]):.2f} "
          f"sumB/V={np.mean([r['sumB']/r['V'] for r in rows]):.5f} "
          f"B2/L12={np.sum([r['sumB2'] for r in rows])/np.sum([r['sumL12'] for r in rows]):.4f} "
          f"rms(Stot)={S.std():.3f}")


main()
