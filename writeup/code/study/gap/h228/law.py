#!/usr/bin/env python3
"""h228: (i) the per-fragment second-moment law, (ii) the permutation-label null,
(iii) the exact label-disagreement rate, (iv) the theta-average identity by fine integration.

Law:  E_c[B^2] = (ell/12) [ 1 + 2 sum_{d=1}^{ell-1} (1 - d/ell) 6B_2({d theta}) ],  theta = -beta' mod 1.
Identity:  int_0^1 of the bracket d(theta) = 1 exactly, for every ell (since int_0^1 B_2 = 0).

Usage: law.py Yc nY seed out.json [--impl mine] [--kmax 3] [--nperm 40]
"""
import sys, math, json
import numpy as np

sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h224')
import core

B2f = lambda t: t * t - t + 1.0 / 6.0            # B_2 on [0,1)


def bracket(ell, th):
    """1 + 2 sum_{d<ell} (1-d/ell) 6B_2({d th}) for arrays of equal length."""
    out = np.ones_like(th)
    mx = int(ell.max()) if ell.size else 0
    for d in range(1, mx):
        m = ell > d
        if not m.any():
            continue
        t = (d * th[m]) % 1.0
        out[m] += 2.0 * (1.0 - d / ell[m]) * 6.0 * B2f(t)
    return out


def candidates(kmax):
    out = [(0.0, '0/1'), (1.0, '0/1')]
    for k in range(2, kmax + 1):
        for j in range(1, k):
            if math.gcd(j, k) == 1:
                out.append((j / k, f'1/{k}'))
    return out


def frags(Y, xs, x2, impl):
    if impl == 'mine':
        import mine
        a, k = mine.minim_mine(Y, xs, x2)
        xf = xs.astype(np.float64); g = Y / xf ** 3.0; alpha = (Y % xs) / xf
    else:
        a, k, g, alpha, _, _ = core.minim(Y, xs, x2)
    t = alpha - a
    psi = (t - np.floor(t)) - 0.5
    beta = (Y % x2) / x2.astype(np.float64)
    nar = k > 0.44 * g ** (-1 / 6)
    if not nar.any():
        return None
    xn = xs[nar]; pn = psi[nar]; kn = k[nar]; bn = beta[nar]; x2n = x2[nar]
    rn = Y % x2n
    jn = np.rint(kn * rn / x2n.astype(np.float64)).astype(np.int64) % kn
    nn = Y // x2n
    gap = np.diff(xn) != 1
    sr = np.flatnonzero(np.concatenate(([True], gap)))
    sp = np.flatnonzero(np.concatenate(([True], gap | (np.diff(kn) != 0) | (np.diff(nn) != 0) | (np.diff(jn) != 0))))
    Br = np.add.reduceat(pn, sr)
    ends = np.append(sr[1:], xn.size)
    ell = (ends - sr).astype(np.float64)
    npass = np.bincount(np.searchsorted(sr, sp, side='right') - 1, minlength=sr.size).astype(np.float64)
    f = npass == 1.0
    st, en = sr[f], ends[f]
    bmean = np.array([bn[s:e].mean() for s, e in zip(st, en)]) if st.size else np.zeros(0)
    V = float((alpha >= a).sum())
    return Br[f], ell[f], bn[st], bmean, V


def main():
    Yc, nY, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    impl = 'mine' if '--impl' in sys.argv and sys.argv[sys.argv.index('--impl') + 1] == 'mine' else 'core'
    kmax = int(sys.argv[sys.argv.index('--kmax') + 1]) if '--kmax' in sys.argv else 3
    nperm = int(sys.argv[sys.argv.index('--nperm') + 1]) if '--nperm' in sys.argv else 40
    X = int(math.isqrt(Yc) // 2)
    xs, x2 = core.block(X)
    rng = np.random.default_rng(seed)
    Ys = np.unique(rng.integers(Yc, Yc + int(0.2 * Yc), size=nY))
    cands = candidates(kmax); vals = np.array([c[0] for c in cands]); labs = [c[1] for c in cands]
    ulab = sorted(set(labs))
    tot_real = tot_pred = 0.0
    ndis = ntot = 0
    rt_true, rt_perm, z2_true, z2_perm = [], [], [], []
    mc_true, S_true = [], []
    for Y in Ys:
        r = frags(int(Y), xs, x2, impl)
        if r is None or r[0].size == 0:
            continue
        B, ell, bst, bmn, V = r
        th = (-bst) % 1.0
        pred = (ell / 12.0) * bracket(ell, th)
        tot_real += float((B * B).sum()); tot_pred += float(pred.sum())
        i_s = np.argmin(np.abs(bst[:, None] - vals[None, :]), axis=1)
        i_m = np.argmin(np.abs(bmn[:, None] - vals[None, :]), axis=1)
        ls = np.array([labs[i] for i in i_s]); lm = np.array([labs[i] for i in i_m])
        ndis += int((ls != lm).sum()); ntot += ls.size
        Stot = float(B.sum())
        Sc = np.array([B[ls == L].sum() for L in ulab])
        S_true.append(Sc)
        q = np.maximum((Sc ** 2).sum(), 1e-300)
        z2_true.append(Stot ** 2 / q)
        rt_true.append(np.abs(Sc).sum() / max(abs(Stot), 1e-300))
        for _ in range(nperm):
            p = rng.permutation(ls)
            Sp = np.array([B[p == L].sum() for L in ulab])
            qq = np.maximum((Sp ** 2).sum(), 1e-300)
            z2_perm.append(Stot ** 2 / qq)
            rt_perm.append(np.abs(Sp).sum() / max(abs(Stot), 1e-300))
    S_true = np.array(S_true)
    keep = [i for i in range(len(ulab)) if S_true[:, i].std() > 0]
    C = np.corrcoef(S_true[:, keep].T) if len(keep) > 1 else np.array([[1.0]])
    iu = np.triu_indices(len(keep), 1)
    var_c = S_true[:, keep].var(axis=0, ddof=1)
    off = float((S_true.sum(axis=1).var(ddof=1) - var_c.sum()) / var_c.sum())
    # identity check by fine integration, for the measured ell values
    ide = {}
    for L in (5, 10, 22, 33, 60):
        tg = (np.arange(200000) + 0.5) / 200000
        ide[L] = float(bracket(np.full(tg.size, float(L)), tg).mean())
    res = dict(Yc=float(Yc), X=float(X), nY=int(len(z2_true)), impl=impl, kmax=kmax, nperm=nperm,
               law_real=tot_real, law_pred=tot_pred, law_ratio=tot_real / tot_pred,
               label_disagree=ndis / max(ntot, 1), nfrag_tot=ntot,
               z2_true=float(np.mean(z2_true)), z2_perm=float(np.mean(z2_perm)),
               z2_true_med=float(np.median(z2_true)), z2_perm_med=float(np.median(z2_perm)),
               rt_true_med=float(np.median(rt_true)), rt_perm_med=float(np.median(rt_perm)),
               rt_true_p99=float(np.percentile(rt_true, 99)), rt_perm_p99=float(np.percentile(rt_perm, 99)),
               rt_true_max=float(np.max(rt_true)), rt_perm_max=float(np.max(rt_perm)),
               off=off, maxcorr=float(np.max(np.abs(C[iu]))) if len(keep) > 1 else 0.0,
               classes=[ulab[i] for i in keep], identity={str(k): v for k, v in ide.items()})
    json.dump(res, open(out, 'w'), indent=1)
    print(f"Y={Yc:.0e} nY={res['nY']} nfrag={ntot} | LAW real/pred={res['law_ratio']:.4f} "
          f"| labels disagree {res['label_disagree']*100:.3f} % "
          f"| Z2 true={res['z2_true']:.4f} perm={res['z2_perm']:.4f} "
          f"| ratio med true={res['rt_true_med']:.3f} perm={res['rt_perm_med']:.3f} "
          f"p99 true={res['rt_true_p99']:.1f} perm={res['rt_perm_p99']:.1f} "
          f"| off={res['off']:+.4f} maxcorr={res['maxcorr']:.3f} | identity={res['identity']}")


main()
