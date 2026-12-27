"""h232: where the 1/ell sign bias lives.  Decisive test: freeze a_x at the fragment's first column
(the model of 258) and compare p(+) with the true B; also drop the first / last column; also the
mean of psi at the endpoints versus the interior, and the skewness of B."""
import sys, math, json
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core


def one(Y, xs, x2):
    a, k, g, alpha, _, _ = core.minim(Y, xs, x2)
    t = alpha - a
    psi = (t - np.floor(t)) - 0.5
    nar = k > 0.44 * g ** (-1 / 6)
    xn = xs[nar]; pn = psi[nar]; kn = k[nar]; x2n = x2[nar]
    an = a[nar]; alphan = alpha[nar]
    rn = Y % x2n
    jn = np.rint(kn * rn / x2n.astype(np.float64)).astype(np.int64) % kn
    nn = Y // x2n
    gap = np.diff(xn) != 1
    sr = np.flatnonzero(np.concatenate(([True], gap)))
    sp = np.flatnonzero(np.concatenate(([True], gap | (np.diff(kn) != 0)
                                        | (np.diff(nn) != 0) | (np.diff(jn) != 0))))
    ends = np.append(sr[1:], xn.size)
    ridx = np.searchsorted(sr, sp, side='right') - 1
    f = np.bincount(ridx, minlength=sr.size) == 1
    # frozen-a sawtooth: a held at the run's first column
    afz = np.repeat(an[sr], ends - sr)
    tf = alphan - afz
    pf = (tf - np.floor(tf)) - 0.5
    B = np.add.reduceat(pn, sr); Bf = np.add.reduceat(pf, sr)
    ell = (ends - sr).astype(np.int64)
    first = pn[sr]; last = pn[ends - 1]
    inner = B - first - last
    return (B[f], Bf[f], ell[f], first[f], last[f], inner[f])


def main():
    Yc, nY, seed = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3])
    X = int(math.isqrt(Yc) // 2)
    xs, x2 = core.block(X)
    rng = np.random.default_rng(seed)
    acc = [[] for _ in range(6)]
    for Y in np.unique(rng.integers(Yc, Yc + int(0.2 * Yc), size=nY)):
        r = one(int(Y), xs, x2)
        for i in range(6):
            acc[i].append(r[i])
    B, Bfz, ell, first, last, inner = [np.concatenate(v) for v in acc]
    n = B.size; lbar = ell.mean()
    def rep(name, v, m=None):
        v = v if m is None else v[m]
        p = float((v > 0).mean()); se = math.sqrt(p * (1 - p) / v.size)
        print(f"  {name:22s} p(+)={p:.5f} +- {se:.5f}  (p-1/2)*ell = {(p-0.5)*lbar:+.4f} "
              f"+- {se*lbar:.4f}   mean={v.mean():+.5f}  skew={float(((v-v.mean())**3).mean()/v.std()**3):+.3f}")
    print(f"Y={Yc:.1e} nfrag={n} ell={lbar:.3f}")
    rep('TRUE B', B)
    rep('FROZEN-a B', Bfz)
    rep('B - first column', B - first)
    rep('B - last column', B - last)
    rep('interior only', inner)
    print(f"  endpoint means: psi_first={first.mean():+.5f} +- {first.std()/math.sqrt(n):.5f}   "
          f"psi_last={last.mean():+.5f} +- {last.std()/math.sqrt(n):.5f}   "
          f"interior/col={inner.sum()/max((ell-2).sum(),1):+.6f}")
    for lo, hi in ((2, 6), (6, 12), (12, 24), (24, 10 ** 9)):
        m = (ell >= lo) & (ell < hi)
        if m.sum() > 200:
            p = float((B[m] > 0).mean()); se = math.sqrt(p * (1 - p) / m.sum())
            print(f"  ell in [{lo},{hi}): n={m.sum():6d} ellbar={ell[m].mean():6.2f} "
                  f"p(+)={p:.5f}+-{se:.5f}  (p-1/2)*ell={(p-0.5)*ell[m].mean():+.4f}+-{se*ell[m].mean():.4f}")
    json.dump({'Yc': float(Yc), 'n': n, 'ell': float(lbar),
               'p_true': float((B > 0).mean()), 'p_frozen': float((Bfz > 0).mean()),
               'psi_first': float(first.mean()), 'psi_last': float(last.mean())},
              open(f'b{int(math.log10(Yc))}.json', 'w'))


main()
