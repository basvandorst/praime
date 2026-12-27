"""h232: the source of the 1/ell sign bias.  Model M(g): B = sum_{h<ell} psi(c + h*theta + g*h^2),
c uniform.  theta = -{Y/x0^2}, g = gamma_x0 = Y/x0^3 are the exact Taylor coefficients of Y/x at the
fragment's first column -- no fitting.  Proved: h -> ell-1-h maps (c,theta,g) -> (c*, theta+2g(ell-1),
-g) and negates B, so M(0) has p(+) = 1/2 identically and the bias is odd in g."""
import sys, math, json
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h224')
from mine import minim_mine


def frags(Y, xs, x2, minim):
    out = minim(Y, xs, x2)
    a, k = out[0], out[1]
    xf = xs.astype(np.float64)
    g = Y / xf ** 3
    alpha = (Y % xs) / xf
    t = alpha - a
    psi = (t - np.floor(t)) - 0.5
    nar = k > 0.44 * g ** (-1 / 6)
    xn = xs[nar]; pn = psi[nar]; kn = k[nar]; x2n = x2[nar]
    rn = Y % x2n
    jn = np.rint(kn * rn / x2n.astype(np.float64)).astype(np.int64) % kn
    nn = Y // x2n
    gap = np.diff(xn) != 1
    sr = np.flatnonzero(np.concatenate(([True], gap)))
    sp = np.flatnonzero(np.concatenate(([True], gap | (np.diff(kn) != 0)
                                        | (np.diff(nn) != 0) | (np.diff(jn) != 0))))
    B = np.add.reduceat(pn, sr)
    ends = np.append(sr[1:], xn.size)
    ell = (ends - sr).astype(np.int64)
    x0 = xn[sr]
    ridx = np.searchsorted(sr, sp, side='right') - 1
    f = np.bincount(ridx, minlength=sr.size) == 1
    x0f = x0[f].astype(np.float64)
    theta = -((Y % (x0[f] * x0[f])) / (x0f * x0f))     # = -{Y/x0^2} mod 1
    gam = Y / x0f ** 3
    return B[f], ell[f], theta, gam


def model_bias(ell, theta, gam, ndraw, rng):
    """p(+) for B = sum psi(c + h theta + gam h^2), c uniform; returns (p, n)."""
    pos = 0; tot = 0
    for L in np.unique(ell):
        m = ell == L
        th = theta[m][:, None]; gg = gam[m][:, None]
        h = np.arange(L)[None, :]
        for _ in range(ndraw):
            c = rng.random((th.shape[0], 1))
            u = c + h * th + gg * h * h
            B = ((u - np.floor(u)) - 0.5).sum(axis=1)
            pos += int((B > 0).sum()); tot += B.size
    return pos / tot, tot


def main():
    Yc, nY, seed, ndraw = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    X = int(math.isqrt(Yc) // 2)
    xs, x2 = core.block(X)
    rng = np.random.default_rng(seed)
    Ys = np.unique(rng.integers(Yc, Yc + int(0.2 * Yc), size=nY))
    B = []; L = []; TH = []; G = []
    for Y in Ys:
        b, l, th, gg = frags(int(Y), xs, x2, core.minim)
        B.append(b); L.append(l); TH.append(th); G.append(gg)
    B = np.concatenate(B); L = np.concatenate(L); TH = np.concatenate(TH); G = np.concatenate(G)
    n = B.size
    p = float((B > 0).mean()); se = math.sqrt(p * (1 - p) / n)
    lbar = float(L.mean()); gl2 = float((G * L ** 2).mean())
    print(f"Y={Yc:.1e} nfrag={n} ell={lbar:.3f} <gamma ell^2>={gl2:.5f}")
    print(f"  DATA     p(+)={p:.5f} +- {se:.5f}   (p-1/2)*ell = {(p-0.5)*lbar:+.4f} "
          f"+- {se*lbar:.4f}   kappa=(p-1/2)*ell/<gl2> = {(p-0.5)*lbar/gl2:+.2f}")
    res = {'Yc': float(Yc), 'n': n, 'ell': lbar, 'gl2': gl2, 'p': p, 'se': se}
    for tag, gg in (('M(0)   ', np.zeros_like(G)), ('M(+g)  ', G), ('M(-g)  ', -G)):
        pm, tot = model_bias(L, TH, gg, ndraw, np.random.default_rng(seed + 1))
        sem = math.sqrt(pm * (1 - pm) / tot)
        print(f"  {tag} p(+)={pm:.5f} +- {sem:.5f}   (p-1/2)*ell = {(pm-0.5)*lbar:+.4f} "
              f"+- {sem*lbar:.4f}   [n={tot}]")
        res[tag.strip()] = [pm, sem, tot]
    json.dump(res, open(f'sl{int(math.log10(Yc))}.json', 'w'))
    # cross-check the minimiser on one Y
    b2, l2, t2, g2 = frags(int(Ys[0]), xs, x2, lambda Y, a, b: minim_mine(Y, a, b))
    print(f"  xcheck h224 minimiser at Y={Ys[0]}: nfrag {b2.size} vs {frags(int(Ys[0]),xs,x2,core.minim)[0].size}, "
          f"max|dB|={np.abs(b2-frags(int(Ys[0]),xs,x2,core.minim)[0]).max() if b2.size==frags(int(Ys[0]),xs,x2,core.minim)[0].size else 'N/A':}")


main()
