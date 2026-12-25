"""Vertex-residual statistics from verts_<x0>.npz: interior vertices only (band endpoints dropped).
Usage: stats2.py x0 [h_list]"""
import sys, json
from math import log, gcd
import numpy as np, gmpy2

def acf(xs, lags):
    xs = xs - xs.mean(); v = (xs * xs).mean()
    return [round(float((xs[:-l] * xs[l:]).mean() / v), 4) if v > 0 else 0.0 for l in lags]

def ks_tri(s, c):
    """KS distance of sample s against the triangular law with density (2/c)(1 - r/c) on [0, c]"""
    s = np.sort(s); n = len(s); F = (2 * s / c) * (1 - s / (2 * c)); F = np.clip(F, 0, 1)
    return float(max(np.max(F - np.arange(n) / n), np.max(np.arange(1, n + 1) / n - F)))

def ks_uni(s, c):
    s = np.sort(s) / c; n = len(s); s = np.clip(s, 0, 1)
    return float(max(np.max(s - np.arange(n) / n), np.max(np.arange(1, n + 1) / n - s)))

def main(x0, hs):
    d = np.load(f"verts_{x0}.npz"); a, b, r, dx, dy, g = (d[k] for k in ("a", "b", "r", "dx", "dy", "g"))
    p = int(gmpy2.next_prime(x0)); p13 = p ** (1 / 3)
    A = int(a[-1]); z = int(a[0]) - 1
    ai, ri = a[1:-1], r[1:-1]                      # interior vertices
    rn = ri / p13
    mean = float(rn.mean()); c3 = 3 * mean
    out = dict(x0=x0, interior_vertices=len(ri), mean_rn=round(mean, 4), median_rn=round(float(np.median(rn)), 4),
               q90=round(float(np.quantile(rn, 0.9)), 4), q99=round(float(np.quantile(rn, 0.99)), 4), max_rn=round(float(rn.max()), 4),
               c_tri=round(c3, 4), ks_tri=round(ks_tri(rn, c3), 4), ks_uni_cmax=round(ks_uni(rn, float(rn.max())), 4),
               ks_uni_c2mean=round(ks_uni(rn, 2 * mean), 4))
    # flatness in a: 5 bins in ln a, mean rn per bin
    la = np.log(ai / z) / log(A / z); bins = np.minimum((la * 5).astype(int), 4)
    mb = [float(rn[bins == i].mean()) for i in range(5)]
    out["mean_rn_by_bin"] = [round(v, 3) for v in mb]; out["flat_ratio_bins0to3"] = round(max(mb[:4]) / min(mb[:4]), 3)
    # density near 0: fraction r <= t p^(1/3) for small t, against triangular 2t/c (1 - t/2c)
    for h in hs:
        t = h / p13; frac = float((ri <= h).mean()); pred = (2 * t / c3) * (1 - t / (2 * c3))
        ind = (ri <= h).astype(float)
        out[f"h{h}"] = dict(n=int((ri <= h).sum()), frac=round(frac, 5), pred_tri=round(pred, 5), ratio=round(frac / pred, 3),
                           acf_ind=acf(ind, [1, 2, 3, 5, 10, 20, 50]))
        # block indicator (blocks of L = p^(1/6) and 5 p^(1/6) in a): does block k contain a shell row (vertex with r <= h)?
        for mult in (1, 5):
            L = int(round(mult * p ** (1 / 6))); nb = (A - z) // L
            blk = np.zeros(nb); kk = (ai[ri <= h] - z - 1) // L; blk[kk[kk < nb]] = 1
            out[f"h{h}"][f"blk_L{mult}"] = dict(L=L, nblocks=nb, mean=round(float(blk.mean()), 4), acf=acf(blk, [1, 2, 3, 5, 10, 20]))
    # autocorrelation of the residual sequence itself and of its sign of increments
    out["acf_rn"] = acf(rn.astype(float), [1, 2, 3, 5, 10, 20, 50])
    # exact recursion check: r_{v+1} = r_v + g (b dx' - a dy') - g^2 dx' dy' with primitive (dx', dy')
    dxp, dyp = dx // g, dy // g
    pred_next = r[:-1] + g * (b[:-1] * dxp - a[:-1] * dyp) - g * g * dxp * dyp
    out["recursion_exact"] = bool(np.array_equal(pred_next, r[1:]))
    # the two terms of the recursion: cross term C = b dx' - a dy' (signed) and curvature term g^2 dx' dy'
    C = b[:-1] * dxp - a[:-1] * dyp
    out["cross_term"] = dict(mean=round(float(C.mean()), 2), frac_positive=round(float((C > 0).mean()), 4), min=int(C.min()), max=int(C.max()))
    out["curv_term_over_p13"] = dict(mean=round(float((g * g * dxp * dyp).mean() / p13), 4))
    # Klein-sail test: edge direction is a best approximation of p/a_left^2?
    return out

if __name__ == "__main__":
    x0 = int(float(sys.argv[1])); hs = [int(s) for s in sys.argv[2].split(",")] if len(sys.argv) > 2 else [20, 200]
    print(json.dumps(main(x0, hs)))
