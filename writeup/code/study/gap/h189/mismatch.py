#!/usr/bin/env python3
# gapH189: per-x comparison of the model indicator 1[{Y/x} >= a_x] with the true strict lower-hull vertex status
# of b+(x) = (x, floor(Y/x)+1), on the top block (A/2, A], A = isqrt(Y). Classifies every mismatch.
import math, json, sys, numpy as np

def hull_vertices(a, b):
    """strict lower hull (monotone chain, cross <= 0 pops) of points (a[i], b[i]) sorted by a; returns set of a-values."""
    hull = []
    for p in zip(a.tolist(), b.tolist()):
        while len(hull) >= 2:
            o, q = hull[-2], hull[-1]
            cr = (q[0] - o[0]) * (p[1] - o[1]) - (q[1] - o[1]) * (p[0] - o[0])
            if cr <= 0: hull.pop()
            else: break
        hull.append(p)
    return set(h[0] for h in hull)

def strict_vertex_local(ys, i0):
    y0 = ys[i0]; ln = ld = rn = rd = None
    for k in range(i0 - 1, -1, -1):
        n, d = y0 - ys[k], i0 - k
        if ln is None or n * ld > ln * d: ln, ld = n, d
    for k in range(i0 + 1, len(ys)):
        n, d = ys[k] - y0, k - i0
        if rn is None or n * rd < rn * d: rn, rd = n, d
    if ln is None or rn is None: return None
    return ln * rd < rn * ld

def model_a(Y, xs, Wmode):
    """a_x = 1 - min_{1<=k<=W}(k^2 gamma + ||k beta'||); returns a, kmin, W"""
    xs = xs.astype(np.int64)
    gam = Y / xs.astype(np.float64) ** 3
    bp = np.array([(Y % (int(x) * int(x))) / (int(x) * int(x)) for x in xs])  # exact fraction -> float
    if Wmode == 'D':
        W = (1.145 * gam ** (-1 / 3)).astype(int) + 2
    else:
        R = 2 * xs.astype(np.float64) ** 1.5 / math.sqrt(Y); W = (1.5 * R).astype(int) + 3
    Wmax = int(W.max())
    best = np.full(len(xs), np.inf); kmin = np.zeros(len(xs), dtype=int)
    for k in range(1, Wmax + 1):
        v = k * k * gam + np.abs(k * bp - np.round(k * bp))
        ok = (k <= W) & (v < best)
        best = np.where(ok, v, best); kmin = np.where(ok, k, kmin)
    return 1 - best, kmin, W

def run(Y):
    A = math.isqrt(Y); z = int(Y ** 0.36)
    RA = 2 * A ** 1.5 / math.sqrt(Y)  # locality radius at the band end
    ext = A + int(3 * RA) + 5
    xs_band = np.arange(z + 1, A + 1, dtype=np.int64)
    xs_ext = np.arange(z + 1, ext + 1, dtype=np.int64)
    Vb = hull_vertices(xs_band, Y // xs_band + 1)
    Ve = hull_vertices(xs_ext, Y // xs_ext + 1)
    xlo, xhi = A // 2, A
    blk = np.arange(xlo + 1, xhi + 1, dtype=np.int64)
    alpha = np.array([(Y % int(x)) / int(x) for x in blk])
    aD, kD, WD = model_a(Y, blk, 'D')
    aH, kH, WH = model_a(Y, blk, 'H')
    mD = alpha >= aD; mH = alpha >= aH
    tb = np.array([int(x) in Vb for x in blk]); te = np.array([int(x) in Ve for x in blk])
    out = dict(Y=Y, A=A, z=z, RA=RA, ext=ext, block=(xlo, xhi), n=len(blk),
               V_true_band=int(tb.sum()), V_true_ext=int(te.sum()), V_model_D=int(mD.sum()), V_model_H=int(mH.sum()),
               W_D_range=(int(WD.min()), int(WD.max())), W_H_range=(int(WH.min()), int(WH.max())),
               kmin_differs_D_vs_H=int((kD != kH).sum()), model_D_vs_H_differs=int((mD != mH).sum()))
    # mismatches model(H) vs true ext, classified
    divs = (Y % blk == 0)
    dist_A = A - blk
    rows = []
    for i in np.where(mH != te)[0]:
        x = int(blk[i]); rows.append(dict(x=x, dist_to_A=int(dist_A[i]), divisor=bool(divs[i]), model=int(mH[i]),
                                          true_ext=int(te[i]), true_band=int(tb[i]), alpha=float(alpha[i]), a=float(aH[i]),
                                          k=int(kH[i]), gamma=float(Y / x ** 3)))
    # local exact (h133 style) for the mismatches: strict vertex within +-W with exact heights, using points beyond A
    for r in rows:
        x = r['x']; R = 2 * x ** 1.5 / math.sqrt(Y); W = int(1.5 * R) + 3
        ks = range(-W, W + 1); exact = [Y // (x + k) + 1 for k in ks]
        r['local_exact'] = int(bool(strict_vertex_local(exact, W)))
        bp = (Y % (x * x)) / (x * x); g = Y / x ** 3; al = r['alpha']
        approx = [math.floor(al - k * bp + k * k * g) for k in ks]
        r['local_taylor2'] = int(bool(strict_vertex_local(approx, W)))
    cls = {}
    for r in rows:
        if r['divisor']: c = 'divisor'
        elif r['dist_to_A'] <= RA: c = 'within_R(A)_of_band_end'
        elif r['local_exact'] != r['true_ext']: c = 'local_vs_global(ext)'
        elif r['local_taylor2'] != r['local_exact']: c = 'taylor2_error'
        elif r['model'] != r['local_taylor2']: c = 'interval_model_vs_taylor2_hull'
        else: c = 'other'
        r['class'] = c; cls[c] = cls.get(c, 0) + 1
    out['mismatch_model_vs_true_ext'] = len(rows); out['classes'] = cls
    out['mismatch_model_vs_true_band'] = int((mH != tb).sum())
    out['band_vs_ext_differ'] = int((tb != te).sum())
    out['band_vs_ext_differ_within_RA'] = int(((tb != te) & (dist_A <= RA)).sum())
    out['divisors_in_block'] = int(divs.sum()); out['divisor_true_ext_vertex'] = int(te[divs].sum()); out['divisor_model'] = int(mH[divs].sum())
    out['rows'] = rows[:400]
    return out

if __name__ == '__main__':
    Ys = [int(float(a)) for a in sys.argv[1:]] or [10 ** 9, 10 ** 9 + 7, 2 * 10 ** 9]
    res = []
    for Y in Ys:
        o = run(Y); res.append(o)
        print({k: v for k, v in o.items() if k != 'rows'}, flush=True)
    json.dump(res, open('mismatch.json', 'w'), indent=1)
