#!/usr/bin/env python3
"""Shapes and glue of orthogonal grids [L_v, sigma_v] for primitive v in a shell and direction cell.
Tests: (i) shape y against the Haar marginal, (ii) glue torus coordinates against uniform,
(iii) independence of shape and glue. Fractions used for exactness of the glue coordinates."""
import sys, json, math
from fractions import Fraction as Fr
import numpy as np
from math import gcd, sqrt, pi, acos, atan2

def egcd(a, b):
    if b == 0:
        return (a, 1, 0) if a >= 0 else (-a, -1, 0)
    g, x, y = egcd(b, a % b)
    return g, y, x - (a // b) * y

def kernel_basis(v):
    """Basis (b1, b2) of Z^3 cap v^perp and w with <w, v> = 1, for primitive v. Exact integers."""
    a, b, c = v
    g1, x1, y1 = egcd(a, b)            # x1 a + y1 b = g1
    # kernel of (a, b): (b/g1, -a/g1)
    k1 = (b // g1, -a // g1, 0) if g1 else (1, 0, 0)
    if g1 == 0:
        # a = b = 0, v = (0,0,+-1)
        return (1, 0, 0), (0, 1, 0), (0, 0, c)
    g, x2, y2 = egcd(g1, c)             # x2 g1 + y2 c = g = 1
    assert g == 1
    # w = x2*(x1, y1, 0) + y2*(0,0,1): <w,v> = x2 g1 + y2 c = 1
    w = (x2 * x1, x2 * y1, y2)
    # second kernel vector: c*(x1,y1,0)/1 - g1*(0,0,1) ... <(c x1, c y1, -g1), v> = c g1 - g1 c = 0
    k2 = (c * x1, c * y1, -g1)
    # (k1, k2) generate the kernel: standard (unimodular completion)
    return k1, k2, w

def dot(u, v):
    return sum(x * y for x, y in zip(u, v))

def gauss_reduce(b1, b2):
    """Lagrange-Gauss reduction on integer vectors; returns reduced basis and the unimodular transform."""
    # track coordinates: new = M @ old
    M = [[1, 0], [0, 1]]
    while True:
        n1, n2 = dot(b1, b1), dot(b2, b2)
        if n1 > n2:
            b1, b2 = b2, b1
            M[0], M[1] = M[1], M[0]
            n1, n2 = n2, n1
        mu = Fr(dot(b1, b2), n1)
        k = round(mu)
        if k == 0:
            break
        b2 = tuple(x - k * y for x, y in zip(b2, b1))
        M[1] = [M[1][0] - k * M[0][0], M[1][1] - k * M[0][1]]
    return b1, b2, M

def shape_tau(b1, b2):
    """tau = (<b1,b2> + i*covol)/|b1|^2 in the upper half plane, then moved to the standard fundamental domain."""
    n1 = dot(b1, b1)
    g = dot(b1, b2)
    n2 = dot(b2, b2)
    det2 = n1 * n2 - g * g
    x = g / n1
    y = sqrt(det2) / n1
    # reduce to fundamental domain
    for _ in range(100):
        x -= round(x)
        r2 = x * x + y * y
        if r2 < 1 - 1e-12:
            x, y = -x / r2, y / r2
        else:
            break
    return x, y

def analyse(v):
    n = dot(v, v)
    k1, k2, w = kernel_basis(v)
    assert dot(k1, v) == 0 and dot(k2, v) == 0 and dot(w, v) == 1
    b1, b2, M = gauss_reduce(k1, k2)
    # check covolume^2 = n (Gram det)
    gram = dot(b1, b1) * dot(b2, b2) - dot(b1, b2) ** 2
    assert gram == n, (v, gram, n)
    x, y = shape_tau(b1, b2)
    # glue: sigma = w - v/n ; coordinates (a, c) in basis (b1, b2): solve exactly
    # <sigma, b_i> = <w, b_i> (since <v, b_i> = 0)
    r1, r2 = Fr(dot(w, b1)), Fr(dot(w, b2))
    g11, g12, g22 = Fr(dot(b1, b1)), Fr(dot(b1, b2)), Fr(dot(b2, b2))
    det = g11 * g22 - g12 * g12
    a = (r1 * g22 - r2 * g12) / det
    c = (g11 * r2 - g12 * r1) / det
    # torus coordinates mod 1 (basis = reduced basis; the stabiliser ambiguity is a finite group, noted)
    a_m = a - math.floor(a)
    c_m = c - math.floor(c)
    assert (a * n).denominator == 1 and (c * n).denominator == 1  # n sigma in L_v
    return dict(v=list(v), n=n, x=x, y=y, a=float(a_m), c=float(c_m), m1=dot(b1,b1))

def haar_y_cdf(ys):
    """CDF of the y-marginal of the normalised Haar measure (3/pi) dx dy / y^2 on the standard fundamental domain."""
    ys = np.asarray(ys)
    out = np.zeros_like(ys)
    for i, y in enumerate(ys):
        if y <= sqrt(3) / 2:
            out[i] = 0.0
            continue
        # integrate density f(t) = (3/pi) t^-2 * width(t), width = 1 - 2 sqrt(1-t^2) for t<1, else 1
        ts = np.linspace(sqrt(3) / 2, min(y, 1.0), 2001)
        f = (3 / pi) * ts ** -2 * (1 - 2 * np.sqrt(np.clip(1 - ts ** 2, 0, None)))
        val = np.trapezoid(f, ts)
        if y > 1:
            val += (3 / pi) * (1 - 1 / y)
        out[i] = val
    return out

def ks_stat(sample, cdf_func):
    s = np.sort(sample)
    N = len(s)
    F = cdf_func(s)
    d_plus = np.max(np.arange(1, N + 1) / N - F)
    d_minus = np.max(F - np.arange(0, N) / N)
    return max(d_plus, d_minus)

def ks_pvalue(D, N):
    lam = (sqrt(N) + 0.12 + 0.11 / sqrt(N)) * D
    s = 0.0
    for k in range(1, 101):
        s += 2 * (-1) ** (k - 1) * math.exp(-2 * k * k * lam * lam)
    return max(0.0, min(1.0, s))

def main():
    shells = [(40, 44), (80, 88), (160, 176)]
    cell = dict(theta=(0.3, 0.6), phi=(0.0, 0.5))
    results = {}
    for lo, hi in shells:
        recs = []
        R = hi
        for a in range(-R, R + 1):
            for b in range(-R, R + 1):
                ab2 = a * a + b * b
                if ab2 > hi * hi:
                    continue
                for c in range(1, R + 1):  # polar angle in (0, pi/2) needs c > 0
                    n = ab2 + c * c
                    if n < lo * lo or n >= hi * hi:
                        continue
                    if gcd(gcd(abs(a), abs(b)), c) != 1:
                        continue
                    r = sqrt(n)
                    theta = acos(c / r)
                    phi = atan2(b, a) % (2 * pi)
                    if not (cell['theta'][0] <= theta < cell['theta'][1]):
                        continue
                    if not (cell['phi'][0] <= phi < cell['phi'][1]):
                        continue
                    recs.append(analyse((a, b, c)))
        N = len(recs)
        ys = np.array([r['y'] for r in recs])
        As = np.array([r['a'] for r in recs])
        Cs = np.array([r['c'] for r in recs])
        D_y = ks_stat(ys, haar_y_cdf)
        D_a = ks_stat(As, lambda s: s)
        D_c = ks_stat(Cs, lambda s: s)
        # independence: correlations and a 2x2 chi-square of (y > median) x (a > 1/2)
        corr_ya = float(np.corrcoef(ys, As)[0, 1])
        corr_yc = float(np.corrcoef(ys, Cs)[0, 1])
        corr_ac = float(np.corrcoef(As, Cs)[0, 1])
        m1s = np.array([r['m1'] for r in recs])
        sel = m1s >= 5
        corr_ya_m1ge5 = float(np.corrcoef(ys[sel], As[sel])[0, 1]) if sel.sum() > 10 else None
        frac_m1lt5 = float(np.mean(~sel))
        med = np.median(ys)
        tab = np.zeros((2, 2))
        for yy, aa in zip(ys, As):
            tab[int(yy > med), int(aa > 0.5)] += 1
        exp = tab.sum(1)[:, None] * tab.sum(0)[None, :] / N
        chi2 = float(((tab - exp) ** 2 / exp).sum())
        # also the 2-d glue: fraction in the quarter squares (uniform: 1/4 each)
        q = [float(np.mean((As < .5) & (Cs < .5))), float(np.mean((As >= .5) & (Cs < .5))),
             float(np.mean((As < .5) & (Cs >= .5))), float(np.mean((As >= .5) & (Cs >= .5)))]
        res = dict(N=N, KS_y=D_y, p_y=ks_pvalue(D_y, N), KS_a=D_a, p_a=ks_pvalue(D_a, N),
                   KS_c=D_c, p_c=ks_pvalue(D_c, N), corr_ya=corr_ya, corr_ya_m1ge5=corr_ya_m1ge5, frac_m1lt5=frac_m1lt5, corr_yc=corr_yc, corr_ac=corr_ac,
                   chi2_indep_1dof=chi2, glue_quarters=q,
                   frac_y_gt_1=float(np.mean(ys > 1)), haar_frac_y_gt_1=3 / pi * (1 - 1) + float(1 - haar_y_cdf([1.0])[0]),
                   mean_y=float(ys.mean()))
        results[f"{lo}-{hi}"] = res
        print(f"shell |v| in [{lo},{hi}): N = {N}")
        for k_, v_ in res.items():
            if k_ != 'N':
                print(f"  {k_}: {v_}")
    json.dump(results, open(sys.argv[1] if len(sys.argv) > 1 else 'grids_out.json', 'w'), indent=1)

if __name__ == '__main__':
    main()
