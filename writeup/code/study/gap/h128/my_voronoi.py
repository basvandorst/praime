# gapH128 referee: independent implementation of Lemma V (smoothed Voronoi identity), Gaussian phi, L = Y^(1/3).
# LHS: Delta_phi(Y) = sum_m d(m) phi_L(m-Y) - int phi_L(u-Y)(ln u + 2 gamma) du, with d(m) from sympy (independent of h120's sieve).
# RHS: -sqrt2 Y^(-1/4) sum_n d(n) n^(-1/4) exp(-pi n/N) sin(4 pi sqrt(nY) - pi/4), N = Y/L^2.
# Main term by scipy quad (not trapezoid).
import math, json, sys, numpy as np
from sympy import divisor_count
from scipy.integrate import quad
EG = 0.5772156649015329
out = {}
for Y0 in [10**6, 10**7]:
    rng = np.random.default_rng(2026)
    L = Y0 ** (1/3); N = Y0 / L**2
    Ys = [int(Y0 + v) for v in rng.integers(0, int(10*math.sqrt(Y0)), 8)]
    nmax = int(14 * N)
    dn = np.array([int(divisor_count(n)) for n in range(1, nmax+1)], float); n = np.arange(1, nmax+1, dtype=float)
    rows = []
    for Y in Ys:
        lo, hi = Y - int(9*L), Y + int(9*L)
        lhs = 0.0
        for m in range(lo, hi+1):
            lhs += int(divisor_count(m)) * math.exp(-math.pi*(m-Y)**2/L**2)/L
        main, err = quad(lambda u: (math.log(u) + 2*EG)*math.exp(-math.pi*(u-Y)**2/L**2)/L, Y-9*L, Y+9*L, limit=400)
        Dphi = lhs - main
        rhs = -math.sqrt(2)*Y**(-0.25)*float((dn*n**(-0.25)*np.exp(-math.pi*n/N)*np.sin(4*math.pi*np.sqrt(n*Y)-math.pi/4)).sum())
        # truncation sensitivity: half the n-range
        rhs_half = -math.sqrt(2)*Y**(-0.25)*float((dn*n**(-0.25)*np.exp(-math.pi*n/N)*np.sin(4*math.pi*np.sqrt(n*Y)-math.pi/4))[:nmax//2].sum())
        rows.append(dict(Y=Y, Dphi=Dphi, rhs=rhs, diff=Dphi-rhs, rhs_trunc_change=rhs-rhs_half, quad_err=err))
        print(Y, round(Dphi,5), round(rhs,5), "diff", round(Dphi-rhs,5), flush=True)
    d = np.array([r['diff'] for r in rows]); v = np.array([r['Dphi'] for r in rows])
    out[str(Y0)] = dict(L=L, N=N, rows=rows, max_abs_diff=float(np.abs(d).max()), rms_Dphi=float(np.sqrt((v**2).mean())),
                        pred_err_scale=float(Y0**(-0.5)*L**(-0.5)), stated_err_scale=float(Y0**(-0.25-1/6)))
    print(json.dumps({k: w for k, w in out[str(Y0)].items() if k != 'rows'}), flush=True)
json.dump(out, open('my_voronoi.json', 'w'), indent=1)
