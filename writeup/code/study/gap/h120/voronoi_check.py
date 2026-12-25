# gapH120 (loop 800): Voronoi identification of the smooth truncated series with the smoothed divisor remainder.
# Delta_phi(Y) := sum_m d(m) phi_L(m - Y) - int phi_L(u - Y) (ln u + 2 gamma) du,  phi_L(u) = L^{-1} exp(-pi u^2/L^2),
# predicted (Voronoi + Bessel asymptotics + stationary expansion of 2 sqrt(m u) about u = Y):
#   Delta_phi(Y) = -sqrt2 Y^{-1/4} sum_n d(n) n^{-1/4} exp(-pi n / N) sin(4 pi sqrt(nY) - pi/4) + O(Y^{-1/4}) , N = Y / L^2.
# (phi_L has integral 1, Fourier transform exp(-pi L^2 xi^2); the frequency of the n-th Voronoi term at u = Y is
#  xi = sqrt(n/Y), so the weight is exp(-pi L^2 n / Y) = exp(-pi n/N).)
import sys, math, json, numpy as np
EG = 0.5772156649015329
def dcount(lo, hi):
    """d(m) for lo <= m <= hi (segmented divisor counting by trial over all divisors <= sqrt(hi) and their cofactors)"""
    m = np.arange(lo, hi + 1, dtype=np.int64); d = np.zeros(len(m), dtype=np.int64)
    r = math.isqrt(hi)
    for a in range(1, r + 1):
        first = ((lo + a - 1) // a) * a
        idx = np.arange(first - lo, hi - lo + 1, a)
        if len(idx) == 0: continue
        cof = m[idx] // a
        d[idx] += np.where(cof > a, 2, np.where(cof == a, 1, 0))
    return d
def dsmall(N):
    d = np.zeros(N + 1, dtype=np.int64)
    for a in range(1, N + 1): d[a::a] += 1
    return d[1:]
out = {}
for Y0 in [10 ** 6, 10 ** 7]:
    rng = np.random.default_rng(7)
    L = Y0 ** (1 / 3); N = Y0 / L ** 2
    Ys = Y0 + rng.integers(0, int(10 * math.sqrt(Y0)), 10)
    Nmax = int(12 * N)
    dn = dsmall(Nmax); n = np.arange(1, Nmax + 1, dtype=float)
    rows = []
    for Y in Ys:
        Y = int(Y)
        lo, hi = Y - int(8 * L), Y + int(8 * L)
        d = dcount(lo, hi); m = np.arange(lo, hi + 1, dtype=float)
        phi = np.exp(-math.pi * (m - Y) ** 2 / L ** 2) / L
        left = float((d * phi).sum())
        # main term: integral of (ln u + 2 gamma) phi_L(u - Y) du, by quadrature on a fine grid
        u = Y + L * np.linspace(-8, 8, 200001); w = np.exp(-math.pi * (u - Y) ** 2 / L ** 2) / L
        main = float(np.trapezoid((np.log(u) + 2 * EG) * w, u))
        Dphi = left - main
        pred = -math.sqrt(2) * Y ** (-0.25) * float((dn * n ** (-0.25) * np.exp(-math.pi * n / N) * np.sin(4 * math.pi * np.sqrt(n * Y) - math.pi / 4)).sum())
        # the plain divisor remainder at Y for comparison (Delta(Y) = D(Y) - Y ln Y - (2 gamma - 1) Y)
        rows.append(dict(Y=Y, Delta_phi=Dphi, pred=pred, ratio=Dphi / pred if abs(pred) > 1e-9 else None))
        print(Y0, Y, round(Dphi, 4), round(pred, 4), round(Dphi / pred, 4))
    rat = np.array([r['ratio'] for r in rows])
    out[str(Y0)] = dict(L=L, N=N, rows=rows, ratio_mean=float(rat.mean()), ratio_max_dev=float(np.abs(rat - 1).max()),
                        rms_Delta_phi=float(np.sqrt(np.mean([r['Delta_phi'] ** 2 for r in rows]))), Y0_quarter=Y0 ** 0.25)
    print(json.dumps({k: v for k, v in out[str(Y0)].items() if k != 'rows'}))
json.dump(out, open('voronoi_check.json', 'w'), indent=1)
