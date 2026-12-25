"""Second check (plain integers / floats): (1) theta0 identity theta0 = {m0 p'^-1/q - G/(2n)} against the point positions;
(2) exact width formula W = sqrt(m^2 - 4nY)/(p' q) vs the model W = 2 sqrt(2 (m - G)/lambda);
(3) Y-average mechanism: for a fixed direction, ({G(Y)}, floor(G) mod 2n) over random Y in [X, 2X] is uniform and independent."""
import json, random
from math import isqrt, sqrt, gcd
import numpy as np
from phases import points_on_line

random.seed(3)
Y = 1000000007; A = isqrt(Y); z = int(round(Y ** 0.41))
bad1 = 0; tot1 = 0; werr = []
for _ in range(3000):
    q = random.randint(1, 40); pp = random.randint(q, 1200)
    if gcd(q, pp) != 1: continue
    n = q * pp; xs = sqrt(Y * q / pp)
    if not (z < xs <= A): continue
    m0 = isqrt(4 * n * Y) + 1; G = 2 * sqrt(n * Y)
    inv = pow(pp, -1, q) if q > 1 else 0
    m = m0
    while True:
        pts = points_on_line(Y, q, pp, m)
        if pts: break
        m += 1
    th_pts = ((pts[0] - xs) / q) % 1.0
    th_formula = ((m * inv) / q - G / (2 * n)) % 1.0
    d = abs(th_pts - th_formula); d = min(d, 1 - d)
    tot1 += 1; bad1 += d > 1e-6
    # width check on the first non-empty line
    lam = 2 * n ** 1.5 / sqrt(Y)
    W_exact = sqrt(m * m - 4 * n * Y) / (pp * q)
    W_model = 2 * sqrt(2 * (m - G) / lam)
    werr.append(abs(W_exact / W_model - 1))
# (3) fixed direction, Y random in [X, 2X]
X = 10 ** 9; q, pp = 7, 50; n = q * pp
Ys = np.array([random.randint(X, 2 * X) for _ in range(200000)], dtype=np.int64)
G = 2 * np.sqrt(n * Ys.astype(float))
fr = G - np.floor(G); res = (np.floor(G).astype(np.int64) % (2 * n)) / (2 * n)
def ks(x):
    x = np.sort(x); N = len(x); return float(max(np.max(x - np.arange(N) / N), np.max(np.arange(1, N + 1) / N - x)))
print(json.dumps(dict(theta0_identity_tested=tot1, theta0_identity_failures=bad1,
                      width_rel_err_max=round(max(werr), 6), width_rel_err_mean=round(float(np.mean(werr)), 7),
                      ks_fracG=round(ks(fr), 4), ks_floorG_mod_2n=round(ks(res), 4), corr=round(float(np.corrcoef(fr, res)[0, 1]), 4),
                      G_range=[round(float(G.min()), 1), round(float(G.max()), 1)], two_n=2 * n,
                      dG_dY=[round(float(np.sqrt(n / X)), 6), round(float(np.sqrt(n / (2 * X))), 6)])))
