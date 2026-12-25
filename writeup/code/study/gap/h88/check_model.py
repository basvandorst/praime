# gapH88 referee: (1) Lemma B1 bound test in the lattice-line model; (2) independent brute-force Ebar(lam) vs h84 ebar.py.
import sys, numpy as np
from math import sqrt, floor, ceil
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h84')
from ebar import ebar, pedge

rng = np.random.default_rng(88)

def nfirst(lam, phi, th0, s, jmax=400):
    # line j: width W_j = 2 sqrt(2(j+phi)/lam), points at th0 + j s + k; count = #integers k with |th0 + j s + k| < W_j/2
    for j in range(jmax):
        W = 2 * sqrt(2 * (j + phi) / lam)
        th = th0 + j * s
        lo, hi = -W / 2 - th, W / 2 - th
        n = floor(hi - 1e-15) - ceil(lo + 1e-15) + 1 if hi > lo else 0
        if n > 0:
            return n, j, W
    return 0, jmax, 0.0

# (1) Lemma B1: (N-1)^+ <= 2 + 4 lam^(-1/2); also j* <= lam/2 + 1 and the sharper j* <= lam/8 + 1
M = 100000
lams = np.exp(rng.uniform(np.log(1e-3), np.log(100), M))
viol = 0; viol_j = 0; viol_j8 = 0; worst = 0.0
for lam in lams:
    phi, th0, s = rng.random(), rng.random(), rng.random()
    n, j, W = nfirst(lam, phi, th0, s)
    b = 2 + 4 / sqrt(lam)
    if n - 1 > b: viol += 1
    if j > lam / 2 + 1: viol_j += 1
    if j > lam / 8 + 1 + 1e-12: viol_j8 += 1
    worst = max(worst, (n - 1) / b)
print('Lemma B1: samples', M, 'violations', viol, 'max (N-1)/(2+4 lam^-1/2) =', round(worst, 4), '; j* > lam/2+1:', viol_j, '; j* > lam/8+1:', viol_j8)

# (2) brute-force Ebar by quadrature over (phi, th0, s): midpoint grids
def ebar_bf(lam, n=60):
    g = (np.arange(n) + 0.5) / n
    tot = 0.0
    for phi in g:
        for th0 in g:
            for s in g:
                nn, j, W = nfirst(lam, phi, th0, s)
                tot += max(nn - 1, 0)
    return tot / n**3
for lam in [0.5, 2.0, 5.0, 12.0]:
    bf = ebar_bf(lam, 48)
    print('lam', lam, 'Ebar brute force', round(bf, 4), ' ebar.py', round(float(ebar(lam)), 4), ' pedge', round(float(pedge(lam)), 4))
