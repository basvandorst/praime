#!/usr/bin/env python3
"""Referee checks for Lemma R of gapH93.
(1) circumradius R(z) = |z||z-1|/(2 y^{3/2}): critical point, value, Hessian (finite differences).
(2) level-set measure Leb{z in Omega : |R - rho| <= eps}/eps on a grid.
(3) Monte Carlo of the ring lemma: Haar lattice, uniform translation, three non-collinear coset
    points in the ring rho - w <= |x| <= rho; exponent in w.
usage: ring_check.py nsamples seed
"""
import sys, json, math
import numpy as np

def R(x, y):
    return np.sqrt(x * x + y * y) * np.sqrt((x - 1) ** 2 + y * y) / (2 * y ** 1.5)

out = {}
# (1) critical point and Hessian
x0, y0 = 0.5, math.sqrt(3) / 2
h = 1e-4
Rxx = (R(x0 + h, y0) - 2 * R(x0, y0) + R(x0 - h, y0)) / h ** 2
Ryy = (R(x0, y0 + h) - 2 * R(x0, y0) + R(x0, y0 - h)) / h ** 2
Rxy = (R(x0 + h, y0 + h) - R(x0 + h, y0 - h) - R(x0 - h, y0 + h) + R(x0 - h, y0 - h)) / (4 * h * h)
gx = (R(x0 + h, y0) - R(x0 - h, y0)) / (2 * h); gy = (R(x0, y0 + h) - R(x0, y0 - h)) / (2 * h)
rho_star = math.sqrt(2 / (3 * math.sqrt(3)))
out['crit'] = dict(R_z0=float(R(x0, y0)), rho_star=rho_star, grad=[float(gx), float(gy)],
                   hess=[[float(Rxx), float(Rxy)], [float(Rxy), float(Ryy)]])
# gradient minimum over Omega away from z0 (grid)
xs = np.linspace(-2.2, 2.2, 1101); ys = np.linspace(0.25, 4.2, 989)
X, Y = np.meshgrid(xs, ys)
Om = (X * X + Y * Y <= 4 * Y) & ((X - 1) ** 2 + Y * Y <= 4 * Y) & (Y >= 0.25)
Rv = R(X, Y)
gX = np.gradient(Rv, xs, axis=1); gY = np.gradient(Rv, ys, axis=0)
G = np.sqrt(gX ** 2 + gY ** 2)
dist = np.sqrt((X - x0) ** 2 + (Y - y0) ** 2)
mask = Om & (dist > 0.05)
out['min_grad_over_dist_outside_0.05'] = float((G[mask] / dist[mask]).min())
out['min_R_on_Omega'] = float(Rv[Om].min())
out['n_local_minima_of_grad_below_1e-3_outside'] = int(((G < 1e-3) & mask).sum())
# (2) level-set measure
cell = (xs[1] - xs[0]) * (ys[1] - ys[0])
lev = {}
for rho in (0.6204, 0.65, 0.70, 0.80, 1.0):
    for eps in (0.01, 0.005, 0.0025):
        lev[f'{rho}_{eps}'] = float(((np.abs(Rv - rho) <= eps) & Om).sum() * cell / eps)
out['levelset_Leb_over_eps'] = lev

# (3) Monte Carlo ring lemma
n = int(sys.argv[1]); seed = int(sys.argv[2]); rng = np.random.default_rng(seed)
def haar_lattices(n):
    # sample z in the fundamental domain |x|<=1/2, |z|>=1 with density (3/pi) dxdy/y^2 by rejection on y in [sqrt(3)/2, Ymax]
    # P(y > Ymax) = (3/pi) * 1/Ymax (strip); take Ymax = 100: mass 0.0095 dropped: these lattices have ell_1 = 1/sqrt(y) <= 0.1
    # (no three non-collinear points in a disc of radius <= 1 when ell_1 <= 1/2, Lemma R3), so dropping them only removes zeros
    # from the numerator; the denominator keeps them.
    m = int(n * 1.6) + 1000
    x = rng.uniform(-0.5, 0.5, m)
    # y with density proportional to 1/y^2 on [sqrt(3)/2, 100]
    a, b = math.sqrt(3) / 2, 100.0
    u = rng.uniform(0, 1, m); y = 1.0 / (1 / a - u * (1 / a - 1 / b))
    keep = x * x + y * y >= 1
    x = x[keep][:n]; y = y[keep][:n]
    return x, y
x, y = haar_lattices(n)
n = len(x)
# basis u = y^{-1/2}(1,0), v = y^{-1/2}(x,y)
s = 1 / np.sqrt(y)
B = np.stack([np.stack([s, np.zeros(n)], 1), np.stack([s * x, s * y], 1)], 1)  # rows u, v
ell1 = s
# only lattices with ell1 > 1/2 can have three non-collinear points in a disc of radius <= 1
act = ell1 > 0.5
out['frac_ell1_gt_half'] = float(act.mean())
off = np.array([(i, k) for i in range(-3, 4) for k in range(-3, 4)], dtype=float)  # 49 offsets
res = {}
for rho in (0.65, 0.80):
    for w in (0.1, 0.05, 0.025, 0.0125):
        tau = rng.uniform(0, 1, (n, 2))  # lattice coordinates of the translation
        # coset points near origin: coordinates c = -tau + integer; nearest integer to -tau
        c0 = np.round(-tau)
        hits = 0
        idx = np.nonzero(act)[0]
        for ch in range(0, len(idx), 100000):
            ii = idx[ch:ch + 100000]
            C = (c0[ii][:, None, :] + tau[ii][:, None, :] + off[None, :, :])  # (m,49,2) coordinates relative: point = (c + tau) @ B
            P = np.einsum('mkj,mji->mki', C, B[ii])
            r = np.sqrt((P ** 2).sum(-1))
            inring = (r <= rho) & (r >= rho - w)
            cnt = inring.sum(1)
            cand = np.nonzero(cnt >= 3)[0]
            for q in cand:
                pts = C[q][inring[q]]
                d = pts[1:] - pts[0]
                cross = d[:, 0] * d[0, 1] - d[:, 1] * d[0, 0]
                if np.any(np.abs(cross) > 1e-9) or (len(d) > 1 and np.any(np.abs(d[1:, 0] * d[1, 1] - d[1:, 1] * d[1, 0]) > 1e-9)):
                    # non-collinear check: rank of differences = 2
                    if np.linalg.matrix_rank(d, tol=1e-9) == 2:
                        hits += 1
        res[f'rho{rho}_w{w}'] = dict(hits=int(hits), p=hits / n, err=math.sqrt(max(hits, 1)) / n)
out['ring_mc'] = res
out['n'] = n
json.dump(out, open(f'/tmp/claude-1000/s/369893850648/scratchpad/gapH104/ring_check_{seed}.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
