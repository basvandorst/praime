#!/usr/bin/env python3
"""Round 214, independent check (no grid code of r206.py, no r214.py functions).
 1. c_j, d_j: the polynomials M_k, m_k against direct sums to N = 10^6.
 2. L by mpmath (mp.dirichlet) on a window [300, 420], step 0.04: the seven second moments, directly,
    against the formulas averaged over the window; own extrema and first-order counts on the window.
 3. The Gaussian integrals of the Palm-k model by Monte Carlo.
 4. Off-line zeros of r214_lam.json (eps = +-0.1044, below 300, and K2) re-solved by mp.findroot.
Usage: r214_check.py [grid dir]   (with the grid dir, part 2 is also compared with the grid).
Writes writeup/data/study/r214_check.json."""
import sys, os, json, math, time
import numpy as np
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, '..', '..', 'data', 'study')
out = {}; t0 = time.time()
mp.mp.dps = 20
CHI = [0, 1, 1j, -1j, -1]
kappa = (mp.sqrt(10 - 2*mp.sqrt(5)) - 2)/(mp.sqrt(5) - 1); alpha = mp.atan(kappa); omega = mp.expj(alpha)
al = float(alpha)

# 1 ---------------------------------------------------------------
n = np.arange(1, 10**6 + 1, dtype=float); l = math.log(10**6); ln = np.log(n)
cop = (n % 5 != 0); leg = np.array([0, 1, -1, -1, 1.0])[(n % 5).astype(int)]
TH = json.load(open(os.path.join(DATA, 'r214_theory.json'))); c = TH['c_laurent']; d = TH['d_taylor']
worst = 0
for k in range(5):
    direct_M = 2*np.sum(((l - ln)**k/n)[cop]); direct_m = np.sum(leg*(l - ln)**k/n)
    poly_M = 2*math.factorial(k)*sum(c[j + 1]*l**(k - j)/math.factorial(k - j) for j in range(-1, k + 1))
    poly_m = math.factorial(k)*sum(d[j]*l**(k - j)/math.factorial(k - j) for j in range(0, k + 1))
    worst = max(worst, abs(direct_M/poly_M - 1), abs(direct_m/poly_m - 1))
    print('k = %d  M_k direct %.6f poly %.6f | m_k direct %.6f poly %.6f' % (k, direct_M, poly_M, direct_m, poly_m))
out['constants_worst_rel'] = float(worst)
L5 = 2*math.log((1 + math.sqrt(5))/2)/math.sqrt(5)
out['K1'] = 2*math.cos(2*al)*L5; print('K1', out['K1'], 'd_0', d[0], 'closed form', L5)

# 2 ---------------------------------------------------------------
def Z1(t):
    s = mp.mpf(1)/2 + 1j*mp.mpf(t)
    th = mp.mpf(t)/2*mp.log(5/mp.pi) + mp.im(mp.loggamma(mp.mpf(3)/4 + 1j*mp.mpf(t)/2))
    w = mp.expj(th)*mp.dirichlet(s, CHI)/omega
    return float(w.real), float(w.imag)
A, B, hh = 300.0, 420.0, 0.04
tt = A + hh*np.arange(int(round((B - A)/hh)) + 1)
mp.mp.dps = 15
v1 = np.array([Z1(x) for x in tt]); v2 = np.array([Z1(-x) for x in tt])
out['max_imag'] = float(max(np.abs(v1[:, 1]).max(), np.abs(v2[:, 1]).max()))
z1, z2 = v1[:, 0], v2[:, 0]
print('mpmath window done, %d points, max |Im| %.1e (%.0fs)' % (len(tt), out['max_imag'], time.time() - t0), flush=True)
def d4(z):
    r = np.zeros_like(z); r[2:-2] = (8*(z[3:-1] - z[1:-3]) - (z[4:] - z[:-4]))/(12*hh); return r
a1, b1 = d4(z1), d4(z2); a2 = d4(a1)
sl = slice(6, -6)
meas = {'Z1^2': np.mean(z1[sl]**2), "Z1'^2": np.mean(a1[sl]**2), "Z1''^2": np.mean(a2[sl]**2), 'Z1 Z2': np.mean((z1*z2)[sl]),
        "Z1' Z2": np.mean((a1*z2)[sl]), "Z1'' Z2": np.mean((a2*z2)[sl]), "Z1' Z2'": np.mean((a1*b1)[sl])}
from scipy.special import digamma
lw = 0.5*math.log(5/math.pi) + 0.5*np.real(digamma(0.75 + 0.5j*tt[sl]))
def Mk(k): return float(np.mean(2*math.factorial(k)*sum(c[j + 1]*lw**(k - j)/math.factorial(k - j) for j in range(-1, k + 1))))
def mk(k): return float(np.mean(math.factorial(k)*sum(d[j]*lw**(k - j)/math.factorial(k - j) for j in range(0, k + 1))))
c2a, s2a = 2*math.cos(2*al), 2*math.sin(2*al)
pred = {'Z1^2': Mk(0), "Z1'^2": Mk(2), "Z1''^2": Mk(4), 'Z1 Z2': c2a*mk(0), "Z1' Z2": s2a*mk(1), "Z1'' Z2": -c2a*mk(2), "Z1' Z2'": c2a*mk(2)}
out['window_moments'] = {k: {'mpmath': float(meas[k]), 'formula': pred[k]} for k in meas}
grid = None
if len(sys.argv) > 1:
    g = np.load(os.path.join(sys.argv[1], 'grid_8000_0.025.npz')); gt = g['t']
    q = tt/0.025; same = np.abs(q - np.round(q)) < 1e-6          # every fifth point lies on the grid
    i = np.round(q[same]).astype(int) - 1
    out['grid_vs_mpmath'] = float(max(np.abs(g['z1'][i] - z1[same]).max(), np.abs(g['z2'][i] - z2[same]).max()))
    out['grid_vs_mpmath_points'] = int(same.sum())
    print('grid against mpmath on the window (%d common points): max difference %.2e' % (same.sum(), out['grid_vs_mpmath']))
for k in meas: print('  %-8s mpmath %10.4f  formula %10.4f' % (k, meas[k], pred[k]))
# own extrema on the window (completed function: Z' + g Z = 0) and first-order counts
gg = -0.5*np.imag(digamma(0.75 + 0.5j*tt))
def count(base, pert, db):
    D = db + gg*base
    idx = [j for j in range(8, len(tt) - 9) if D[j]*D[j+1] < 0]
    res = {'n': len(idx)}
    for eps in (0.1, 0.2):
        kp = km = 0
        for j in idx:
            fr = D[j]/(D[j] - D[j+1])
            xs = np.array([-1, 0, 1, 2.0]); V = np.polyfit(xs, base[j-1:j+3], 3); W = np.polyfit(xs, pert[j-1:j+3], 3)
            v = np.polyval(V, fr); z = np.polyval(W, fr)
            if abs(v) < eps*abs(z):
                if v*z < 0: kp += 1          # z has the sign of the curvature: plus
                else: km += 1
        res[str(eps)] = [kp, km]
    return res
out['window_counts'] = {'A': count(z1, z2, a1), 'C': count(z2, z1, b1)}
print('first-order counts on [300, 420] (plus, minus):', out['window_counts'])
if len(sys.argv) > 1:
    sys.path.insert(0, HERE); import r214, r206
    for nm, (bz, pz) in {'A': (g['z1'], g['z2']), 'C': (g['z2'], g['z1'])}.items():
        E = r214.extrema(r206, gt, bz, pz); w = (E['tc'] > tt[8]) & (E['tc'] < tt[-9])
        ec = np.abs(E['v']/E['z'])[w]; sg = np.sign(E['z']*E['c'])[w]
        out['window_counts'][nm + '_grid'] = {str(e): [int(np.sum((ec < e) & (sg > 0))), int(np.sum((ec < e) & (sg < 0)))] for e in (0.1, 0.2)}
        out['window_counts'][nm + '_grid']['n'] = int(w.sum())
    print('the same from r214.py on the grid:', out['window_counts']['A_grid'], out['window_counts']['C_grid'])

# 3 ---------------------------------------------------------------
rng = np.random.default_rng(1)
mc = []
for r, R4, R2, P4 in ((-0.2186, 3.038, 1.948, 0.681), (-0.2869, 4.376, 2.425, 0.734)):
    x = rng.standard_normal(4_000_000); y = r*x + math.sqrt(1 - r*r)*rng.standard_normal(4_000_000)
    neg = x*y < 0
    w4 = np.abs(x)**2.5*np.abs(y)**1.5; w2 = np.abs(x)**0.5*np.abs(y)**1.5; q = x**4
    row = {'r': r, 'ratio4_mc': float(w4[neg].sum()/w4[~neg].sum()), 'ratio4': R4, 'ratio2_mc': float(w2[neg].sum()/w2[~neg].sum()), 'ratio2': R2,
           'p4_mc': float(q[neg].sum()/q.sum()), 'p4': P4}
    mc.append(row); print('Monte Carlo', row)
out['monte_carlo'] = mc

# 4 ---------------------------------------------------------------
mp.mp.dps = 20
def F(s, th):
    return mp.cos(th)*mp.dirichlet(s, CHI)/omega + mp.sin(th)*omega*mp.dirichlet(s, [0, 1, -1j, 1j, -1])
z = mp.findroot(lambda s: F(s, mp.pi/4), mp.mpc(0.8, 85.7))
out['K2'] = [float(z.real), float(z.imag)]; print('K2 by mpmath: %.10f + %.10f i' % (z.real, z.imag))
LAM = json.load(open(os.path.join(DATA, 'r214_lam.json')))
chk = []
for r in LAM['rows']:
    if abs(abs(r['eps']) - 0.002*500**(7/11)) > 1e-9: continue
    th = mp.atan(mp.mpf(r['eps'])); worst = 0; best = 0
    pp = [w for w in r['pairs'] if w[1] <= 300]
    for w in pp:
        zz = mp.findroot(lambda s: F(s, th), mp.mpc(w[0], w[1]))
        worst = max(worst, abs(complex(zz) - complex(w[0], w[1]))); best = max(best, 2*(float(zz.real) - 0.5)**2)
    lam250 = max([2*(w[0] - 0.5)**2 for w in pp if w[1] <= 250], default=None)
    chk.append({'eps': r['eps'], 'pairs_below_300': len(pp), 'worst_difference': float(worst), 'max_2y2_below_300': best, 'r214_Lambda_250': r['Lambda'].get('250.0'), 'recomputed_250': lam250})
    print('eps %+.4f: %d pairs below 300 re-solved, worst difference %.1e, max 2y^2 %.6f' % (r['eps'], len(pp), worst, best))
out['zeros'] = chk
out['seconds'] = time.time() - t0
json.dump(out, open(os.path.join(DATA, 'r214_check.json'), 'w'), indent=1)
print('done in %.0fs' % out['seconds'])
