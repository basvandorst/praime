#!/usr/bin/env python3
"""Round 208, independent check (shares no code with r208.py).

r208.py computes the flowed functions from the theta series (Fourier side).  Here they are computed on the
zeta side, from mpmath's Dirichlet L-function:
   t > 0:  G_t(gamma) = E G(gamma + i sqrt(t/2) N) = E Lambda_theta(1/2 - sqrt(t/2) N + i gamma)   (Gaussian mean across the strip)
   t < 0:  G_t(gamma) = E G(gamma + sqrt(|t|/2) N)                                               (Gaussian mean along the line)
with 120-point Gauss-Hermite quadrature, Lambda_theta(s) = cos(theta) omega^-1 Lam(s, chi) + sin(theta) omega Lam(s, chi-bar),
Lam(s, chi) = (5/pi)^((s+1)/2) Gamma((s+1)/2) L(s, chi).
Checks: (a) the six stored values; (b) the return time of the DH pair at 85.70 and the exit time of the pair of
L(s, chi-bar) to 1e-5: just before t* the function has one sign at the place and 0.03 to each side, just after
the sign at the place is the opposite one (for the exit backwards: the reverse); (c) the off-line zeros of DH
at t = 0 from the Dirichlet series definition; (d) every registered rule from the JSON.
Usage: r208_check.py   (reads writeup/data/study/r208.json, r208_prep.json)"""
import json, os, sys
import numpy as np
import mpmath as mp
mp.mp.dps = 40
here = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(here, '../../data/study/r208.json')))
P = json.load(open(os.path.join(here, '../../data/study/r208_prep.json')))
X1 = [0, 1, 1j, -1j, -1]; X2 = [0, 1, -1j, 1j, -1]
kappa = (mp.sqrt(10 - 2*mp.sqrt(5)) - 2)/(mp.sqrt(5) - 1)
om = mp.expj(mp.atan(kappa))
xs, ws = np.polynomial.hermite_e.hermegauss(120)
keep = ws/ws.sum() > 1e-45
xs, ws = xs[keep], (ws/ws.sum())[keep]

def Lam(s, th):
    gf = (5/mp.pi)**((s + 1)/2)*mp.gamma((s + 1)/2)
    r = mp.cos(th)*mp.dirichlet(s, X1)/om
    if th != 0: r += mp.sin(th)*mp.dirichlet(s, X2)*om
    return gf*r

def Gt(g, t, th):
    g = mp.mpf(g); tot = mp.mpc(0)
    if t == 0: return Lam(mp.mpf(1)/2 + 1j*g, th).real
    sd = mp.sqrt(abs(mp.mpf(t))/2)
    for x, w in zip(xs, ws):
        s = mp.mpf(1)/2 - sd*x + 1j*g if t > 0 else mp.mpf(1)/2 + 1j*(g + sd*x)
        tot += mp.mpf(w)*Lam(s, th)
    return tot.real

ok = True
def say(name, cond, text):
    global ok
    ok &= bool(cond)
    print('%-4s %s  %s' % (name, 'PASS' if cond else 'FAIL', text))

# (a)
worst = 0
for c in D['check_values']:
    v = Gt(c['gamma'], c['t'], c['theta']); ref = mp.mpf(c['value'])
    worst = max(worst, abs(v/ref - 1))
say('K1a', worst < 1e-8, 'six values of G_t, largest relative difference %.1e' % float(worst))

# (b)
def three(g, t, th):
    return [mp.sign(Gt(g + d, t, th)) for d in (-0.03, 0, 0.03)]
p = D['DH_pairs']['85.7']
b = three(p['place'], p['t_star'] - 2e-5, mp.pi/4); a = three(p['place'], p['t_star'] + 2e-5, mp.pi/4)
say('K1b', b[0] == b[1] == b[2] and a[0] == a[2] == -a[1], 't*(85.70) = %.6f confirmed to 2e-5 on the zeta side (signs %s -> %s)' % (p['t_star'], b, a))
c0 = max(D['control_pairs'], key=lambda c: c['t_c'])
a = three(c0['place'], c0['t_c'] + 2e-5, 0); b = three(c0['place'], c0['t_c'] - 2e-5, 0)
say('K1c', b[0] == b[1] == b[2] and a[0] == a[2] == -a[1], 't_c = %.6f confirmed to 2e-5 (signs %s -> %s)' % (c0['t_c'], a, b))
im = max(s['imag'] for s in D['sweeps'])
say('K1d', im < 1e-20, 'largest |Im|/scale of the Fourier sums %.1e' % im)

# (c)
f = lambda s: ((1 - 1j*kappa)*mp.dirichlet(s, X1) + (1 + 1j*kappa)*mp.dirichlet(s, X2))/2
for o in P['DH_off_pairs']:
    if o['gamma'] > 0:
        r = mp.findroot(f, mp.mpc(o['sigma'], o['gamma']))
        say('zero', abs(r - mp.mpc(o['sigma'], o['gamma'])) < 1e-9, 'DH zero %s (Dirichlet series) against %.10f + %.10f i' % (mp.nstr(r, 14), o['sigma'], o['gamma']))

# (d) rules
t85 = p['t_star']; q = D['DH_pairs']['114.16']; t114 = q['t_star']
say('R1', 0.7*p['two_body'] <= t85 <= p['two_body'], 't*(85.70) = %.6f, two-body %.6f, ratio %.4f' % (t85, p['two_body'], t85/p['two_body']))
say('R2', abs(t85/p['frozen'] - 1) <= 0.10, 'frozen %.6f, ratio %.4f' % (p['frozen'], t85/p['frozen']))
say('R3', 0.7*q['two_body'] <= t114 <= q['two_body'] and abs(t114/q['frozen'] - 1) <= 0.10,
    't*(114.16) = %.6f, two-body %.6f (ratio %.4f), frozen %.6f (ratio %.4f)' % (t114, q['two_body'], t114/q['two_body'], q['frozen'], t114/q['frozen']))
sl = D['slope_y2_at_0']
say('R4', abs(sl['measured']/(-0.5797) - 1) <= 0.01, 'd(y^2)/dt at 0: measured %.5f, registered -0.5797 (without the tail %.5f)' % (sl['measured'], sl['predicted_no_tail']))
r5 = True; c1 = True; c2s = True
for s in D['sweeps']:
    t = s['t']
    if t >= 0:
        want = 128 if t < t114 else (132 if t < t85 else 136)
        nb = 4 if t < t114 else (2 if t < t85 else 0)
        r5 &= (s['n_DH'] == want and len(s['bad_DH']) == nb)
        if t > 0: c1 &= (s['n_chi'] == 137 and not s['bad_chi'])
    elif t > c0['t_c']:
        c2s &= (s['n_chi'] == 137 and not s['bad_chi'])
say('R5', r5, 'n_DH(t): ' + ', '.join('%.4f:%d' % (s['t'], s['n_DH']) for s in D['sweeps'] if s['t'] >= 0))
say('C1', c1, 'n_chi(t) = 137, no bad extremum, t = ' + ', '.join('%.4f' % s['t'] for s in D['sweeps'] if s['t'] > 0))
first = abs(c0['mid'] + 85.117) < 0.01
lam = D['csv']['lambda_k']
say('C2', first and lam <= c0['t_c'] <= c0['two_body'] and abs(c0['t_c']/c0['frozen'] - 1) <= 0.10 and c2s,
    'first exit at %.3f, t_c = %.6f in [%.6f, %.6f], frozen %.6f; other candidates %s' % (c0['mid'], c0['t_c'], lam, c0['two_body'], c0['frozen'],
     ', '.join('%.2f: %.4f' % (c['mid'], c['t_c']) for c in D['control_pairs'] if c is not c0)))
# (e) the first-order "composite primes": d/dt kappa_t(n) at t = 0 equals (1/4)(Lambda(n) ln n + (Lambda*Lambda)(n))
from sympy import factorint
N = 300
def vm(n):
    f = factorint(n)
    return mp.log(list(f)[0]) if len(f) == 1 else mp.mpf(0)
def kappa_t(t):
    b = [0, 1] + [mp.exp(mp.mpf(t)/4*mp.log(n)**2) for n in range(2, N + 1)]
    k = [mp.mpf(0)]*(N + 1)
    for n in range(2, N + 1):                      # kappa_n ln n = b_n ln n - sum_{d | n, 1 < d < n} kappa_d ln d b_{n/d}
        k[n] = b[n] - sum(k[d]*mp.log(d)*b[n//d] for d in range(2, n) if n % d == 0)/mp.log(n)
    return k
h = mp.mpf(10)**-15
k1, k0 = kappa_t(h), kappa_t(0)
worst = 0; supp = True
for n in range(2, N + 1):
    conv = sum(vm(d)*vm(n//d) for d in range(2, n) if n % d == 0)
    pred = (vm(n)*mp.log(n) + conv)/4
    worst = max(worst, abs((k1[n] - k0[n])/h - pred))
    supp &= (pred > 0) == (sum(factorint(n).values()) >= 1 and len(factorint(n)) <= 2)
say('E1', worst < 1e-10 and supp, 'd kappa_t(n)/dt at 0 = (Lambda(n) ln n + Lambda*Lambda(n))/4 for n <= %d (largest difference %.1e); support: n with at most two distinct primes' % (N, float(worst)))
d6 = mp.log(6)**2 - mp.log(2)**2 - mp.log(3)**2
say('E2', abs(d6/4 - mp.log(2)*mp.log(3)/2) < 1e-30, 'defect: (ln^2 6 - ln^2 2 - ln^2 3)/4 = (1/2) ln 2 ln 3 = %s per unit t' % mp.nstr(d6/4, 10))
print('edge crossings:', [(s['t'], s['edge_chi'], s['edge_DH']) for s in D['sweeps'] if s['edge_chi'] or s['edge_DH']][:3], '...')
print('ALL PASS' if ok else 'SOME FAIL')
