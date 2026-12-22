#!/usr/bin/env python3
"""Round 207, independent check of r207.py (other code paths; reads r207.json only to compare).

 N_s      : Stirling expansion of theta (main: scipy loggamma)
 R, R^-1  : dR/du = (1/u) sum_k mu(k)/k (e^(u/k) - 1) integrated on a u-grid and inverted by
            interpolation; spot checks against mpmath.riemannr (main: Gram series + Newton)
 T_Y      : smooth part as int e^(-su) dR/du du on the u-grid (main: Gauss-Legendre in y)
 F, L     : mpmath sums; the constant of R4 against Voros' closed form
 balance  : explicit point sets and counting (main: closed formula per jump), primes from sympy
 residues : c(a/b, p) = ln p Li_2(p^(-a/2)) / (2 pi b^2) against the measured sigma Re ln Z_A
Run: (ulimit -v 800000; timeout 1200 nice python3 writeup/code/study/r207_check.py)
"""
import json, math, os
import numpy as np
import mpmath as mp
from sympy import primerange, mobius

HERE = os.path.dirname(os.path.abspath(__file__))
g = np.loadtxt(os.path.join(HERE, '..', '..', 'data', 'riemann', 'zeros_40000_flint.txt'))
J = json.load(open(os.path.join(HERE, '..', '..', 'data', 'study', 'r207.json')))
PI = math.pi
ok_all = True
def check(name, cond, info=''):
    global ok_all
    ok_all &= bool(cond)
    print(('ok   ' if cond else 'FAIL ') + name, info)

# --- N_s by Stirling
def Ns(T):
    T = np.asarray(T, float)
    th = T / 2 * np.log(T / (2 * PI)) - T / 2 - PI / 8 + 1 / (48 * T) + 7 / (5760 * T ** 3) + 31 / (80640 * T ** 5)
    return th / PI + 1
x = Ns(g); k = np.arange(1, len(g) + 1)
supS = max(np.max(np.abs(k - x)), np.max(np.abs(k - 1 - x)))
check('R1 sup|S|', abs(supS - J['R1']['supS']) < 1e-6, '%.6f at n = %d' % (supS, int(np.argmax(np.abs(k - 0.5 - x))) + 1))
yg = 0.005 + 0.01 * np.arange(3999000)
d = np.searchsorted(x, yg, side='right') - yg
check('R1 rms S', abs(math.sqrt(np.mean(d ** 2)) - J['R1']['rmsS']) < 1e-6, '%.6f' % math.sqrt(np.mean(d ** 2)))
del d, yg

# --- R through the Moebius sum, on a u-grid
KD = 60
mu = [int(mobius(i)) for i in range(1, KD + 1)]
NU = 400001
U = np.linspace(0.0, 13.3, NU); h = U[1] - U[0]
acc = np.zeros(NU)
for kk in range(1, KD + 1):
    if mu[kk - 1]:
        acc += mu[kk - 1] / kk * (np.expm1(U / kk) - U / kk)
for j in range(2, 16):                       # k > KD: Taylor in u/k, sum_k>KD mu(k)/k^(j+1) = 1/zeta(j+1) - partial
    tail = 1 / float(mp.zeta(j + 1)) - sum(mu[i - 1] / i ** (j + 1) for i in range(1, KD + 1))
    acc += tail * U ** j / math.factorial(j)
dR = np.empty(NU); dR[1:] = acc[1:] / U[1:] + 1 / float(mp.zeta(2)); dR[0] = 1 / float(mp.zeta(2))
# cumulative Simpson-corrected trapezoid: y(u) = R(e^u) - 1
ycum = np.concatenate([[0], np.cumsum((dR[1:] + dR[:-1]) * h / 2 - (np.gradient(dR, h)[1:] - np.gradient(dR, h)[:-1]) * h * h / 12)])
mp.mp.dps = 25
for uu in (0.3, 1.0, 5.0, 12.0):
    i = int(round(uu / h)); ref = float(mp.riemannr(mp.e ** U[i])) - 1
    check('R(e^u) - 1 at u = %g' % uu, abs(ycum[i] - ref) < 1e-7 * max(1, ref), '%.9g vs mpmath %.9g' % (ycum[i], ref))
up = np.interp(x, ycum, U)                   # u_n with R(e^u) - 1 = x_n
check("p'_1, p'_40000", abs(math.exp(up[0]) - J['R1']['p_first']) < 1e-7 and abs(math.exp(up[-1]) / J['R1']['p_last'] - 1) < 1e-8,
      '%.8f %.4f' % (math.exp(up[0]), math.exp(up[-1])))
for nn in (1, 2, 777, 39999):
    dv = float(mp.riemannr(mp.mpf(math.exp(up[nn - 1])))) - 1 - x[nn - 1]
    check("riemannr(p'_n) - 1 = x_n, n = %d" % nn, abs(dv) < 1e-9 * max(1e3, x[nn - 1]), 'difference %.2e' % dv)

def TY(Y, s):
    kk = int(np.searchsorted(x, Y, side='right'))
    UY = np.interp(Y, ycum, U); m = U <= UY
    uu = np.concatenate([U[m], [UY]]); f = np.exp(-s * uu) * np.interp(uu, U, dR)
    integ = np.sum((f[1:] + f[:-1]) * np.diff(uu) / 2)
    return np.sum(np.exp(-s * up[:kk])) - integ
for row in J['R2']['rows']:
    if (row['sigma'], row['t']) in ((0.3, 0.0), (0.3, 14.134725), (0.5, 5.0)):
        s = complex(row['sigma'], row['t'])
        for Y, ref in zip((5000.0, 10000.0, 20000.0, 39990.0), row['T']):
            v = TY(Y, s)
            check('T_Y(s), s = %s, Y = %g' % (s, Y), abs(v - complex(*ref)) < 2e-5, '%.7f%+.7fi vs %.7f%+.7fi' % (v.real, v.imag, ref[0], ref[1]))
# Control C1 draws N = 40000 independent uniform points (a binomial process, not a Poisson process):
# Var Delta = int_I g^2 dy - (int_I g dy)^2 / N, g = x(y)^(-sigma), I = (20000, 39990).
# The registration quoted the Poisson value sqrt(int_I g^2) (3.10, 0.244): see the note, slips.
m = (ycum >= 20000) & (ycum <= 39990)
for sg, key in ((0.3, 'deltas_03'), (0.5, 'deltas_05')):
    i2 = np.sum(np.exp(-2 * sg * U[m]) * dR[m]) * h; i1 = np.sum(np.exp(-sg * U[m]) * dR[m]) * h
    sd = math.sqrt(i2 - i1 * i1 / 40000)
    meas = math.sqrt(np.mean(np.array(J['C1'][key]) ** 2))
    check('C1 rms |Delta| at sigma = %g' % sg, 0.7 < meas / sd < 1.4,
          'measured %.3f, binomial %.3f, Poisson %.3f' % (meas, sd, math.sqrt(i2)))

# --- R3, R4 in mpmath
mp.mp.dps = 20
gm = [mp.mpf(float(v)) for v in g]
sg = mp.mpf('0.002')
for q in (2, 6):
    v = sg * mp.fsum(mp.exp(-t * sg) * mp.cos(t * mp.log(q)) for t in gm)
    ref = [r for r in J['R3']['rows'] if r['q'] == q][0]['value']
    check('R3 q = %d' % q, abs(v - ref) < 1e-10, '%.8f' % v)
def Q(s):
    L = -mp.fsum(mp.log1p(-mp.exp(-t * s)) for t in gm)
    main = mp.zeta(2) / (2 * mp.pi * s) * (mp.log(1 / s) - mp.euler - mp.log(2 * mp.pi) + mp.zeta(2, derivative=1) / mp.zeta(2))
    return L - main - mp.mpf(7) / 8 * mp.log(1 / s)
q2, q4 = Q(mp.mpf('0.002')), Q(mp.mpf('0.004'))
check('R4 Q(0.002), Q(0.004)', abs(q2 - J['R4']['rows'][0]['Q']) < 1e-8 and abs(q4 - J['R4']['rows'][1]['Q']) < 1e-8, '%.7f %.7f' % (q2, q4))
Xi = -mp.pi ** (-mp.mpf(1) / 4) * mp.gamma(mp.mpf(5) / 4) * mp.zeta(0.5)
voros = (mp.log(8 * mp.pi) / 4 - mp.log(Xi)) / 2      # (1/2) d/dsigma sum tau^(-2 sigma) at 0 (Voros)
check("R4 constant against Voros' Z'(0)/2", abs((2 * q2 - q4) - voros) < 5e-5, 'extrapolated %.6f, Voros %.6f' % (2 * q2 - q4, voros))

# --- balance by explicit counting
def balance(points_b, c, W, bmax):
    pos = np.array(sorted(c * math.log(b) for b in points_b if 1 < b <= bmax))
    has0 = 1 if 1 in points_b else 0
    best = None
    for T in pos:                            # just below each jump
        cnt = 2 * int(np.searchsorted(pos, T, side='left')) + has0
        v = cnt - 4 * W * T
        best = v if best is None or v < best else best
    return best + 2 * int(np.searchsorted(g, W, side='right'))
ints = set(range(1, 60001))
pps = {1}
for p in primerange(2, 300000):
    q = p
    while q < 300000:
        pps.add(q); q *= p
for W in (1000, 10000):
    r1 = [r for r in J['K1']['rows'] if r['W'] == W][0]; r2 = [r for r in J['K2']['rows'] if r['W'] == W][0]
    r3 = [r for r in J['K3']['rows'] if r['W'] == W][0]
    check('K1 W = %d' % W, abs(balance(ints, 1 / (4 * PI), W, 60000) - r1['D']) < 1e-6, '%.4f' % r1['D'])
    check('K2 W = %d' % W, abs(balance(ints, 1 / (2 * PI), W, 60000) - r2['D']) < 1e-6, '%.4f' % r2['D'])
    check('K3 W = %d (4 pi)' % W, abs(balance(pps, 1 / (4 * PI), W, 300000) - r3['D_4pi']) < 1e-6, '%.4f' % r3['D_4pi'])
    check('K3 W = %d (2 pi)' % W, abs(balance(pps, 1 / (2 * PI), W, 300000) - r3['D_2pi']) < 1e-6, '%.4f' % r3['D_2pi'])
# Legendre duality: sup_x [(W/pi) x - 2 e^x] = 2 (N_s(W) - 7/8) + O(1/W)
for W in (100.0, 30000.0):
    leg = W / PI * (math.log(W / (2 * PI)) - 1)
    check('Legendre transform of 2 e^x at W = %g' % W, abs(leg - 2 * (Ns(W) - 0.875)) < 1 / W, '%.6f vs %.6f' % (leg, 2 * (Ns(W) - 0.875)))

# --- residues of ln Z_A at i (a/b) ln p (post-registration)
def cres(a, b, p):
    return float(mp.log(p) * mp.polylog(2, mp.mpf(p) ** (-mp.mpf(a) / 2)) / (2 * mp.pi * b * b))
hp = {(r['tau'], r['sigma']): r['value'] for r in J['post']['halfpole']}
for lab, (a, b, p) in (('ln2/2', (1, 2, 2)), ('ln3/2', (1, 2, 3)), ('ln2', (1, 1, 2))):
    ext = 2 * hp[(lab, 0.001)] - hp[(lab, 0.002)]
    check('residue of ln Z_A at i %s' % lab, abs(ext + cres(a, b, p)) < 0.1 * cres(a, b, p), 'extrapolated %.5f, predicted %.5f' % (ext, -cres(a, b, p)))
for lab in ('ln6', '0.5'):
    ext = 2 * hp[(lab, 0.001)] - hp[(lab, 0.002)]
    check('no residue at i %s' % lab, abs(ext) < 2e-3, 'extrapolated %.5f' % ext)
print('ALL OK' if ok_all else 'SOME FAILED')
