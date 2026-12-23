#!/usr/bin/env python3
"""Round 222, independent check.  Own code for everything it tests (no import of r222.py or r217.py):
  C1 zeros on sub-windows recomputed with mpmath (zetazero; mpmath.dirichlet with exact character values + findroot)
  C2 S(t) = (1/pi) arg L(1/2 + it) by continuous variation along a horizontal line (mpmath) against N(t) - vartheta(t)/pi + s0
     from the zero lists: verifies the convention and that no zero is missing below the tested heights (8 points)
  C3 covariance of S_a(t), S_b(t + D) with another sampling (step 0.0137, offset) against r222_run.json
  C4 kappa by a plain prime sum (own sieve, p <= 2e6, k <= 8) against r222_theory.json
  C5 the short-distance count U by brute force on the pair list against r222_run.json
  C6 the predicted U of one shifted object rebuilt from scratch (mpmath.dirichlet, own primes, own average) against r222_theory.json
  C7 own fit of measured covariance on predicted; rule R1b recomputed
Usage: r222_check.py <scratch>     (<scratch> holds zeros222.npz written by `r222.py zeros`; reads r222_theory.json, r222_run.json)
Ends with PASS/FAIL lines; exit status 1 on any failure."""
import sys, os, json, math, time
import numpy as np
import mpmath as mp
from scipy.special import loggamma

HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, '..', '..', 'data', 'study')
if len(sys.argv) < 2:
    print('ERROR: missing argument'); print('Usage:' + __doc__.split('Usage:')[1]); sys.exit(2)
SCR = sys.argv[1]
fn = os.path.join(SCR, 'zeros222.npz')
if not os.path.exists(fn): print('ERROR: missing', fn); sys.exit(2)
d = np.load(fn); Z = {(int(k.split('_')[1]), int(k.split('_')[2])): d[k] for k in d.files}
TH = json.load(open(os.path.join(DATA, 'r222_theory.json'))); RUN = json.load(open(os.path.join(DATA, 'r222_run.json')))
PRED = {r['name']: r for r in TH['objects']}; MEAS = {r['name']: r for r in RUN['rows']}
GEN = {5: 2, 7: 3, 13: 2}
OK = True; t00 = time.time(); mp.mp.dps = 20
def line(nm, cond, txt):
    global OK
    OK = OK and bool(cond); print('%s %s  %s' % (nm, 'PASS' if cond else 'FAIL', txt), flush=True)

def chi_mp(q, k):
    """chi_k mod q, chi(g^j) = exp(2 pi i j k/(q-1)); exact Gaussian integers for q = 5"""
    if q == 1: return [mp.mpf(1)]
    t = [mp.mpc(0)]*q; x = 1
    for j in range(q - 1):
        e = (j*k) % (q - 1)
        if (4*e) % (q - 1) == 0: t[x] = [mp.mpc(1), mp.mpc(0, 1), mp.mpc(-1), mp.mpc(0, -1)][4*e//(q - 1)]
        else: t[x] = mp.expjpi(mp.mpf(2*e)/(q - 1))
        x = x*GEN[q] % q
    return t
def parity(q, k): return 0 if q == 1 or abs(chi_mp(q, k)[q - 1] - 1) < 1e-9 else 1
def Lmp(s, c):
    return mp.zeta(s) if c[0] == 1 else mp.dirichlet(s, chi_mp(*c))
def theta_mp(c, t):
    q, a = c[0], parity(*c); return t/2*mp.log(mp.mpf(q)/mp.pi) + mp.im(mp.loggamma(mp.mpf(1)/4 + mp.mpf(a)/2 + mp.mpc(0, t)/2))
def W_mp(c):
    if c[0] == 1: return mp.mpc(1)
    q = c[0]; t = chi_mp(*c); return sum(t[n]*mp.expjpi(mp.mpf(2*n)/q) for n in range(q))/(mp.mpc(0, 1)**parity(*c)*mp.sqrt(q))
def Zreal(c, t):
    v = mp.exp(mp.mpc(0, theta_mp(c, t)))*Lmp(mp.mpc(0.5, t), c)/mp.sqrt(W_mp(c)); return v
def theta_np(c, t):
    return 0.5*t*np.log(c[0]/np.pi) + loggamma(0.25 + 0.5*parity(*c) + 0.5j*t).imag
def s0(c):
    return -1.0 if c[0] == 1 else float(mp.arg(Lmp(mp.mpf(0.5), c))/mp.pi)
def S_list(c, t):
    return np.searchsorted(Z[c], t, side='right') - theta_np(c, t)/np.pi + s0(c)

# C1
e = max(abs(float(mp.im(mp.zetazero(n))) - Z[(1, 0)][n - 1]) for n in (1, 2, 10, 1000, 5000))
worst = 0.0; nz = 0; imag = 0.0; cnt_ok = True
for c, lo, hi in (((5, 1), 300.0, 306.0), ((5, 3), 300.0, 306.0), ((13, 1), 300.0, 303.0), ((7, 2), 1000.0, 1002.0), ((13, 11), 1000.0, 1001.5)):
    zs = Z[c][(Z[c] > lo) & (Z[c] < hi)]
    for g in zs:
        r = mp.findroot(lambda x: mp.re(Zreal(c, x)), g); worst = max(worst, abs(float(r) - g)); nz += 1
    tt = np.arange(lo, hi + 1e-9, 0.02); v = [Zreal(c, x) for x in tt]
    imag = max(imag, max(abs(float(mp.im(x))) for x in v)); sg = np.sign([float(mp.re(x)) for x in v])
    if int(np.sum(sg[:-1]*sg[1:] < 0)) != len(zs): cnt_ok = False
line('C1', e < 1e-9 and worst < 2e-6 and imag < 1e-12 and cnt_ok, 'zeta zeros 1, 2, 10, 1000, 5000 by mpmath.zetazero: %.1e; %d zeros of chi5_1, chi5_3, chi13_1, chi7_2, chi13_11 by mpmath.dirichlet + findroot: max diff %.1e; own sign changes on a 0.02 grid equal the list counts: %s; Im Z %.1e' % (e, nz, worst, cnt_ok, imag))

# C2  S by continuous variation of the argument from sigma = 6 (where |arg L| < 0.03 is the principal value) to sigma = 1/2
def S_arg(c, t):
    n = 200 if c[0] == 1 else 48
    sig = [0.5 + 5.5*(1 - j/n)**2 for j in range(n + 1)]; tot = mp.mpf(0)
    prev = Lmp(mp.mpc(sig[0], t), c); tot = mp.arg(prev)
    for sg in sig[1:]:
        cur = Lmp(mp.mpc(sg, t), c); tot += mp.arg(cur/prev); prev = cur
    return float(tot/mp.pi)
w2 = 0.0; n2 = 0
for c, ts in (((1, 0), (300.31, 4000.17, 20000.3)), ((5, 1), (300.31, 1503.7)), ((5, 3), (777.77,)), ((13, 1), (300.31,)), ((7, 4), (700.9,))):
    for t in ts:
        a_ = S_arg(c, t); b_ = float(S_list(c, np.array([t]))[0]); w2 = max(w2, abs(a_ - b_)); n2 += 1
line('C2', w2 < 1e-5, '(1/pi) arg L(1/2 + it) by continuous variation (mpmath; sigma from 6 to 1/2 in 48 steps, quadratic spacing; zeta 200 steps) against N(t) - vartheta/pi + s0 at %d points (zeta to 20000, characters to 1504): max diff %.1e (an integer difference would be a missing zero or a wrong branch)' % (n2, w2))

# C3 covariance with another sampling
def cov_own(a, b, D, top):
    lo = 20.0 + max(0.0, -D); hi = min(top[a[0]], top[b[0]] - D) - 1.0
    t = np.arange(lo + 0.0041, hi, 0.0137); x = S_list(a, t); y = S_list(b, t + D)
    return float(np.mean(x*y) - x.mean()*y.mean())
TOP = {1: 33180.0, 5: 8000.0, 7: 5000.0, 13: 4700.0}; w3 = 0.0; n3 = 0
for r in TH['objects']:
    if r['name'].startswith('zeta shift') or r['name'].startswith('control zeta'): continue   # 2.4 million samples each: one is enough
    cs = [cov_own(tuple(x[0]), tuple(x[1]), x[2], TOP) for x in r['reps']]
    w3 = max(w3, abs(np.mean(cs) - MEAS[r['name']]['cov'])); n3 += 1
c_ = cov_own((1, 0), (1, 0), 280.8, TOP); w3 = max(w3, abs(c_ - MEAS['zeta shift 280.8']['cov'])); n3 += 1
line('C3', w3 < 5e-4, 'covariance of S_a(t), S_b(t + D) on %d objects with step 0.0137: max diff from the run %.1e (bootstrap SE of the run: %.4f to %.4f)' % (
    n3, w3, min(r['cov_se'] for r in RUN['rows']), max(r['cov_se'] for r in RUN['rows'])))

# C4 kappa by a plain prime sum
P = 2000000; sv = np.ones(P + 1, dtype=bool); sv[:2] = False
for i in range(2, int(P**0.5) + 1):
    if sv[i]: sv[i*i::i] = False
pr = np.nonzero(sv)[0]; lp = np.log(pr)
def chi_np(c):
    return np.array([complex(x) for x in chi_mp(*c)])
def psi_at_p(a, b):
    return chi_np(a)[pr % a[0]]*np.conj(chi_np(b)[pr % b[0]])
w4 = 0.0
for r in TH['objects']:
    a, b, D = tuple(r['reps'][0][0]), tuple(r['reps'][0][1]), r['reps'][0][2]
    z = psi_at_p(a, b)*np.exp(1j*D*lp)/pr
    k = 0.5*sum(float(np.sum(z**j).real)/(j*j) for j in range(1, 9)); w4 = max(w4, abs(k - r['kappa']))
line('C4', w4 < 1e-3, 'kappa by the plain prime sum (p <= 2e6, k <= 8) on %d objects: max diff from the closed form %.1e' % (len(TH['objects']), w4))

# C5 U by brute force
w5 = 0.0
for nm in ('chi5_1 x chi5_3', 'zeta x chi13_5', 'chi5_1 x chi7_4'):
    us = []
    for x in PRED[nm]['reps']:
        a, b, D = tuple(x[0]), tuple(x[1]), x[2]
        lo = 100.0 + max(0.0, -D); hi = min(TOP[a[0]], TOP[b[0]] - D) - 25.0
        tb = Z[b] - D; tb = tb[(tb >= lo) & (tb <= hi)]; xa = theta_np(a, Z[a])/np.pi; xb = theta_np(a, tb)/np.pi; tot = 0
        for i in range(0, len(xb), 500):
            dd = xa[None, :] - xb[i:i+500, None]; tot += int(np.sum(np.abs(dd) <= 1.0))
        us.append(tot/len(xb) - 2)
    w5 = max(w5, abs(np.mean(us) - MEAS[nm]['U']))
line('C5', w5 < 1e-9, 'U (pairs within one mean spacing per zero, minus 2) by brute force on 3 objects: max diff %.1e' % w5)

# C6 the prediction side: U_pred of one replica rebuilt from scratch (mpmath for (ln L)'', own primes, own window average)
def D_own(tabv, y):
    """D_psi(1 + iy) = (ln L)''(1 + iy, psi) - sum_p ln^2 p z^2/(1-z)^2; second difference in mpmath arithmetic, step 1e-4"""
    h = mp.mpf('1e-4'); x0 = mp.mpc(1, y)
    d2 = (mp.log(mp.dirichlet(x0 + h, tabv)) + mp.log(mp.dirichlet(x0 - h, tabv)) - 2*mp.log(mp.dirichlet(x0, tabv)))/h**2
    ps = np.array([complex(x) for x in tabv])[pr % 5]; z = ps*np.exp(-(1 + 1j*y)*lp)
    return complex(d2) - np.sum(lp**2*z**2/(1 - z)**2)
def ell_np(c, t):
    from scipy.special import digamma
    return 0.5*math.log(c[0]/math.pi) + 0.5*np.real(digamma(0.25 + 0.5*parity(*c) + 0.5j*t))
tabc = [0, 1, mp.mpc(0, -1), mp.mpc(0, 1), -1]            # conj(chi5_1): psi for a = zeta, b = chi5_1
Dsh = 55.9; a, b = (1, 0), (5, 1)
rg = np.linspace(-2.4, 2.4, 49); Dg = np.array([D_own(tabc, r - Dsh).real for r in rg])
lo = 100.0; hi = min(TOP[1], TOP[5] - Dsh) - 25.0; tt = lo + (hi - lo)*(np.arange(60) + 0.5)/60
la = ell_np(a, tt); lb = ell_np(b, tt + Dsh); xx = np.linspace(-1, 1, 201); Uo = 0.0
from scipy.interpolate import CubicSpline
cs = CubicSpline(rg, Dg)
for i in range(60):
    f = cs(np.pi*xx/la[i])/(2*la[i]*lb[i]); Uo += lb[i]/lb.sum()*float(np.sum((f[1:] + f[:-1])/2)*(xx[1] - xx[0]))
ref = PRED['zeta x chi5_1 D=55.9']['U_pred_reps'][0]
w6 = 0.0
for nm, tabv in (('chi5_1 x chi5_3', [0, 1, -1, -1, 1]), ('zeta x chi5_1', tabc)):
    w6 = max(w6, abs(D_own(tabv, 1e-7) - complex(*PRED[nm]['D_psi_1'])))
line('C6', abs(Uo - ref) < 5e-4, 'U_pred of the replica (zeta, chi5_1, D = 55.9) rebuilt with mpmath.dirichlet, own primes to 2e6 and own window average: %+.5f against %+.5f; '
     'the diagnostic field D_psi_1 of r222_theory.json (D_psi at lag 1e-7, used in no prediction) differs from mpmath by %.1e: double-precision difference too close to s = 1' % (Uo, ref, w6))

# C7 own fit
P1 = [r for r in RUN['rows'] if r['kind'] != 'control']; x = np.array([PRED[r['name']]['cov_pred'] for r in P1]); y = np.array([r['cov'] for r in P1])
xm, ym = x.mean(), y.mean(); sl = float(np.sum((x - xm)*(y - ym))/np.sum((x - xm)**2)); ic = ym - sl*xm
res = y - ic - sl*x; se = math.sqrt(float(res @ res)/(len(x) - 2)/float(np.sum((x - xm)**2)))
same = abs(sl - RUN['R1']['slope']) < 1e-9
line('C7', same, 'own fit over %d objects: slope %.4f +- %.4f, intercept %+.5f; equals the run: %s; rule R1b recomputed: %s' % (len(x), sl, se, ic, same, 'PASS' if abs(sl - 1) <= max(3*se, 0.10) else 'FAIL'))
print('CHECK', 'PASS' if OK else 'FAIL', '(%.0f s)' % (time.time() - t00))
sys.exit(0 if OK else 1)
