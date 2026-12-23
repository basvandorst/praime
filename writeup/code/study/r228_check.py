#!/usr/bin/env python3
"""Round 228 / 228b: independent check.  Own zeros and extrema (cubic spline), own Palm ratio, small-gap coefficient
and Khat on three fresh objects, own pair-correlation integral (rho), own Euler sums for c and ct, own CUE Monte
Carlo, registered hashes and file times.  Shares no code with r228.py / r228b.py.

Usage: r228_check.py <scratch>      <scratch> holds grid228_zeta_b.npz, grid228_chi3.npz, grid228_zeta_e.npz
Ends in CHECK PASS (exit 0) or CHECK FAIL (exit 1)."""
import sys, os, json, math, hashlib, subprocess, re
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import digamma, gamma as Gamma
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, '..', '..', 'data', 'study')
REG = os.path.join(DATA, 'preregister')
if len(sys.argv) != 2:
    print(__doc__); sys.exit(2)
SCR = sys.argv[1]; OK = True
def line(name, cond, txt):
    global OK
    OK &= bool(cond); print('%-46s %s  %s' % (name, 'ok ' if cond else 'BAD', txt), flush=True)
def sha(fn): return hashlib.sha256(open(fn, 'rb').read()).hexdigest()

# 1. hashes and times
for reg, files in (('round228.txt', {'r228.py': os.path.join(HERE, 'r228.py'), 'r228_theory.json': os.path.join(DATA, 'r228_theory.json')}),
                   ('round228b.txt', {'r228b.py': os.path.join(HERE, 'r228b.py'), 'r228b_theory.json': os.path.join(DATA, 'r228b_theory.json'), 'r228.py': os.path.join(HERE, 'r228.py')})):
    txt = open(os.path.join(REG, reg)).read()
    for nm, fn in files.items():
        m = re.search(r'sha256 ' + re.escape(nm) + r'\s+([0-9a-f]{64})', txt)
        line('hash %s in %s' % (nm, reg), m is not None and m.group(1) == sha(fn), sha(fn)[:16])
    tc = int(subprocess.run(['git', '-C', HERE, 'log', '-1', '--format=%ct', '--', os.path.join(REG, reg)], capture_output=True, text=True).stdout.strip() or 0)
    grids = ['zeta_a', 'zeta_b', 'zeta_c', 'chi3', 'chi12', 'q17'] if reg == 'round228.txt' else ['zeta_f', 'zeta_d', 'zeta_e']
    have = [g for g in grids if os.path.exists(os.path.join(SCR, 'grid228_%s.npz' % g))]
    tg = [os.path.getmtime(os.path.join(SCR, 'grid228_%s.npz' % g)) for g in have]
    tr = os.path.getmtime(os.path.join(DATA, 'r228_run.json' if reg == 'round228.txt' else 'r228b_run.json'))
    line('times %s' % reg, tc > 0 and len(tg) > 0 and tc < min(tg) and max(tg) < tr, 'commit %d < grids (%d found) %d..%d < run %d' % (tc, len(have), min(tg), max(tg), tr))

# 2. constants
def EL(N, s):          # product formula, integer N
    v = 1.0
    for j in range(1, N + 1): v *= Gamma(j)*Gamma(j + s)/Gamma(j + s/2)**2
    return v
def K(N): return EL(N - 2, 2.5)/(N**1.5*EL(N - 1, 0.5))
line('E|Lam_2|^2 = 3, K(2), K(4)', abs(EL(2, 2.0) - 3) < 1e-12 and abs(K(2) - 0.327757) < 1e-6 and abs(K(4) - 0.506974) < 1e-6, '%.6f %.6f %.6f' % (EL(2, 2.0), K(2), K(4)))
def lnEL(N, s): return sum(math.lgamma(j) + math.lgamma(j + s) - 2*math.lgamma(j + s/2) for j in range(1, N + 1))
def lnK(N): return lnEL(N - 2, 2.5) - 1.5*math.log(N) - lnEL(N - 1, 0.5)
k1 = 400*(lnK(400) - lnK(800))*2
line('N ln K(N) slope -> -9/8', abs(k1 + 1.125) < 0.01, '%.4f' % k1)
def primes(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n**0.5) + 1):
        if s[i]: s[i*i::i] = False
    return np.nonzero(s)[0]
PR = primes(1000000)
s1 = 0.0
for p in PR[PR <= 1000]:
    p = int(p); pk = p; k = 1
    while pk <= 1000000: s1 += math.log(p)/(k*pk); pk *= p; k += 1
big = PR[PR > 1000].astype(float); s1 += float(np.sum(np.log(big)/big))
c1 = s1 - math.log(1e6); line('c(1) by direct sum to 1e6', abs(c1 + 1.0117) < 1.5e-3, '%.5f' % c1)
th = np.linspace(0, 2*np.pi, 512, endpoint=False); s2 = 0.0
for p in PR[PR <= 3000]:
    z = p**-0.5*np.exp(1j*th); s2 += math.log(p)*(-4/3)*float(np.mean((z/(1 - z)).real*np.abs(1 - z)**1.5)/np.mean(np.abs(1 - z)**1.5))
big = PR[PR > 3000].astype(float); s2 += float(np.sum(np.log(big)*(1/big - 0.53125/big**2)))
ct1 = s2 - math.log(1e6); line('ct(1) by quadrature and direct sum', abs(ct1 + 1.5574) < 1.5e-3, '%.5f' % ct1)
C1, CT1 = -1.0117, -1.5574

# 3. own CUE Monte Carlo, N = 4
rng = np.random.default_rng(22801); N = 4; n = 30000; ang = np.empty((n, N))
for i in range(n):
    A = (rng.standard_normal((N, N)) + 1j*rng.standard_normal((N, N)))/math.sqrt(2); Q, Rr = np.linalg.qr(A); d = np.diagonal(Rr)
    ang[i] = np.sort(np.angle(np.linalg.eigvals(Q*(d/np.abs(d)))))
dd = np.abs(2*np.sin((ang[:, :, None] - ang[:, None, :])/2)); ii = np.arange(N); dd[:, ii, ii] = 1.0
J = np.mean((N/np.prod(dd, axis=2))**1.5); nx = np.roll(ang, -1, axis=1); nx[:, -1] += 2*np.pi; sg = (nx - ang)*N/(2*np.pi); mid = 0.5*(nx + ang)
am = np.abs(2*np.sin((mid[:, :, None] - ang[:, None, :])/2)); am[:, ii, ii] = 1.0; am[:, ii, (ii + 1) % N] = 1.0; Cc = 2*np.prod(am, axis=2)
sel = sg < 0.35; a35 = np.mean(sel)/(math.pi**2/9*0.35**3*(1 - 18*math.pi**2/225*0.35**2)); Pm = np.mean((N*N/Cc[sel])**1.5)/J
Kmc = Pm*a35/(12*2**-1.5)
line('Monte Carlo CUE(4): P a/CP against K(4)', abs(Kmc/K(4) - 1) < 0.05, '%.4f against %.4f (%d pairs)' % (Kmc, K(4), sel.sum()))

# 4. own pair-correlation integral: a(0) and a(0.35) for zeta and for q = 3
import mpmath as mp
mp.mp.dps = 20
PS = primes(30000).astype(float)
def R2fun(q, l, r):
    s = mp.mpc(1, r); z0 = mp.zeta(s); z1 = mp.zeta(s, derivative=1); z2 = mp.zeta(s, derivative=2)
    D = complex(z2/z0 - (z1/z0)**2); L = complex(z0); sc = complex(s); good = PS[(PS != q)] if q > 1 else PS
    if q > 1:
        u = q**(-sc); D += -math.log(q)**2*u/(1 - u)**2; L *= (1 - u)
    w = good**(-sc); D -= np.sum(np.log(good)**2*w**2/(1 - w)**2)
    Aa = np.exp(np.sum(np.log((1 - w)*(1 + w - 2/good)/(1 - 1/good)**2)))
    if q > 1: Aa *= (1 - 1.0/q)**-2
    return 1 + (D + np.exp(-2j*l*r)*abs(L)**2*Aa).real/(2*l*l)
def rho_own(q, l):
    a0 = 3*R2fun(q, l, 0.03)/(l*0.03)**2; r1 = 0.35*math.pi/l; rr = np.linspace(0.03, r1, 40)
    v = np.array([R2fun(q, l, float(r)) for r in rr]); integ = a0*l*l*0.03**3/9 + float(np.sum(0.5*(v[1:] + v[:-1])*np.diff(rr)))
    a35 = integ*l/math.pi/(math.pi**2/9*0.35**3*(1 - 18*math.pi**2/225*0.35**2)); return a0, a35

# 5. own zeros, extrema, Palm ratio, Khat on three objects
def lfun(t, q, a): return 0.5*math.log(q/math.pi) + 0.5*np.real(digamma(0.25 + 0.5*a + 0.5j*t))
def measure(name, q, a, tmin):
    d = np.load(os.path.join(SCR, 'grid228_%s.npz' % name)); t = d['t']; Z = d['z'][:, 0]; T0 = float(d['T0']) if 'T0' in d else 0.0
    sp = CubicSpline(t, Z); zs = sp.roots(extrapolate=False); zs = zs[(zs >= tmin) & (zs < t[-1] - 1)]; dz = np.abs(sp(zs, 1))
    g = -0.5*np.imag(digamma(0.25 + 0.5*a + 0.5j*(T0 + t))); sc = CubicSpline(t, sp(t, 1) + g*Z); tc = sc.roots(extrapolate=False)
    tc = tc[(tc >= tmin) & (tc < t[-1] - 1)]; Cv = np.abs(sp(tc, 2))
    l = lfun(T0 + zs, q, a); lc = lfun(T0 + tc, q, a); Jn = np.mean((2*l/dz)**1.5)
    gaps = np.diff(zs)*lfun(T0 + 0.5*(zs[1:] + zs[:-1]), q, a)/math.pi
    j = np.searchsorted(zs, tc); ok = (j > 0) & (j < len(zs)); gg = np.full(len(tc), 9.0); gg[ok] = (zs[j[ok]] - zs[j[ok] - 1])*lc[ok]/math.pi
    selp = gg < 0.35; P = np.mean((4*lc[selp]**2/Cv[selp])**1.5)/Jn
    a35 = np.mean(gaps < 0.35)/(math.pi**2/9*0.35**3*(1 - 18*math.pi**2/225*0.35**2))
    return dict(zeros=len(zs), P=float(P), a35=float(a35), l=float(l.mean()), pairs=int(selp.sum()))
run = json.load(open(os.path.join(DATA, 'r228_run.json'))); runb = json.load(open(os.path.join(DATA, 'r228b_run.json')))
own = {}
for name, q, a, tmin, ref in (('zeta_b', 1, 0, 0.5, run['rows']['zeta_b']), ('chi3', 3, 1, 500.0, run['rows']['chi3']), ('zeta_e', 1, 0, 0.5, runb['rows']['zeta_e'])):
    m = measure(name, q, a, tmin); a0, a35p = rho_own(q, ref['pred']['l']); rho = a0/a35p; Kh = m['P']*m['a35']*rho/(12*2**-1.5); own[name] = Kh
    line('%s: zeros, pairs' % name, abs(m['zeros'] - ref['zeros']) <= 2 and abs(m['pairs'] - ref['pairs']) <= 3, '%d (%d), %d (%d)' % (m['zeros'], ref['zeros'], m['pairs'], ref['pairs']))
    line('%s: P and a35' % name, abs(m['P']/ref['P'] - 1) < 0.01 and abs(m['a35']/ref['a35'] - 1) < 0.01, 'P %.4f (%.4f)  a35 %.4f (%.4f)' % (m['P'], ref['P'], m['a35'], ref['a35']))
    line('%s: rho at the mean l (own integral)' % name, abs(rho/ref['pred']['rho'] - 1) < 0.02, '%.4f (window mean %.4f); a(0) %.4f a(0.35) %.4f' % (rho, ref['pred']['rho'], a0, a35p))
    line('%s: Khat' % name, abs(math.log(Kh/ref['Khat'])) < 0.03, '%.4f (%.4f)' % (Kh, ref['Khat']))

# 6. laws at the mean l from own constants, rules R8 and S-type statements
for name, ref, lab in (('zeta_b', run['rows']['zeta_b'], 'round 228'), ('zeta_e', runb['rows']['zeta_e'], 'round 228b')):
    l = ref['pred']['l']; N2 = 2*l
    import mpmath
    G = mpmath.barnesg
    def ELr(Nr, s): return float(G(1 + s/2)**2/G(1 + s)*G(Nr + 1)*G(Nr + 1 + s)/G(Nr + 1 + s/2)**2)
    K2l = ELr(N2 - 2, 2.5)/(N2**1.5*ELr(N2 - 1, 0.5)); kg = K2l*math.exp(9*C1/(8*l)); ke = K2l*math.exp(9*CT1/(8*l))
    line('%s: laws at the mean l (%s)' % (name, lab), abs(K2l/ref['pred']['K_0'] - 1) < 0.01 and abs(kg/ref['pred']['K_first'] - 1) < 0.01,
         'K(2l) %.4f (%.4f)  Gaussian first order %.4f (%.4f)  exact tilt %.4f; ln Khat/Gaussian %+.3f, ln Khat/exact %+.3f' % (K2l, ref['pred']['K_0'], kg, ref['pred']['K_first'], ke, math.log(own[name]/kg), math.log(own[name]/ke)))
line('rule outcomes stored', sum(r['passed'] for r in run['rules'].values()) == 9 and not run['rules']['R8']['passed'] and all(r['passed'] for r in runb['rules'].values()),
     'round 228: %d of %d (R8 failed); round 228b: %d of %d' % (sum(r['passed'] for r in run['rules'].values()), len(run['rules']), sum(r['passed'] for r in runb['rules'].values()), len(runb['rules'])))
print('CHECK', 'PASS' if OK else 'FAIL'); sys.exit(0 if OK else 1)
