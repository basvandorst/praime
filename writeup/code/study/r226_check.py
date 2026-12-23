#!/usr/bin/env python3
"""Round 226, independent check.  Own code for everything it tests (no import of r226.py, r222.py or r217.py):
  C1 gap probability E(0; s) by a Clenshaw-Curtis Nystrom discretisation and by the product of 1 - eigenvalue; constants
  C2 the first-order law rebuilt for two shifted replicas (zeta shift 72.1, chi5_1 shift 43.3): c as a plain Dirichlet series
     sum Lambda(n)^2 psi(n) n^(-1-ir) (n <= 2e5), response mode by mode: delta(x) = sum_n a_n m^_x(k_n)/S(k_n), own rho_J, own
     Fourier integral of m_x, own window average; against r226_theory.json at x = 0.2, 0.3, 0.5
  C3 the swap term of one replica (chi13_1 x chi13_4): G = |L(1+ir, psi)|^2 A_psi(ir) by mpmath.dirichlet and an own Euler product,
     own response function w_x (Fourier integral, no FFT); delta - delta_diag against r226_theory.json at x = 0.2, 0.3
  C4 nearest-neighbour distances by brute force and own Kolmogorov distances (before, after) on 6 replicas against r226_run.json
  C5 pair correlation of zeta on zeros 20,001-40,000: own counts (histogram of differences), own E0 (quadrature), own prediction of the
     first 3 bins (mpmath), own fit and bootstrap; rule P1 recomputed
  C6 rules N1A, N2A, N1B, N2B, N3, P2 recomputed from the rows of r226_run.json and r226_thresholds.json; sha256 of the registered files
Usage: r226_check.py <scratch>     (<scratch> holds zeros222.npz; reads r226_theory.json, r226_run.json, r226_pc2.json, r226_thresholds.json)
Ends with PASS/FAIL lines; exit status 1 on any failure."""
import sys, os, json, math, time, hashlib
import numpy as np
import mpmath as mp
from scipy.special import loggamma, digamma
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, '..', '..', 'data', 'study')
if len(sys.argv) < 2:
    print('ERROR: missing argument'); print('Usage:' + __doc__.split('Usage:')[1]); sys.exit(2)
fn = os.path.join(sys.argv[1], 'zeros222.npz')
if not os.path.exists(fn): print('ERROR: missing', fn); sys.exit(2)
d = np.load(fn); Z = {(int(k.split('_')[1]), int(k.split('_')[2])): d[k] for k in d.files}
TH = json.load(open(os.path.join(DATA, 'r226_theory.json'))); RUN = json.load(open(os.path.join(DATA, 'r226_run.json')))
REG = json.load(open(os.path.join(DATA, 'r226_thresholds.json'))); PC = json.load(open(os.path.join(DATA, 'r226_pc2.json')))
XS = np.array(TH['x']); REP = {(r['name'], r['rep']): r for r in TH['replicas']}; ROW = {(r['name'], r['rep']): r for r in RUN['rows']}
OK = True; t00 = time.time(); PI = math.pi; mp.mp.dps = 18
TOP = {1: 33180.0, 5: 8000.0, 7: 5000.0, 13: 4700.0}; GEN = {5: 2, 7: 3, 13: 2}
def line(nm, cond, txt):
    global OK
    OK = OK and bool(cond); print('%s %s  %s' % (nm, 'PASS' if cond else 'FAIL', txt), flush=True)
def chi(q, k):
    if q == 1: return np.ones(1, dtype=complex)
    t = np.zeros(q, dtype=complex); x = 1
    for j in range(q - 1): t[x] = np.exp(2j*PI*j*k/(q - 1)); x = x*GEN[q] % q
    return t
def parity(c): return 0 if c[0] == 1 or abs(chi(*c)[c[0] - 1] - 1) < 1e-9 else 1
def theta(c, t): return 0.5*np.asarray(t, float)*math.log(c[0]/PI) + loggamma(0.25 + 0.5*parity(c) + 0.5j*np.asarray(t, float)).imag
def ell(c, t): return 0.5*math.log(c[0]/PI) + 0.5*np.real(digamma(0.25 + 0.5*parity(c) + 0.5j*np.asarray(t, float)))
def window(a, b, D): return 100.0 + max(0.0, -D), min(TOP[a[0]], TOP[b[0]] - D) - 25.0

# ---------------------------------------------------------------- C1 Fredholm, Clenshaw-Curtis
def cc(n, lo, hi):
    k = np.arange(n + 1); x = np.cos(PI*k/n); w = np.zeros(n + 1)
    for i in range(n + 1):
        s = sum((1.0 if 2*j == n else 2.0)/(4*j*j - 1)*math.cos(2*j*i*PI/n) for j in range(1, n//2 + 1))
        w[i] = (1.0 if i in (0, n) else 2.0)/n*(1 - s)
    return 0.5*(hi - lo)*x + 0.5*(hi + lo), 0.5*(hi - lo)*w
def kern(x, w): sw = np.sqrt(w); return sw[:, None]*np.sinc(x[:, None] - x[None, :])*sw[None, :]
def Egap(s, n=48): x, w = cc(n, 0.0, s); return float(np.prod(1 - np.linalg.eigvalsh(kern(x, w))))
def rhoJ(x, y, n=48):
    t, w = cc(n, -x, x); sw = np.sqrt(w); Rm = np.linalg.solve(np.eye(n + 1) - kern(t, w), (np.sinc(y[:, None] - t[None, :])*sw[None, :]).T)
    return 1 + np.sum((np.sinc(y[:, None] - t[None, :])*sw[None, :]).T*Rm, axis=0)
e1 = Egap(1.0); sg = np.linspace(0, 5, 201); Ev = np.array([Egap(s) if s > 0 else 1.0 for s in sg]); var = 2*np.sum((Ev[:-1:2] + 4*Ev[1::2] + Ev[2::2])*(sg[1] - sg[0])/3) - 1
line('C1', abs(e1 - 0.17021742) < 2e-8 and abs(Egap(0.1) - (1 - 0.1 + PI**2*1e-4/36)) < 3e-7 and abs(var - 0.17999) < 5e-5,
     'E(0; 1) = %.10f (Clenshaw-Curtis, eigenvalue product; 0.17021742...); E(0; 0.1) - (1 - s + pi^2 s^4/36) = %.1e; spacing variance %.6f (Simpson)' % (e1, Egap(0.1) - (1 - 0.1 + PI**2*1e-4/36), var))

# own m^_x(k) = int m_x(y) cos(ky) dy, rho_J - 1 on y in (x, 400) with the tail C/y^2 beyond (C fitted on the last points, mean of cos^2 = 1/2 ignored)
KG = np.arange(0.0, 14.001, 0.01)
def mhat(x):
    y = x + (np.arange(40000) + 0.5)*0.01; r = rhoJ(x, y) - 1
    out = np.array([2*np.sum(r*np.cos(k*y))*0.01 - (2*math.sin(k*x)/k if k > 0 else 2*x) for k in KG])
    return out, y, r
MH = {x: mhat(x) for x in (0.2, 0.3, 0.5)}
cons = max(abs(MH[x][0][0]) for x in MH)
def Sk(k): return np.minimum(np.abs(k)/(2*PI), 1.0)

# ---------------------------------------------------------------- C2 mode sum
def lam_table(N):
    s = np.ones(N + 1, bool); s[:2] = False
    for i in range(2, int(N**0.5) + 1):
        if s[i]: s[i*i::i] = False
    ns, ls = [], []
    for p in np.nonzero(s)[0]:
        q = int(p)
        while q <= N: ns.append(q); ls.append(math.log(p)); q *= int(p)
    o = np.argsort(ns); return np.array(ns)[o], np.array(ls)[o]
NS, LS = lam_table(200000); LN = np.log(NS)
def delta_modes(a, b, D, x, nt=40):
    lo, hi = window(a, b, D); t = lo + (hi - lo)*(np.arange(nt) + 0.5)/nt; la = ell(a, t); lb = ell(b, t + D); wt = lb/lb.sum()
    psi = chi(*a)[NS % a[0]]*np.conj(chi(*b)[NS % b[0]]); coef = (LS**2/NS*(psi*np.exp(1j*D*LN))).real    # Re: the part even in y
    tot = 0.0
    for i in range(nt):
        k = PI*LN/la[i]; tot += wt[i]/(2*la[i]*lb[i])*np.sum(coef*np.interp(k, KG, MH[x][0])/Sk(k))
    return tot
res = []
for nm, a, b, D in (('zeta x zeta D=72.1', (1, 0), (1, 0), 72.1), ('chi5_1 x chi5_1 D=43.3', (5, 1), (5, 1), 43.3)):
    for x in (0.2, 0.3, 0.5):
        mine = delta_modes(a, b, D, x); ref = REP[(nm, 0)]['delta'][int(round(x/0.02))]; res.append((nm, x, mine, ref))
err2 = max(abs(m - r) for _, _, m, r in res)
line('C2', err2 < 0.006 and cons < 0.02, 'delta(x) from the plain Dirichlet series, mode by mode (n <= 2e5, own rho_J and Fourier integral; int m_x = %.4f): %s; largest difference %.4f (tolerance 0.006)' % (
    cons, '; '.join('%s x=%.1f: %+.4f against %+.4f' % (n.split(' D=')[1] if False else n[:6] + ' ' + n.split('D=')[1], x, m, r) for n, x, m, r in res), err2))

# ---------------------------------------------------------------- C3 swap term of chi13_1 x chi13_4, replica 0
def wfun(x, yq):
    """own w_x(y) = m_x(y) + (1/pi) int_0^{2pi} (2pi/k - 1) m^_x(k) cos(ky) dk  (no FFT)"""
    mh, yy, r = MH[x]; kk = KG[(KG > 0) & (KG < 2*PI)]; f = (2*PI/kk - 1)*mh[(KG > 0) & (KG < 2*PI)]
    corr = np.array([np.sum(f*np.cos(kk*y))*0.01/PI for y in yq])
    m = np.where(np.abs(yq) < x, -1.0, np.interp(np.abs(yq), yy, r))
    return m + corr
a, b = (13, 1), (13, 4); ca, cb = chi(*a), chi(*b); psit = ca*np.conj(cb)
def rootW(c):
    t = chi(*c); q = c[0]; return np.sum(t*np.exp(2j*PI*np.arange(q)/q))/(1j**parity(c)*math.sqrt(q))
rg = np.arange(-9.0, 9.01, 0.15); pr = NS[(LS == LN)]; pr = pr[pr != 13]; w0 = psit[pr % 13]
mpsi = [mp.mpc(complex(v)) for v in psit]
Gg = np.array([abs(complex(mp.dirichlet(mp.mpc(1, r), mpsi)))**2*np.prod((1 - w0*pr**(-1 - 1j*r))*(1 + w0*pr**(-1 - 1j*r) - 2.0/pr)/(1 - 1.0/pr)**2) for r in rg])*(1 - 1/13.0)**-2
lo, hi = window(a, b, 0.0); nt = 40; t = lo + (hi - lo)*(np.arange(nt) + 0.5)/nt; la = ell(a, t); lb = ell(b, t); wt = lb/lb.sum()
Eab = rootW(a)*np.conj(rootW(b))*np.exp(-2j*(theta(a, t) - theta(b, t))); yq = (np.arange(-500, 500) + 0.5)*0.02; res3 = []
for x in (0.2, 0.3):
    wx = wfun(x, yq); tot = 0.0
    for i in range(nt):
        g = np.interp(PI*yq/la[i], rg, Gg.real) + 1j*np.interp(PI*yq/la[i], rg, Gg.imag)
        tot += wt[i]/(2*la[i]*lb[i])*np.sum((Eab[i]*np.exp(-2j*PI*yq)*g).real*wx)*0.02
    r0 = REP[('chi13_1 x chi13_4', 0)]; j = int(round(x/0.02)); res3.append((x, tot, r0['delta'][j] - r0['delta_diag'][j]))
err3 = max(abs(m - r) for _, m, r in res3)
line('C3', err3 < 0.006, 'swap part of delta, chi13_1 x chi13_4 (G by mpmath.dirichlet and an own Euler product to 2e5; G(0.075) = %.3f%+.3fi): %s; largest difference %.4f (tolerance 0.006)' % (
    Gg[60].real, Gg[60].imag, '; '.join('x=%.1f: %+.4f against %+.4f' % v for v in res3), err3))

# ---------------------------------------------------------------- C4 nearest neighbours, brute force
def brute(a, b, D):
    lo, hi = window(a, b, D); tb = Z[b] - D; tb = tb[(tb >= lo) & (tb <= hi)]; xa = theta(a, Z[a])/PI; xb = theta(a, tb)/PI
    u = np.concatenate([np.abs(xb[i:i+400, None] - xa[None, :]).min(axis=1) for i in range(0, len(xb), 400)]); u.sort()
    s = np.diff(theta(a, Z[a][(Z[a] >= lo) & (Z[a] <= hi)])/PI)
    E = np.concatenate([np.maximum(s[None, :] - 2*u[i:i+400, None], 0).sum(axis=1) for i in range(0, len(u), 400)])/s.sum()
    return u, E
def ks(F):
    n = len(F); i = np.arange(n); return max(np.max((i + 1)/n - F), np.max(F - i/n))
err4 = 0.0; txt = []
for key in (('chi13_1 x chi13_4', 0), ('chi5_1 x chi5_3', 0), ('chi5_1 x chi7_2', 1), ('chi7_1 x chi7_1 D=271.5', 1), ('chi5_1 x chi5_3 D=297.3', 0), ('chi13_4 x chi13_1 (reversed)', 0)):
    r = REP[key]; u, E = brute(tuple(r['a']), tuple(r['b']), r['D']); dl = np.interp(u, XS, np.array(r['delta']))
    k0 = ks(1 - E); k1 = ks(1 - E*(1 + dl)); err4 = max(err4, abs(k0 - ROW[key]['ks0']), abs(k1 - ROW[key]['ks1']), abs(len(u) - ROW[key]['N']))
    txt.append('%s: %.4f -> %.4f' % (key[0], k0, k1))
line('C4', err4 < 1e-9, 'brute-force nearest neighbours and Kolmogorov distances on 6 replicas (%s): largest difference from r226_run.json %.1e' % ('; '.join(txt), err4))

# ---------------------------------------------------------------- C5 pair correlation, second half
zz = Z[(1, 0)][20000:]; lo, hi = PC['window']; edges = np.arange(0.25, 20.3, 0.5); i0 = np.searchsorted(zz, lo); i1 = np.searchsorted(zz, hi, side='right')
cnt = np.zeros(40); B = int((hi - lo)//100) + 1; cb = np.zeros((B, 40))
for k in range(1, 60):
    dz = zz[i0 + k:] - zz[i0:len(zz) - k]; base = zz[i0:len(zz) - k]; m = base <= hi; h = np.floor((dz[m] - 0.25)/0.5).astype(int); g = (h >= 0) & (h < 40) & (dz[m] > 0.25)
    np.add.at(cb, (((base[m][g] - lo)//100).astype(int), h[g]), 1.0)
cnt = cb.sum(0)
dbar = lambda t: float(ell((1, 0), t))/PI
E0 = np.array([quad(lambda t: dbar(t)*(theta((1, 0), t + e1) - theta((1, 0), t + e0))/PI, lo, hi, limit=200)[0] for e0, e1 in zip(edges[:-1], edges[1:])])
ym = cnt/E0 - 1; e5a = np.abs(ym - np.array(PC['y_meas'])).max()
# own prediction of the first three bins: (1/2pi^2) Re[(ln zeta)'' - B + e^{-2i(theta(t+r)-theta(t))} |zeta|^2 A], primes to 2e5
pp = NS[LS == LN].astype(float); lp = np.log(pp); own = []
tt = lo + (hi - lo)*(np.arange(100) + 0.5)/100
for bi in range(3):
    rr = edges[bi] + (np.arange(50) + 0.5)*0.01; acc = 0.0
    for r in rr:
        s = mp.mpc(1, r); z0 = mp.zeta(s); z1 = mp.zeta(s, derivative=1); z2 = mp.zeta(s, derivative=2); zc = pp**(-1 - 1j*r)
        Dv = complex(z2/z0 - (z1/z0)**2) - np.sum(lp**2*zc**2/(1 - zc)**2); G = abs(complex(z0))**2*np.prod((1 - zc)*(1 + zc - 2/pp)/(1 - 1/pp)**2)
        ph = np.mean(np.exp(-2j*(theta((1, 0), tt + r) - theta((1, 0), tt)))); acc += (Dv + ph*G).real/(2*PI**2)*0.01
    own.append(acc*(hi - lo)/E0[bi])
e5b = np.abs(np.array(own) - np.array(PC['y_pred_full'][:3])).max(); yp = np.array(PC['y_pred_full'])
def fit(c):
    A = np.column_stack([np.ones(40), yp]); return np.linalg.lstsq(A, c/E0 - 1, rcond=None)[0][1]
rng = np.random.default_rng(5); sl = fit(cnt); se = np.std([fit(cb[rng.integers(0, B, B)].sum(0)) for _ in range(400)]); f = PC['fits']['full/all40']
line('C5', e5a < 1e-4 and e5b < 3e-4 and abs(sl - f['slope']) < 5e-4 and abs(se/f['slope_se'] - 1) < 0.25 and abs(sl - 1) <= 3*se,
     'zeros 20,001-40,000: own counts and E0: largest difference of y %.1e; own prediction of bins 1-3 (mpmath, primes to 2e5): %.1e; own slope %.4f +- %.4f (r226: %.4f +- %.4f); P1 recomputed: %s' % (
         e5a, e5b, sl, se, f['slope'], f['slope_se'], 'pass' if abs(sl - 1) <= 3*se else 'fail'))

# ---------------------------------------------------------------- C6 rules and hashes
rows = RUN['rows']; R = {}
for c, tag in (('old', 'A'), ('fresh', 'B')):
    K1 = np.array([math.sqrt(r['N'])*r['ks1'] for r in rows if r['cls'] == c]); R['N1' + tag] = np.median(K1) <= REG['median_max'][c]; R['N2' + tag] = K1.max() <= REG['max_max'][c]
sg = [r for r in rows if r['cls'] in ('old', 'fresh') and r['K_pred'] >= REG['sign_threshold']]; R['N3'] = len(sg) == 43 and sum(r['ks1'] < r['ks0'] for r in sg) >= 31
R['P2'] = PC['fits']['full/all40']['slope'] - PC['fits']['as_coded_r222/all40']['slope'] >= 0.01
same = all(bool(R[k]) == RUN['rules'][k] for k in R)
reg = open(os.path.join(DATA, 'preregister', 'round226.txt')).read()
hs = {f: hashlib.sha256(open(os.path.join(DATA, f), 'rb').read()).hexdigest() for f in ('r226_theory.json', 'r226_thresholds.json', 'r226_null.json', 'r226_pc1.json')}
line('C6', same and all(h in reg for h in hs.values()), 'rules recomputed: %s (same as r226_run.json: %s); sha256 of the 4 registered files found in round226.txt: %s' % (
    ' '.join('%s %s' % (k, 'pass' if R[k] else 'fail') for k in sorted(R)), same, all(h in reg for h in hs.values())))
print('CHECK', 'PASS' if OK else 'FAIL', '(%.0f s)' % (time.time() - t00))
if not OK: sys.exit(1)
