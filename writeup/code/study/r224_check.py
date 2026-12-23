#!/usr/bin/env python3
"""Round 224, independent check.  Shares no function with r224.py / r217.py (only the stored grids and the
registered prediction file are read).

 1. hashes of the registered prediction file and of r224.py
 2. counts of lost pairs for every fresh object with another extremum finder (cubic spline, bisection on
    Z' + g Z, no finite differences, the perturbation read from its spline at t_c + D)
 3. c0 of law B from these extrema and the full marginal law of |Z_p|/sqrt(M0)
 4. F by its own quadrature (2048 points, primes to 2000) and its own prime sum for the tail
 5. G_+, G_- for the D = 0 objects of three kinds from the EMPIRICAL covariance of (Z_b, Z_b', Z_b'', Z_p) on
    the grid and a Monte Carlo of the Gaussian vector (no formula for the moments)
 6. the Palm moment and the discrete moment of one function with its own zeros and curvatures
 7. the random-matrix constant by a second Monte Carlo: CUE(10), seed 2240, against gamma-function products
 8. the registered rules R1, R2, R5, R6 from its own counts

Usage: r224_check.py <scratch> <r206dir> <r217dir>      (the same three folders as r224.py run)
Ends with CHECK PASS (exit 0) or CHECK FAIL (exit 1).  Output: writeup/data/study/r224_check.json."""
import sys, os, json, math, hashlib, time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import digamma, gammaln

HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, '..', '..', 'data', 'study')
SHA_THEORY = '07677de194221a2e7d549a62da5a143361ff8310d11d2c7ed0871faa8e12fee5'
SHA_CODE = '368ead3c2c8061b6a71902307d69f595c3e89a99b7a6971f417514e1ff4c135d'
EPS = [0.0132, 0.0181, 0.0247, 0.0339, 0.0464]
GAMMA = 0.5772156649015329
FAILS = []

def usage(msg):
    print('ERROR:', msg); print(__doc__.split('Usage:')[1]); sys.exit(2)

def ok(name, cond, text):
    print('%-5s %s: %s' % ('ok' if cond else 'FAIL', name, text), flush=True)
    if not cond: FAILS.append(name)

def sha(fn): return hashlib.sha256(open(fn, 'rb').read()).hexdigest()

# ------------------------------------------------------------------ characters, smooth quantities
GENR = {5: 2, 7: 3, 11: 2, 13: 2}
def chi(q, k, n):
    """chi_k(n) by discrete logarithm to the generator"""
    n %= q
    if n == 0: return 0j
    x, j = 1, 0
    while x != n: x = x*GENR[q] % q; j += 1
    return complex(np.exp(2j*np.pi*j*k/(q - 1)))
def par(q, k): return k % 2                         # chi_k(-1) = (-1)^k for the generators used
def ell(q, a, t): return 0.5*math.log(q/math.pi) + 0.5*np.real(digamma(0.25 + 0.5*a + 0.5j*t))
def gfun(a, t): return -0.5*np.imag(digamma(0.25 + 0.5*a + 0.5j*t))
def M0(q, a, t): return (1 - 1/q)*(2*ell(q, a, t) + 2*GAMMA + 2*math.log(q)/(q - 1))

class Fun:
    """one Z_k on its grid: spline, extrema of the completed function, zeros"""
    def __init__(self, q, k, t, Z):
        self.q, self.k, self.a, self.t = q, k, par(q, k), t
        self.sp = CubicSpline(t, Z); self.d1 = self.sp.derivative(1)
        self.T = float(t[-1])
    def d2(self, x): return self.sp.derivative(2)(x)
    def roots(self, f, lo, hi):
        """sign changes of f on the grid nodes and on the midpoints, refined by 50 bisections"""
        x = np.concatenate([self.t, 0.5*(self.t[1:] + self.t[:-1])]); x.sort()
        x = x[(x >= lo) & (x <= hi)]; y = f(x)
        i = np.nonzero(y[:-1]*y[1:] < 0)[0]
        a, b, fa = x[i].copy(), x[i + 1].copy(), y[i].copy()
        for _ in range(50):
            m = 0.5*(a + b); fm = f(m); left = fm*fa > 0
            a = np.where(left, m, a); b = np.where(left, b, m)
        return 0.5*(a + b)
    def extrema(self, lo, hi):
        tc = self.roots(lambda x: self.d1(x) + gfun(self.a, x)*self.sp(x), lo, hi)
        return tc, self.sp(tc)
    def zeros(self, lo, hi):
        return self.roots(self.sp, lo, hi)

def load(scratch, d206, d217):
    F = {}
    for q, dd in ((7, d217), (13, d217), (11, scratch)):
        fn = os.path.join(dd, 'grid217_q%d_%d.npz' % (q, {7: 5000, 13: 4700, 11: 4800}[q]))
        if not os.path.exists(fn): usage('missing ' + fn)
        g = np.load(fn)
        for j, k in enumerate(g['ks']): F[(q, int(k))] = (g['t'], g['z'][:, j])
    return F

_FC = {}
def fun(F, q, k):
    if any(key[-2] != q for key in _FC): _FC.clear()             # one modulus in memory at a time
    if (q, k) not in _FC: _FC[(q, k)] = Fun(q, k, *F[(q, k)])
    return _FC[(q, k)]

def estimate(kc, n, f):
    kc = np.asarray(kc, dtype=float); e15 = np.array(EPS)**1.5; big = kc >= 30
    if big.sum() >= 3: return float(np.median(kc[big]/(f*n*e15[big])))
    if kc.sum() >= 30: return float(kc.sum()/(f*n*e15.sum()))
    return None

def count(F, reps):
    """own first-order counts: base extrema in [max(14, 14 - D) ..], perturbation from its spline at t_c + D"""
    k_all = np.zeros(5); k_p = np.zeros(5); k_m = np.zeros(5); n = 0
    for (qb, kb, qp, kp, D) in reps:
        b = fun(F, qb, kb); p = fun(F, qp, kp)
        nsh = abs(D)
        lo = 14.0 + (nsh if D < 0 else 0.0); hi = b.T - 1.0 - (nsh if D > 0 else 0.0)
        if D < 0: lo = max(14.0, nsh + 0.025) if nsh + 0.025 > 14.0 else 14.0
        key = ('ext', qb, kb)
        if key not in _FC: _FC[key] = b.extrema(14.0, b.T - 0.5)
        tc, v = _FC[key]
        # the replica of r224.py lives on the index-shifted grid: t in [0.025 + max(0, -D), T - max(0, D)], then t_c in [14, top - 1)
        top = b.T - max(D, 0.0)
        m = (tc >= 14.0) & (tc < top - 1.0) & (tc + D >= 0.025)
        tc, v = tc[m], v[m]; z = p.sp(tc + D)
        r = np.abs(v/z); plus = z*v < 0
        for i, e in enumerate(EPS):
            k_all[i] += np.sum(r < e); k_p[i] += np.sum((r < e) & plus); k_m[i] += np.sum((r < e) & ~plus)
        n += len(v)
    return n, k_all, k_p, k_m

# ------------------------------------------------------------------ F
def primes_to(P):
    s = bytearray([1])*(P + 1); s[0:2] = b'\x00\x00'
    for i in range(2, int(P**0.5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(P + 1) if s[i]]

def F_own(qb, kb, qp, kp, D, PQ=2000, PT=1000000):
    th = np.exp(2j*np.pi*(np.arange(2048) + 0.5)/2048)
    lnF = 0.0
    for p in primes_to(PQ):
        psi = chi(qb, kb, p)*np.conj(chi(qp, kp, p))
        if abs(psi) < 1e-9: continue
        w = np.conj(psi*np.exp(1j*D*math.log(p))); r = p**-0.5
        num = np.mean(np.abs(1 - w*r*th)**-1.5*np.abs(1 - r*th)**1.5)
        den = np.mean(np.abs(1 - r*th)**-1.5)*np.mean(np.abs(1 - r*th)**1.5)
        lnF += math.log(num/den)
    ps = np.array([p for p in primes_to(PT) if p > PQ])
    tb = np.array([chi(qb, kb, n)*np.conj(chi(qp, kp, n)) for n in range(qb)])      # same modulus
    z = tb[ps % qb]*np.exp(1j*D*np.log(ps))/ps
    lnF += -2.25*0.5*float(np.sum(z.real) + np.sum((z**2).real)/4)
    return math.exp(lnF)

# ------------------------------------------------------------------ G from the empirical covariance
def G_empirical(F, qb, kb, qp, kp, rng, nmc=400000):
    b = fun(F, qb, kb); p = fun(F, qp, kp)
    t = b.t[(b.t >= 14.0) & (b.t <= b.T - 1.0)][::2]
    X = np.vstack([b.sp(t), b.d1(t), b.d2(t), p.sp(t)]); S = X @ X.T/len(t)
    A = S[:2, :2]; B = S[:2, 2:]; C = S[2:, 2:] - B.T @ np.linalg.solve(A, B)
    L = np.linalg.cholesky(C); u = rng.standard_normal((nmc, 2)) @ L.T
    c, z = u[:, 0]/math.sqrt(C[0, 0]), u[:, 1]/math.sqrt(S[3, 3])        # z in units of the unconditional sd
    wgt = np.abs(c)**2.5*np.abs(z)**1.5
    g1 = lambda s: 2**(s/2)*math.gamma((s + 1)/2)/math.sqrt(math.pi)
    j0 = g1(2.5)*g1(1.5)/2
    return float(np.mean(wgt*(c*z > 0))/j0), float(np.mean(wgt*(c*z < 0))/j0), float(C[0, 1]/math.sqrt(C[0, 0]*C[1, 1])), float(S[0, 3])

# ------------------------------------------------------------------ random matrices
def ks(N, s):
    j = np.arange(1, N + 1); return math.exp(np.sum(gammaln(j) + gammaln(j + s) - 2*gammaln(j + s/2)))

def cue_check(N=10, n=20000, seed=2240):
    rng = np.random.default_rng(seed); th = np.empty((n, N))
    for i in range(n):
        A = rng.standard_normal((N, N)) + 1j*rng.standard_normal((N, N))
        Q, Rr = np.linalg.qr(A); d = np.diag(Rr); th[i] = np.sort(np.angle(np.linalg.eigvals(Q*(d/np.abs(d)))))
    dif = np.abs(2*np.sin((th[:, :, None] - th[:, None, :])/2)); dif[:, np.arange(N), np.arange(N)] = 1
    J = float(np.mean(np.prod(dif, axis=2)**-1.5))
    nx = np.roll(th, -1, axis=1); nx[:, -1] += 2*np.pi; gap = nx - th; mid = th + gap/2
    lam = np.abs(2*np.sin((mid[:, :, None] - th[:, None, :])/2))
    Rm = np.prod(lam, axis=2)/(4*np.sin(gap/4)**2)                 # the two neighbours divided out
    hgt = np.prod(lam, axis=2)                                     # value at the midpoint (the extremum for a close pair)
    sel = gap < 0.12
    return dict(J=J, J_exact=ks(N - 1, 0.5)/N, palm=float(np.mean(Rm[sel]**-1.5)), palm_n=int(sel.sum()), palm_limit=ks(N - 2, 2.5)/ks(N - 2, 4.0),
                B={x: float(np.mean(hgt < x)/x**1.5) for x in (0.01, 0.02)}, B_n={x: int(np.sum(hgt < x)) for x in (0.01, 0.02)},
                B_limit=4/(3*math.pi*N)*ks(N - 2, 2.5), K=ks(N - 2, 2.5)/(N**1.5*ks(N - 1, 0.5)), K2=ks(0, 2.5)/(2**1.5*ks(1, 0.5)))

def main(scratch, d206, d217):
    t0 = time.time(); res = {}
    fth = os.path.join(DATA, 'r224_theory.json'); frun = os.path.join(DATA, 'r224_run.json')
    ok('hash theory', sha(fth) == SHA_THEORY, sha(fth)[:16])
    ok('hash code', sha(os.path.join(HERE, 'r224.py')) == SHA_CODE, sha(os.path.join(HERE, 'r224.py'))[:16])
    th = json.load(open(fth))['objects']; run = {r['name']: r for r in json.load(open(frun))['rows']}
    # file times: the q = 11 grid and the run file are younger than the prediction file
    g11 = os.path.join(scratch, 'grid217_q11_4800.npz')
    ok('order of files', os.path.getmtime(g11) > os.path.getmtime(fth) and os.path.getmtime(frun) > os.path.getmtime(g11), 'prediction file < q = 11 grid < run file')
    F = load(scratch, d206, d217)
    # 2. counts
    rows = []; dmax = 0; cmax = 0.0; tot = 0
    for o in sorted(th, key=lambda o: o['q']):
        n, ka, kp_, km = count(F, [tuple(r) for r in o['reps']]); r = run[o['name']]
        dmax = max(dmax, int(np.max(np.abs(ka - r['counts']))), int(np.max(np.abs(kp_ - r['counts_plus']))), int(np.max(np.abs(km - r['counts_minus']))), abs(n - r['n_extrema']))
        c = estimate(ka, n, 2.0); cp = estimate(kp_, n, 1.0); cm = estimate(km, n, 1.0)
        if c and r['c']: cmax = max(cmax, abs(math.log(c/r['c'])))
        tot += int(ka[-1])
        rows.append(dict(name=o['name'], kind=o['kind'], q=o['q'], n=n, counts=ka.tolist(), counts_plus=kp_.tolist(), counts_minus=km.tolist(), c=c, c_plus=cp, c_minus=cm,
                         share=float(km[-1]/(km[-1] + kp_[-1])), in_scope=o['in_scope'], c_B=o['c_B'], c217=o['c217'], share_pred=o['share_minus']))
    res['rows'] = rows; res['count_max_diff'] = dmax; res['c_max_ln_diff'] = cmax
    ok('counts', dmax <= 2 and cmax < 0.02, '%d objects x 5 eps x 3 counts and the number of extrema: largest difference %d; %d lost pairs at 0.0464; constants within %.4f (ln)' % (len(rows), dmax, tot, cmax))
    # 3. c0 of law B
    dev = 0.0
    for o in sorted(th, key=lambda o: o['q']):
        if o['q'] == 11 or o['kind'] == 'shift' and o['name'] not in ('shift q=7 D=132.0', 'shift q=13 D=145.8'): continue
        tot_n = 0; acc = 0.0
        for (qb, kb, qp, kp, D) in [tuple(r) for r in o['reps']]:
            b = fun(F, qb, kb); p = fun(F, qp, kp)
            if ('ext', qb, kb) not in _FC: _FC[('ext', qb, kb)] = b.extrema(14.0, b.T - 0.5)
            tc, v = _FC[('ext', qb, kb)]; m = tc < b.T - 1.0; tc, v = tc[m], v[m]
            vn = np.abs(v)/np.sqrt(M0(qb, b.a, tc)); tt = p.t[p.t >= 14.0]; zn = np.sort(np.abs(p.sp(tt))/np.sqrt(M0(qp, p.a, tt)))
            c0 = np.median([np.sum(1 - np.searchsorted(zn, vn/e)/len(zn))/(2*len(vn)*e**1.5) for e in EPS])
            acc += c0*len(vn); tot_n += len(vn)
        dev = max(dev, abs(math.log(acc/tot_n/o['c0_B'])))
    res['c0_B_max_ln_diff'] = dev
    ok('c0 law B', dev < 0.01, 'own extrema and the full marginal (every grid point): largest ln difference %.4f over the D = 0 objects mod 7, 13 and two shifts' % dev)
    # 4. F
    dev = 0.0
    for o in th:
        qb, kb, qp, kp, D = o['reps'][0]; dev = max(dev, abs(math.log(F_own(qb, kb, qp, kp, D)/o['F'])))
    res['F_max_ln_diff'] = dev
    ok('F', dev < 0.005, 'own quadrature (primes to 2000) and prime sum to 1e6: largest ln difference %.5f over %d objects' % (dev, len(th)))
    # 5. G
    rng = np.random.default_rng(22400); gd = []; gmax = 0.0
    for nm in ('pair q=13 base 4 pert 5', 'pair q=13 base 1 pert 3', 'family q=11 k=1', 'family q=11 k=3', 'pair q=7 base 1 pert 2', 'pair q=7 base 5 pert 4'):
        o = [x for x in th if x['name'] == nm][0]; qb, kb, qp, kp, D = o['reps'][0]
        gp, gm, r, ezz = G_empirical(F, qb, kb, qp, kp, rng)
        gd.append([nm, gp, o['G_plus'], gm, o['G_minus'], r, o['r0'], ezz, o['EZZ']])
        gmax = max(gmax, abs(gp - o['G_plus']), abs(gm - o['G_minus']))
        print('      G %-26s G+ %.3f (registered %.3f)  G- %.3f (%.3f)  r %+.3f (%+.3f)  E[Zb Zp] %+.3f (%+.3f)' % (nm, gp, o['G_plus'], gm, o['G_minus'], r, o['r0'], ezz, o['EZZ']))
    res['G'] = gd
    ok('G', gmax < 0.12, 'empirical covariance + Monte Carlo against the registered formula values: largest difference %.3f on 6 objects (values 0.25 to 2.2)' % gmax)
    # 6. Palm and discrete moments of one function
    ing = {(r['q'], r['k']): r for r in json.load(open(os.path.join(DATA, 'r224_ingredients.json')))['rows']}
    f = fun(F, 7, 1); zs = f.zeros(14.0, f.T - 1.0); l = ell(7, f.a, zs)
    Jn = float(np.mean((2*l/np.abs(f.d1(zs)))**1.5))
    tc, v = f.extrema(14.0, f.T - 0.5)
    j = np.searchsorted(zs, tc); m = (j > 0) & (j < len(zs)); gap = np.full(len(tc), 9.0); gap[m] = zs[j[m]] - zs[j[m] - 1]
    lc = ell(7, f.a, tc); s = m & (gap*lc/math.pi < 0.35)
    palm = float(np.mean((4*lc[s]**2/np.abs(f.d2(tc[s])))**1.5))
    res['palm'] = dict(J_n=Jn, J_n_main=ing[(7, 1)]['J_n'], palm=palm, palm_main=ing[(7, 1)]['palm'], pairs=int(s.sum()), P=palm/Jn)
    ok('Palm moment', abs(Jn/ing[(7, 1)]['J_n'] - 1) < 0.02 and abs(palm/ing[(7, 1)]['palm'] - 1) < 0.03,
       'q = 7, k = 1: J_n %.4f (main %.4f), Palm %.3f on %d pairs (main %.3f), P = %.3f' % (Jn, ing[(7, 1)]['J_n'], palm, int(s.sum()), ing[(7, 1)]['palm'], palm/Jn))
    # 7. random matrices
    mc = cue_check(); res['cue10'] = mc
    seB = 1/math.sqrt(mc['B_n'][0.02])
    ok('random matrices', abs(mc['J']/mc['J_exact'] - 1) < 0.04 and abs(mc['palm']/mc['palm_limit'] - 1) < 0.08 and abs(mc['B'][0.02]/mc['B_limit'] - 1) < max(3*seB, 0.15) and abs(mc['K2'] - 0.327757) < 1e-5,
       'CUE(10), 20000 matrices, seed 2240: J %.4f (exact %.4f); Palm %.5f on %d pairs (limit %.5f); B(0.02) %.3f +- %.3f, B(0.01) %.3f (limit %.3f); K(10) = %.4f, K(2) = %.6f' % (
           mc['J'], mc['J_exact'], mc['palm'], mc['palm_n'], mc['palm_limit'], mc['B'][0.02], mc['B'][0.02]*seB, mc['B'][0.01], mc['B_limit'], mc['K'], mc['K2']))
    # 8. rules from own counts
    S = [r for r in rows if r['c'] and r['in_scope']]
    yB = np.array([math.log(r['c']/r['c_B']) for r in S]); yO = np.array([math.log(r['c']/r['c217']) for r in S])
    mean, se = float(yB.mean()), float(yB.std(ddof=1)/math.sqrt(len(yB))); rB, rO = float(np.sqrt(np.mean(yB**2))), float(np.sqrt(np.mean(yO**2)))
    d0 = [r for r in rows if r['kind'] != 'shift']
    x = np.array([r['share_pred'] for r in d0]); y = np.array([r['share'] for r in d0])
    A = np.column_stack([np.ones(len(x)), x]); co = np.linalg.lstsq(A, y, rcond=None)[0]; rs = y - A @ co
    sse = math.sqrt(float(rs @ rs)/(len(x) - 2)*np.linalg.inv(A.T @ A)[1, 1])
    side = [(r['share_pred'] - 0.5)*(r['share'] - 0.5) > 0 for r in d0 if abs(r['share_pred'] - 0.5) >= 0.1]
    res['rules'] = dict(n=len(S), mean_B=mean, se=se, rms_B=rB, rms_217=rO, share_slope=float(co[1]), share_slope_se=sse, side=[int(np.sum(side)), len(side)])
    ok('R1 own', abs(mean) <= max(3*se, 0.10), 'pooled ln(measured/law B) %+.3f +- %.3f on %d objects in scope' % (mean, se, len(S)))
    ok('R2 own', rB < rO, 'rms about law B %.3f, about the law of round 217 %.3f' % (rB, rO))
    ok('R5 own', abs(co[1] - 1) <= max(3*sse, 0.35), 'share slope %.3f +- %.3f on %d objects' % (co[1], sse, len(d0)))
    ok('R6 own', np.sum(side) >= 0.8*len(side), 'side %d of %d' % (np.sum(side), len(side)))
    main_r = json.load(open(frun))
    ok('agreement with the run', abs(mean - main_r['pooled']['B']['mean']) < 0.005 and abs(rB - main_r['pooled']['B']['rms']) < 0.005 and abs(co[1] - main_r['share_fit']['slope']) < 0.01,
       'run file: mean %+.3f, rms %.3f, slope %.3f' % (main_r['pooled']['B']['mean'], main_r['pooled']['B']['rms'], main_r['share_fit']['slope']))
    res['seconds'] = time.time() - t0; res['fails'] = FAILS
    json.dump(res, open(os.path.join(DATA, 'r224_check.json'), 'w'), indent=1)
    print('seconds %.0f' % res['seconds'])
    if FAILS: print('CHECK FAIL:', FAILS); sys.exit(1)
    print('CHECK PASS')

if __name__ == '__main__':
    if len(sys.argv) < 4: usage('needs <scratch> <r206dir> <r217dir>')
    main(*sys.argv[1:4])
