#!/usr/bin/env python3
"""Round 228b: the first-order law of round 228 with the exact Euler factor in the tilt, on fresh zeta windows.

Round 228 registered ln K_L = ln K_CUE(2l) + 9 c(q)/(8 l) with c from the covariance of the two slow prime fields
(Gaussian tilt); the rule on that statement failed at 1e8.  The exact tilt of the density deficit eps under the
weight e^(-3X/2) = prod_p |1 - z_p|^(3/2) is, prime by prime (z = chi(p) p^(-1/2 - it), x = 1/p),
    E[Re(z/(1-z)) |1-z|^(3/2)] / E|1-z|^(3/2) = -(3/4) tau_p,   tau_p = x 2F1(1/4,1/4;2;x)/2F1(-3/4,-3/4;1;x),
(from Re z/(1-z) = r d/dr(-ln|1-z|), r = |z|), against -(3/4)(-ln(1-x)) in the Gaussian form.  So
    ln K_L = ln K_CUE(2l) + 9 ct(q)/(8 l) + O(1/l^2),   ct(q) = lim_X [ sum_{p <= X, p not | q} ln p tau_p - ln X ].

Usage: r228b.py theory                 constants, checks, predictions -> r228b_theory.json  (ends in PASS/FAIL)
       r228b.py grid <scratch> <object>   Riemann-Siegel grid (zeta_d zeta_e zeta_f)
       r228b.py run <scratch>          measurement and rules -> r228b_run.json
Uses r228.py (unchanged) for the grid, the extrema, the block bootstrap and the pair-correlation formula."""
import sys, os, json, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r228 as M
R = M.R; DATA = M.DATA
OBJ = {'zeta_f': dict(q=1, kind='rs', T0=1.0e5, L=32450.0, h=0.02, tol=2.0e-4),
       'zeta_d': dict(q=1, kind='rs', T0=1.0e7, L=13200.0, h=0.0135, tol=2.0e-4),
       'zeta_e': dict(q=1, kind='rs', T0=1.0e9, L=3994.0, h=0.0105, tol=2.0e-4)}
ORDER = ['zeta_f', 'zeta_d', 'zeta_e']

def usage(msg=''):
    if msg: print('ERROR:', msg)
    print('Usage:' + __doc__.split('Usage:')[1]); sys.exit(2)

def tau(p):
    from scipy.special import hyp2f1
    x = 1.0/np.asarray(p, dtype=float)
    return x*hyp2f1(0.25, 0.25, 2.0, x)/hyp2f1(-0.75, -0.75, 1.0, x)

_CT = None
def ct(q):
    """ct(q) = -gamma - sum_p ln p/(p(p-1)) + sum_p ln p (tau_p - 1/p) - sum_{p | q} ln p tau_p   (primes to 2e6; the
    tail of the two sums is below 2e-6)"""
    global _CT
    if _CT is None:
        p = R.primes(2000000).astype(float)
        _CT = -np.euler_gamma - float(np.sum(np.log(p)/(p*(p - 1)))) + float(np.sum(np.log(p)*(tau(p) - 1/p)))
    return _CT - sum(math.log(p)*float(tau(p)) for p in M.pdiv(q))

def pred(q, lo, hi, n=4001):
    t = np.linspace(lo, hi, n); l = R.ell(t, q, 0); w = l/l.sum(); c = M.cq(q); c2 = ct(q)
    wp = M.window_pred(q, 0, lo, hi)
    wp.update(ct=c2, K_first_exact=float(np.sum(w*M.Kint(2*l)*np.exp(9*c2/(8*l)))), K_Ntilde=float(np.sum(w*M.Kint(2*l/(1 - 2*c2)))))
    return wp

def theory():
    ok = True; res = {'objects': {}}
    th = np.linspace(0, 2*np.pi, 20000, endpoint=False)
    for p in (2, 3, 7):
        z = p**-0.5*np.exp(1j*th); T = float(np.mean((z/(1 - z)).real*np.abs(1 - z)**1.5)/np.mean(np.abs(1 - z)**1.5))
        good = abs(T + 0.75*float(tau(p))) < 1e-10; ok &= good
        print('tilt at p = %d: quadrature %.10f, -(3/4) tau_p %.10f, Gaussian form %.6f  %s' % (p, T, -0.75*float(tau(p)), 0.75*math.log1p(-1/p), 'ok' if good else 'BAD'))
    pr = R.primes(1000000).astype(float); d = float(np.sum(np.log(pr)*tau(pr))) - math.log(1e6)
    good = abs(d - ct(1)) < 1.5e-3; ok &= good
    print('ct(1) = %.5f; direct sum to 1e6 minus ln 1e6: %.5f  %s;  c(1) of round 228 (Gaussian) %.5f' % (ct(1), d, 'ok' if good else 'BAD', M.cq(1)))
    res['ct'] = {str(q): ct(q) for q in (1, 3, 5, 7, 11, 12, 13, 17)}; res['tau'] = {str(p): float(tau(p)) for p in (2, 3, 5, 7)}
    print('ct(q):', {k: round(v, 4) for k, v in res['ct'].items()})
    for nm in ORDER:
        o = OBJ[nm]; lo, hi = o['T0'] + 0.5, o['T0'] + o['L'] - 1; wp = pred(1, lo, hi); res['objects'][nm] = wp
        print('%-7s window %g + [0.5, %g] zeros %.0f l %.3f | first order exact %.4f  first order Gaussian %.4f  K(N*) %.4f  K(N~) %.4f  K(2l) %.4f | a(0) %.3f a(<0.35) %.3f rho %.3f' % (
            nm, o['T0'], o['L'] - 1, wp['zeros'], wp['l'], wp['K_first_exact'], wp['K_first'], wp['K_star'], wp['K_Ntilde'], wp['K_0'], wp['a_formula'], wp['a35'], wp['rho']))
    json.dump(res, open(os.path.join(DATA, 'r228b_theory.json'), 'w'), indent=1, sort_keys=True)
    print('THEORY', 'PASS' if ok else 'FAIL'); sys.exit(0 if ok else 1)

def build(scratch, name):
    if name not in OBJ: usage('unknown object ' + name)
    M.OBJ[name] = OBJ[name]; M.build(scratch, name)

def run(scratch):
    t0 = time.time(); th = json.load(open(os.path.join(DATA, 'r228b_theory.json')))['objects']; rng = np.random.default_rng(M.SEED); rows = {}
    for nm in ORDER:
        o = OBJ[nm]; fn = os.path.join(scratch, 'grid228_%s.npz' % nm)
        if not os.path.exists(fn): usage('missing %s (run mode grid)' % fn)
        d = np.load(fn); s = M.single(d['t'], d['z'][:, 0], o['h'], 1, 0, 0.5, float(d['T0']))
        b, info = M.block_sums(s, 1, 0, float(d['T0'])); full, sd = M.boot(b, rng); p = th[nm]; Kh = full['Pa35']*p['rho']
        rows[nm] = dict(**{k: float(v) for k, v in full.items()}, sd=sd, pred=p, Khat=float(Kh), bad=info['bad'],
                        yE=math.log(Kh/p['K_first_exact']), yG=math.log(Kh/p['K_first']), yS=math.log(Kh/p['K_star']), yT=math.log(Kh/p['K_Ntilde']), y0=math.log(Kh/p['K_0']),
                        slope=p['l']*math.log(Kh/p['K_0']), ya=math.log(full['a35']/p['a35']))
        r = rows[nm]
        print('%-7s zeros %6d l %.3f | Khat %.4f (sd ln %.3f; %d pairs) | first order exact %.4f ln %+.3f | Gaussian %.4f ln %+.3f | K(N*) ln %+.3f | K(N~) ln %+.3f | K(2l) ln %+.3f, times l %+.3f' % (
            nm, full['zeros'], full['l'], Kh, sd['Pa35'], full['pairs'], p['K_first_exact'], r['yE'], p['K_first'], r['yG'], r['yS'], r['yT'], r['y0'], r['slope']))
        print('        a(<0.35) %.3f predicted %.3f ln %+.3f (sd %.3f) | P %.3f | K(x = 0.0175, 0.035, 0.07, 0.14) %.4f %.4f %.4f %.4f | wrong-side extrema %d' % (
            full['a35'], p['a35'], r['ya'], sd['a35'], full['P'], full['K0.0175'], full['K0.035'], full['K'], full['K0.14'], r['bad']), flush=True)
    def pool(key):
        y = np.array([rows[n][key] for n in ORDER]); w = 1/np.array([rows[n]['sd']['Pa35'] for n in ORDER])**2
        return float(np.sum(w*y)/w.sum()), float(1/math.sqrt(w.sum()))
    rules = {}
    def rule(nm, cond, txt):
        rules[nm] = dict(passed=bool(cond), text=txt); print('%-4s %s  %s' % (nm, 'pass' if cond else 'FAIL', txt))
    m, se = pool('yE'); rule('S1', abs(m) <= 0.08, 'pooled ln Khat/[K(2l) e^{9 ct/8l}] = %+.4f +- %.4f (bound 0.08)' % (m, se))
    mg, _ = pool('yG'); rule('S2', mg < -0.08, 'Gaussian first-order law of round 228 rejected: pooled ln = %+.4f (must be below -0.08)' % mg)
    w = 1/np.array([rows[n]['sd']['Pa35']*rows[n]['pred']['l'] for n in ORDER])**2; sl = float(np.sum(w*[rows[n]['slope'] for n in ORDER])/w.sum()); sse = float(1/math.sqrt(w.sum()))
    rule('S3', -2.3 <= sl <= -1.5, 'l ln(Khat/K(2l)) pooled = %+.3f +- %.3f (interval [-2.3, -1.5]; exact tilt 9 ct/8 = %+.3f, Gaussian %+.3f)' % (sl, sse, 9*ct(1)/8, 9*M.cq(1)/8))
    rule('S4', all(abs(rows[n]['yE']) <= max(3*rows[n]['sd']['Pa35'], 0.10) for n in ORDER), 'each object within max(3 sd, 0.10): %s' % ', '.join('%+.3f' % rows[n]['yE'] for n in ORDER))
    json.dump({'rows': rows, 'rules': rules, 'seconds': time.time() - t0}, open(os.path.join(DATA, 'r228b_run.json'), 'w'), indent=1)
    print('rules passed: %d of %d' % (sum(r['passed'] for r in rules.values()), len(rules)))

if __name__ == '__main__':
    if len(sys.argv) < 2: usage('mode missing')
    m = sys.argv[1]; a = sys.argv[2:]
    if m == 'theory' and not a: theory()
    elif m == 'grid' and len(a) == 2: build(*a)
    elif m == 'run' and len(a) == 1: run(a[0])
    else: usage('bad arguments')
