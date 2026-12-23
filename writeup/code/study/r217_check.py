#!/usr/bin/env python3
"""Round 217, independent check.  Shares no function with r217.py (it reads r217.py's grids and JSON only).

 (i)   kappa of every registered object from a plain prime sum (own sieve, p <= 1e6, k <= 8) against the
       registered closed-form values (5e-4 absolute);
 (ii)  L(1/2 + it, chi) by mpmath (Hurwitz zeta) on [300, 330], step 0.05, q = 7 and q = 13, against the grids;
 (iii) every count recomputed with another extremum finder: cubic spline of Z, root of Z' + g Z by bisection
       (no finite differences), perturbation read from its own spline at t_c + D;
 (iv)  c_gen from its own Laurent coefficients, the fit and rules R1-R3 from its own counts.

Usage: r217_check.py <scratch with grid217_q7_5000.npz, grid217_q13_4700.npz> <r206dir with grid_8000_0.025.npz> [--no-mpmath]
Output: writeup/data/study/r217_check.json.  Ends in PASS/FAIL lines; exit status 1 on any failure, 2 on usage."""
import sys, os, json, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', '..', 'data', 'study')
EPS = [0.0132, 0.0181, 0.0247, 0.0339, 0.0464]
G0 = {5: 2, 7: 3, 13: 2}
TOP = {5: 8000, 7: 5000, 13: 4700}
STEP = 0.025
OKALL = True

def line(name, cond, txt):
    global OKALL
    OKALL = OKALL and bool(cond)
    print('%s %s  %s' % (name, 'PASS' if cond else 'FAIL', txt), flush=True)

def char(q, k, n):
    """chi_k(n) through the discrete logarithm"""
    idx = {pow(G0[q], j, q): j for j in range(q - 1)}
    n = np.asarray(n) % q
    out = np.zeros(n.shape, dtype=complex)
    for r, j in idx.items():
        out[n == r] = np.exp(2j*math.pi*j*k/(q - 1))
    return out

def par(q, k): return k % 2          # chi_k(-1) = (-1)^k: -1 = g^((q-1)/2)

def parse(name):
    """(q_b, k_b, q_p, k_p, D, kind) of the first replica, from the object's name"""
    w = name.replace('=', ' ').split()
    if name.startswith('family'):
        q, k = int(w[2]), int(w[4]); return q, k, q, q - 1 - k, 0.0, 'family'
    if name.startswith('shift'):
        q = int(w[2]); D = float(w[-1]); return q, 1, q, 1, D, 'shift'
    k7 = int(w[9]); D = float(w[11]) if name.startswith('control') else 0.0
    return 5, 1, 7, k7, D, ('control' if name.startswith('control') else 'cross')

def replicas(name):
    qb, kb, qp, kp, D, kind = parse(name)
    if kind == 'family': return [(qb, kb, qp, kp, 0.0), (qb, kp, qp, kb, 0.0)]
    if kind == 'shift': return [(qb, 1, qb, 1, D), (qb, 1, qb, 1, -D), (qb, qb - 2, qb, qb - 2, D), (qb, qb - 2, qb, qb - 2, -D)]
    return [(5, 1, 7, kp, D), (5, 3, 7, 6 - kp, -D)]

def kappa_sum(pr, qb, kb, qp, kp, D, K=8):
    z = char(qb, kb, pr)*np.conj(char(qp, kp, pr))*np.exp(1j*D*np.log(pr))/pr
    return 0.5*sum(float(np.sum(z**k).real)/(k*k) for k in range(1, K + 1))

def lprime(t, q, a):
    from scipy.special import digamma
    return 0.5*math.log(q/math.pi) + 0.5*digamma(0.25 + 0.5*a + 0.5j*np.asarray(t, dtype=float)).real

def gf(t, a):
    from scipy.special import digamma
    return -0.5*digamma(0.25 + 0.5*a + 0.5j*np.asarray(t, dtype=float)).imag

_LAU = {}
def laurent(q):
    """c_-1, c_0, ..., c_4 of zeta(1+s)(1 - q^(-1-s)) from values on a circle (mpmath zeta, FFT)"""
    if q not in _LAU:
        import mpmath as mp
        n = 64; rad = 0.6
        s = [rad*complex(math.cos(2*math.pi*j/n), math.sin(2*math.pi*j/n)) for j in range(n)]
        f = np.array([complex(mp.zeta(1 + x))*(1 - q**(-1 - x))*x for x in s])     # s F(s) is analytic
        co = np.fft.fft(f)/n
        _LAU[q] = [float((co[j]/rad**j).real) for j in range(6)]
    return _LAU[q]

def Mk(q, k, l):
    c = laurent(q)
    return 2*math.factorial(k)*sum(c[j + 1]*l**(k - j)/math.factorial(k - j) for j in range(-1, k + 1))

def absmom(p): return 2**(p/2)*math.gamma((p + 1)/2)/math.sqrt(math.pi)

def cgen(q, a, lo, hi):
    l = lprime(np.linspace(lo, hi, 2001), q, a)
    M = [float(np.mean(Mk(q, j, l))) for j in range(5)]
    lm = float(l.mean())
    return (math.pi**2/9)*(lm/math.pi)**3*8**1.5*(M[0]/(M[4] - M[2]**2/M[0]))**0.75*absmom(2.5)*absmom(1.5)/(2*absmom(4))

def M0(q, t, a):
    c = laurent(q); return 2*c[0]*lprime(t, q, a) + 2*c[1]

class Data:
    def __init__(self, scratch, r206dir):
        from scipy.interpolate import CubicSpline
        self.CS = CubicSpline; self.t = {}; self.Z = {}; self.sp = {}
        d = np.load(os.path.join(r206dir, 'grid_8000_0.025.npz')); self.t[5] = d['t']; self.Z[(5, 1)] = d['z1']; self.Z[(5, 3)] = d['z2']
        for q in (7, 13):
            d = np.load(os.path.join(scratch, 'grid217_q%d_%d.npz' % (q, TOP[q]))); self.t[q] = d['t']
            for j, k in enumerate(d['ks']): self.Z[(q, int(k))] = d['z'][:, j].copy()
    def spline(self, q, k):
        if (q, k) not in self.sp:
            if len(self.sp) > 6: self.sp.clear()
            self.sp[(q, k)] = self.CS(self.t[q], self.Z[(q, k)])
        return self.sp[(q, k)]

def lost_counts(Dt, rep):
    """own extremum finder for one replica: counts (both signs, plus, minus) at the five eps and the number of extrema"""
    qb, kb, qp, kp, D = rep
    S = Dt.spline(qb, kb); a = par(qb, kb); t = Dt.t[qb]
    Tc = min(TOP[qb], TOP[qp])
    lo = max(14.0, -D + 4*STEP if D < 0 else 0.0); hi = (Tc - D if D >= 0 else Tc) - 1.0
    m = (t >= lo - 1) & (t <= hi + 1); tt = t[m]
    f = S(tt, 1) + gf(tt, a)*S(tt)
    i = np.nonzero(f[:-1]*f[1:] < 0)[0]
    A = tt[i].copy(); B = tt[i + 1].copy(); fa = f[i].copy()
    for _ in range(36):
        mid = 0.5*(A + B); fm = S(mid, 1) + gf(mid, a)*S(mid)
        left = fa*fm <= 0
        B = np.where(left, mid, B); A = np.where(left, A, mid); fa = np.where(left, fa, fm)
    tc = 0.5*(A + B); tc = tc[(tc >= lo) & (tc < hi)]
    v = S(tc); z = Dt.spline(qp, kp)(tc + D)
    if qb != qp: z = z*np.sqrt(M0(qb, tc, a)/M0(qp, tc + D, par(qp, kp)))
    ec = np.abs(v/z); plus = z*v < 0
    return (np.array([[np.sum(ec < e), np.sum((ec < e) & plus), np.sum((ec < e) & ~plus)] for e in EPS]), len(tc))

def est(kc, n):
    kc = np.asarray(kc, dtype=float); e15 = np.array(EPS)**1.5; q = kc >= 30
    if q.sum() >= 3: return float(np.median(kc[q]/(2*n*e15[q])))
    if kc.sum() >= 30: return float(kc.sum()/(2*n*e15.sum()))
    return None

def main():
    if len(sys.argv) < 3 or sys.argv[1].startswith('-'):
        print('ERROR: missing argument'); print('Usage:' + __doc__.split('Usage:')[1]); sys.exit(2)
    scratch, r206dir = sys.argv[1], sys.argv[2]
    t0 = time.time(); out = {}
    run = json.load(open(os.path.join(DATA, 'r217_run.json'))); rows = run['rows']
    # (i) kappa
    N = 1000000; sv = np.ones(N + 1, dtype=bool); sv[:2] = False
    for i in range(2, 1001):
        if sv[i]: sv[i*i::i] = False
    pr = np.nonzero(sv)[0].astype(float)
    kap = {}; worst = 0.0; wname = ''
    for r in rows:
        ks = [kappa_sum(pr, *rep) for rep in replicas(r['name'])]
        kap[r['name']] = ks[0]
        d = max(abs(k - r['kappa']) for k in ks)
        if d > worst: worst, wname = d, r['name']
    out['kappa'] = {'max_abs_diff': worst, 'at': wname, 'values': kap}
    line('C1', worst <= 5e-4, 'kappa by a plain prime sum (p <= 1e6, k <= 8), all replicas of %d objects: max |diff| %.1e (%s)' % (len(rows), worst, wname))
    Dt = Data(scratch, r206dir)
    # (ii) mpmath on [300, 330]
    if '--no-mpmath' not in sys.argv:
        import mpmath as mp
        mp.mp.dps = 20
        ts = np.arange(300.0, 330.0001, 0.05); res = {}
        for q in (7, 13):
            ks = sorted(k for (qq, k) in Dt.Z if qq == q)
            tab = {k: char(q, k, np.arange(q)) for k in ks}
            tau = {k: sum(tab[k][n]*np.exp(2j*math.pi*n/q) for n in range(q)) for k in ks}
            W = {k: tau[k]/((1j)**par(q, k)*math.sqrt(q)) for k in ks}
            Zm = {k: np.empty(len(ts)) for k in ks}; im = 0.0
            for j, tv in enumerate(ts):
                s = mp.mpc(0.5, tv)
                hz = [complex(mp.zeta(s, mp.mpf(a_)/q)) for a_ in range(1, q)]
                qs = complex(mp.mpf(q)**(-s))
                for k in ks:
                    Lv = qs*sum(tab[k][a_]*hz[a_ - 1] for a_ in range(1, q))
                    th = 0.5*tv*math.log(q/math.pi) + float(mp.im(mp.loggamma(mp.mpc(0.25 + 0.5*par(q, k), 0.5*tv))))
                    zv = np.exp(1j*th)*Lv/np.sqrt(W[k]); im = max(im, abs(zv.imag)); Zm[k][j] = zv.real
            idx = np.round(ts/STEP).astype(int) - 1
            d = max(float(np.abs(Zm[k] - Dt.Z[(q, k)][idx]).max()) for k in ks)
            res[q] = {'max_diff': d, 'max_imag': im, 'points': len(ts), 'characters': ks}
            line('C2 q=%d' % q, d < 1e-9 and im < 1e-9, 'mpmath on [300, 330], %d points, %d characters: max |Z_mpmath - Z_grid| %.1e, max imaginary part %.1e' % (len(ts), len(ks), d, im))
        out['mpmath'] = res
    # (iii) counts
    mine = []; nbad = 0; worstc = 0; total = 0; dn = 0
    for r in rows:
        K = np.zeros((5, 3)); n = 0
        for rep in replicas(r['name']):
            k_, n_ = lost_counts(Dt, rep); K += k_; n += n_
        ref = np.array([r['counts'], r['counts_plus'], r['counts_minus']]).T
        diff = np.abs(K - ref); tol = np.maximum(2, 0.02*ref)
        bad = int(np.sum(diff > tol)); nbad += bad; worstc = max(worstc, int(diff.max())); total += int(K[:, 0].sum()); dn = max(dn, abs(n - r['n_extrema']))
        c = est(K[:, 0], n)
        mine.append({'name': r['name'], 'n_extrema': n, 'counts': K[:, 0].astype(int).tolist(), 'counts_plus': K[:, 1].astype(int).tolist(), 'counts_minus': K[:, 2].astype(int).tolist(), 'c': c,
                     'c_r217': r['c'], 'max_count_diff': int(diff.max())})
    out['counts'] = mine
    line('C3', nbad == 0, 'counts of %d objects x 5 eps x 3 (both, plus, minus) by the spline finder: %d outside max(2, 2 %%); largest difference %d pair(s); extrema differ by at most %d; %d lost pairs in all' % (
        len(rows), nbad, worstc, dn, total))
    dc = max(abs(math.log(m['c']/m['c_r217'])) for m in mine if m['c'] and m['c_r217'])
    line('C4', dc < 0.03, 'constants c from own counts against r217.py: max |ln ratio| %.4f' % dc)
    # (iv) c_gen, fit, R1-R3
    cg = {}; dg = 0.0
    for r in rows:
        qb, kb, qp, kp, D, kind = parse(r['name'])
        cg[r['name']] = cgen(qb, par(qb, kb), 14.0, min(TOP[qb], TOP[qp]) - abs(D)); dg = max(dg, abs(cg[r['name']]/r['c_gen'] - 1))
    line('C5', dg < 2e-3, 'c_gen from own Laurent coefficients: max relative difference %.1e' % dg)
    P = [(m, kap[m['name']], cg[m['name']]) for m in mine if m['name'].startswith(('family', 'shift')) and m['c']]
    x = np.array([p[1] for p in P]); y = np.log([p[0]['c']/p[2] for p in P])
    A = np.column_stack([np.ones(len(x)), x]); co = np.linalg.lstsq(A, y, rcond=None)[0]; rr = y - A @ co
    se = np.sqrt(np.diag(float(rr @ rr)/(len(x) - 2)*np.linalg.inv(A.T @ A)))
    n15 = int(np.sum(np.abs(y + 2.25*x) <= math.log(1.5)))
    fp = run['fit_primary']
    out['fit'] = {'n': len(x), 'slope': float(co[1]), 'slope_se': float(se[1]), 'intercept': float(co[0]), 'intercept_se': float(se[0]), 'within_1.5': n15,
                  'corr': float(np.corrcoef(x, y)[0, 1])}
    print('own fit on %d objects: slope %.3f +- %.3f, intercept %+.3f +- %.3f, corr %.3f, %d within a factor 1.5 (r217.py: %.3f +- %.3f, %+.3f +- %.3f)' % (
        len(x), co[1], se[1], co[0], se[0], out['fit']['corr'], n15, fp['slope'], fp['slope_se'], fp['intercept'], fp['intercept_se']))
    line('C6', abs(co[1] - fp['slope']) < 0.03 and abs(co[0] - fp['intercept']) < 0.02, 'fit agrees with r217.py (slope to 0.03, intercept to 0.02)')
    R1 = len(x) >= 8 and abs(co[1] + 2.25) <= max(3*se[1], 0.45); R2 = abs(co[0]) <= max(3*se[0], 0.15); R3 = n15 >= 0.75*len(x)
    line('C7', (R1, R2, R3) == (run['rules']['R1'], run['rules']['R2'], run['rules']['R3']), 'R1 %s R2 %s R3 %s from own counts, kappa and c_gen (r217.py: %s %s %s)' % (
        R1, R2, R3, run['rules']['R1'], run['rules']['R2'], run['rules']['R3']))
    out['seconds'] = time.time() - t0; out['all_pass'] = OKALL
    json.dump(out, open(os.path.join(DATA, 'r217_check.json'), 'w'), indent=1)
    print('CHECK', 'PASS' if OKALL else 'FAIL', '(%.0f s)' % out['seconds'])
    sys.exit(0 if OKALL else 1)

if __name__ == '__main__':
    main()
