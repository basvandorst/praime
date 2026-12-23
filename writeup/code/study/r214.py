#!/usr/bin/env python3
"""Round 214: the sign asymmetry of the fragility law (round 206) derived, and the boundary time
Lambda(theta; T) of the heat flow as a function of the defect (round 208's open point).

Family Z_theta(t) = cos(theta) Z_1(t) + sin(theta) Z_2(t), Z_2(t) = Z_1(-t), chi mod 5, eps = tan(theta).
Registered in writeup/data/study/preregister/round214.txt.  Note: notes/ASYMMETRY_22DEC.md.

Usage: r214.py theory                 no data: covariance constants, conditional correlation, predicted ratios
       r214.py cov  <grid dir>        second moments on the grid of r206.py against the formulas
       r214.py asym <grid dir>        first-order counts per sign and height band, bootstrap, control
       r214.py lam  <grid dir> [T]    Lambda(theta; T): local-model envelope and off-line zeros by Newton
       r214.py heat <grid dir>        return times by the exact heat flow of r208.py
<grid dir> holds grid_8000_0.025.npz (r206.py builds it).  Output: writeup/data/study/r214_<mode>.json."""
import sys, os, json, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', '..', 'data', 'study')
sys.path.insert(0, HERE)
KAPPA = (math.sqrt(10 - 2*math.sqrt(5)) - 2)/(math.sqrt(5) - 1)
ALPHA = math.atan(KAPPA)
BANDS = [(14.0, 1000.0), (1000.0, 2000.0), (2000.0, 4000.0), (4000.0, 8000.0)]
BANDS10 = [50.0*160**(k/10) for k in range(11)]
EPS12 = [0.002*500**(k/11) for k in range(12)]

# ------------------------------------------------------------------ theory
def series_constants(K=6):
    """c_j, j = -1 .. K: Laurent coefficients of zeta(1+s)(1 - 5^(-1-s)); d_j, j = 0 .. K: Taylor
    coefficients of L(1+s, (./5))."""
    import mpmath as mp
    mp.mp.dps = 30
    zl = [mp.mpf(1)] + [(-1)**n*mp.stieltjes(n)/mp.factorial(n) for n in range(K + 2)]      # s^-1, s^0, ...
    el = [1 - mp.mpf(1)/5] + [-(mp.mpf(1)/5)*(-mp.log(5))**n/mp.factorial(n) for n in range(1, K + 3)]
    c = [sum(zl[i]*el[n - i] for i in range(n + 1)) for n in range(K + 2)]                  # c[n] is c_{n-1}
    chi2 = [0, 1, -1, -1, 1]
    d = mp.taylor(lambda s: mp.dirichlet(1 + s, chi2), 0, K)
    return [float(x) for x in c], [float(x) for x in d]

_C, _D = None, None
def M(k, l):
    """M_k = 2 sum_{n <= N, 5 !| n} (l - ln n)^k / n, l = ln N   (residue of F(s) e^{sl} / s^(k+1))."""
    global _C, _D
    if _C is None: _C, _D = series_constants()
    return 2*math.factorial(k)*sum(_C[j + 1]*l**(k - j)/math.factorial(k - j) for j in range(-1, k + 1))
def m(k, l):
    """m_k = sum_n (n/5) (l - ln n)^k / n."""
    global _C, _D
    if _C is None: _C, _D = series_constants()
    return math.factorial(k)*sum(_D[j]*l**(k - j)/math.factorial(k - j) for j in range(0, k + 1))

def ell(t):
    """vartheta'(t) = (1/2) ln(5/pi) + (1/2) Re psi(3/4 + it/2)"""
    from scipy.special import digamma
    return 0.5*math.log(5/math.pi) + 0.5*np.real(digamma(0.75 + 0.5j*np.asarray(t, dtype=float)))

def cov6(l=None, mom=None):
    """Covariance of (Z1, Z1', Z1'', Z2, Z2', Z2'') at frequency scale l (diagonal terms of the approximate
    functional equation); mom = (M_0..M_4, m_0..m_4) overrides (band means)."""
    if mom is None: mom = ([M(k, l) for k in range(5)], [m(k, l) for k in range(5)])
    Mk, mk = mom[0], mom[1]
    e = complex(math.cos(2*ALPHA), -math.sin(2*ALPHA))
    S = np.zeros((6, 6))
    for a in range(3):
        for b in range(3):
            w = (1j)**a*(-1j)**b
            S[a, b] = S[3 + a, 3 + b] = w.real*Mk[a + b]
            S[a, 3 + b] = 2*(w*e).real*mk[a + b]
            S[3 + b, a] = S[a, 3 + b]
    return S

def conditional(S):
    """law of (Z1'', Z2, Z2', Z2'') given Z1 = Z1' = 0"""
    A = S[:2, :2]; B = S[:2, 2:]; C = S[2:, 2:]
    return C - B.T @ np.linalg.solve(A, B)

def J(a, b, r, n=1601, L=8.0):
    """E |x|^a |y|^b 1{xy > 0} and 1{xy < 0}, (x, y) standard normal with correlation r (trapezoid)."""
    x = np.linspace(-L, L, n); z = np.linspace(-L, L, n)
    dx = x[1] - x[0]
    wx = np.exp(-x*x/2)/math.sqrt(2*math.pi)*dx
    X, Zz = np.meshgrid(x, z, indexing='ij')
    Y = r*X + math.sqrt(1 - r*r)*Zz
    f = np.abs(X)**a*np.abs(Y)**b*wx[:, None]*wx[None, :]
    return float(f[X*Y > 0].sum()), float(f[X*Y < 0].sum())

def absmom(p):
    return 2**(p/2)*math.gamma((p + 1)/2)/math.sqrt(math.pi)

def model(l=None, mom=None, k=4):
    """Palm-k model at a close pair: law of (c, Z2) = |c|^k x Gaussian given Z1 = Z1' = 0.
    Returns r, sd(c), sd(Z2), c_plus, c_minus (pairs per zero / eps^1.5), ratio, P(sign Z2 = sign v)."""
    S = conditional(cov6(l, mom))
    sc, s2 = math.sqrt(S[0, 0]), math.sqrt(S[1, 1]); r = S[0, 1]/(sc*s2)
    jp, jm = J(k - 1.5, 1.5, r)
    if l is None: l = mom[2]
    pref = (math.pi**2/9)*(l/math.pi)**3*8**1.5*(s2/sc)**1.5/absmom(k)
    q0, q1 = J(k, 0, r)       # same sign of (c, Z2) / opposite sign, weight |c|^k
    return dict(r=r, sd_c=sc, sd_Z2=s2, c_plus=pref*jp, c_minus=pref*jm, ratio=jm/jp, p_same_sign_v=q1/(q0 + q1),
                c_generic=pref*absmom(k - 1.5)*absmom(1.5)/2)

def band_moments(lo, hi):
    t = np.linspace(lo, hi, 4001); l = ell(t)
    Mk = [float(np.mean([M(k, x) for x in l])) for k in range(5)]
    mk = [float(np.mean([m(k, x) for x in l])) for k in range(5)]
    return Mk, mk, float(np.mean(l))

def tail_law(eps, Nz, l, u0, k=4):
    """Lambda in the many-pairs regime of the Palm-k model: number of pairs with return time > x is
    Nz (pi^2/9) (l/pi)^3 2^1.5 (k+1) A B(5/2, k-1/2) (4 eps u0)^(k+1) x^(1.5-(k+1)); solve for 1."""
    A = 2*absmom(k + 1)/((k + 1)*math.sqrt(2*math.pi)*absmom(k))
    Bf = math.gamma(2.5)*math.gamma(k - 0.5)/math.gamma(k + 2)
    Kc = (math.pi**2/9)*(l/math.pi)**3*2**1.5*(k + 1)*A*Bf
    return (Nz*Kc*(4*eps*u0)**(k + 1))**(1/(k - 0.5))

def theory():
    c, d = series_constants()
    out = {'alpha': ALPHA, 'c_laurent': c, 'd_taylor': d, 'E_Z1Z2': 2*math.cos(2*ALPHA)*d[0],
           'two_cos_2alpha': 2*math.cos(2*ALPHA), 'two_sin_2alpha': 2*math.sin(2*ALPHA)}
    print('alpha = %.6f  2cos2a = %.6f  2sin2a = %.6f' % (ALPHA, 2*math.cos(2*ALPHA), 2*math.sin(2*ALPHA)))
    print('c_j (j=-1..4):', ' '.join('%.6f' % x for x in c[:6]))
    print('d_j (j=0..4): ', ' '.join('%.6f' % x for x in d[:5]))
    print('E[Z1 Z2] = %.6f' % out['E_Z1Z2'])
    out['bands'] = []
    for lo, hi in BANDS + [(14.0, 8000.0)]:
        Mk, mk, lm = band_moments(lo, hi)
        row = {'lo': lo, 'hi': hi, 'l_mean': lm, 'M': Mk, 'm': mk}
        for k in (2, 4): row['palm%d' % k] = model(mom=(Mk, mk, lm), k=k)
        S = cov6(mom=(Mk, mk))
        row['corr_Z1dd_Z2'] = S[2, 3]/math.sqrt(S[2, 2]*S[3, 3]); row['corr_Z1_Z2'] = S[0, 3]/S[0, 0]
        row['cov'] = S.tolist()
        out['bands'].append(row)
        p4, p2 = row['palm4'], row['palm2']
        print('[%5.0f, %5.0f] l = %.3f  M0 = %.4f M2 = %.3f M4 = %.2f | E Z1\'Z2 = %.4f  E Z1\'\'Z2 = %.4f | r = %.4f '
              '| k=4: c+ %.3f c- %.3f ratio %.3f p %.3f gen %.3f | k=2: c+ %.3f c- %.3f ratio %.3f p %.3f gen %.3f' % (
              lo, hi, lm, Mk[0], Mk[2], Mk[4], S[1, 3], S[2, 3], p4['r'], p4['c_plus'], p4['c_minus'], p4['ratio'],
              p4['p_same_sign_v'], p4['c_generic'], p2['c_plus'], p2['c_minus'], p2['ratio'], p2['p_same_sign_v'], p2['c_generic']))
    out['bands10'] = []
    for lo, hi in zip(BANDS10[:-1], BANDS10[1:]):
        Mk, mk, lm = band_moments(lo, hi)
        out['bands10'].append({'lo': lo, 'hi': hi, 'l_mean': lm, 'r': model(mom=(Mk, mk, lm))['r']})
    print('r in 10 bands:', ' '.join('%.4f' % b['r'] for b in out['bands10']))
    print('r at l = 6, 10, 20, 50:', ' '.join('%.4f' % model(l=x)['r'] for x in (6, 10, 20, 50)),
          ' ratio k=4:', ' '.join('%.3f' % model(l=x)['ratio'] for x in (6, 10, 20, 50)))
    out['asymptotic'] = [{'l': x, **model(l=x)} for x in (6, 10, 20, 50)]
    # tail law at T = 1000 and 8000
    from scipy.special import loggamma
    out['tail'] = []
    for T in (1000.0, 8000.0):
        Nz = (0.5*T*math.log(5/math.pi) + loggamma(0.75 + 0.5j*T).imag)/math.pi
        Mk, mk, lm = band_moments(14.0, T)
        md = model(mom=(Mk, mk, lm)); u0 = md['sd_Z2']/md['sd_c']
        row = {'T': T, 'N': Nz, 'l_mean': lm, 'u0': u0,
               'k4': [tail_law(e, Nz, lm, u0, 4) for e in EPS12], 'k2': [tail_law(e, Nz, lm, u0, 2) for e in EPS12]}
        out['tail'].append(row)
        print('tail law T = %.0f N = %.1f u0 = %.4f\n  eps:' % (T, Nz, u0), ' '.join('%.4f' % e for e in EPS12),
              '\n  k=4:', ' '.join('%.4f' % x for x in row['k4']), '\n  k=2:', ' '.join('%.4f' % x for x in row['k2']))
    json.dump(out, open(os.path.join(DATA, 'r214_theory.json'), 'w'), indent=1)


# ------------------------------------------------------------------ data helpers
def lag(Z, i, x):
    """cubic Lagrange through the grid points i-1 .. i+2 at fraction x of the cell (i, i+1)"""
    return (-x*(x-1)*(x-2)/6*Z[i-1] + (x+1)*(x-1)*(x-2)/2*Z[i] - (x+1)*x*(x-2)/2*Z[i+1] + (x+1)*x*(x-1)/6*Z[i+2])

def at(Z, t, tc):
    h = t[1] - t[0]
    i = np.clip(np.floor((tc - t[0])/h).astype(int), 1, len(t) - 3)
    return lag(Z, i, (tc - t[i])/h)

def load(scratch):
    import r206
    t, z1, z2, _ = r206.grid(scratch, 8000, 0.025)
    return r206, t, z1, z2

def zeros_of(t, Z, dZ):
    """real zeros: sign changes, secant start, two Newton steps on the cubic interpolant"""
    h = t[1] - t[0]
    i = np.nonzero(Z[:-1]*Z[1:] < 0)[0]
    i = i[(i > 2) & (i < len(t) - 4)]
    x = t[i] + h*Z[i]/(Z[i] - Z[i+1])
    for _ in range(3):
        x = x - at(Z, t, x)/at(dZ, t, x)
    return x

def extrema(r206, t, base, pert, tmin=14.0):
    """extrema of the completed base function: tc, v, c and the perturbation's completed value, slope,
    curvature there; the flanking zeros' gap."""
    h = t[1] - t[0]
    g = r206.gfun(t)
    b1 = r206.deriv(base, h); b2 = r206.deriv(b1, h); p1 = r206.deriv(pert, h); p2 = r206.deriv(p1, h)
    tc, v, sg = r206.critical(t, base, b1 + g*base)
    gc = r206.gfun(tc)
    c = at(b2, t, tc) - gc*gc*v
    z = at(pert, t, tc); zp = at(p1, t, tc) + gc*z; c2 = at(p2, t, tc) + 2*gc*at(p1, t, tc) + gc*gc*z
    zr = zeros_of(t, base, b1)
    j = np.searchsorted(zr, tc)
    ok = (j > 0) & (j < len(zr)) & (tc >= tmin) & (tc < t[-1] - 1)
    gap = np.full(len(tc), np.nan); gap[ok] = zr[j[ok]] - zr[j[ok] - 1]
    lo = np.full(len(tc), np.nan); lo[ok] = zr[j[ok] - 1]
    return dict(tc=tc[ok], v=v[ok], c=c[ok], z=z[ok], zp=zp[ok], c2=c2[ok], gap=gap[ok], zlo=lo[ok], zeros=zr)

def blocks_se(x, nb=16):
    b = np.array([q.mean() for q in np.array_split(x, nb)])
    return float(b.std(ddof=1)/math.sqrt(nb))

# ------------------------------------------------------------------ cov
def cov_mode(scratch):
    r206, t, z1, z2 = load(scratch)
    h = t[1] - t[0]
    a1 = r206.deriv(z1, h); a2 = r206.deriv(a1, h); b1 = r206.deriv(z2, h)
    names = ['Z1^2', "Z1'^2", "Z1''^2", 'Z1 Z2', "Z1' Z2", "Z1'' Z2", "Z1' Z2'", "Z1 Z2'", 'Z2^2']
    prods = [z1*z1, a1*a1, a2*a2, z1*z2, a1*z2, a2*z2, a1*b1, z1*b1, z2*z2]
    idx = [(0, 0), (1, 1), (2, 2), (0, 3), (1, 3), (2, 3), (1, 4), (0, 4), (3, 3)]
    out = {'rows': [], 'bands10': []}
    for lo, hi in [(14.0, 8000.0)] + BANDS:
        msk = (t >= lo) & (t <= hi - 0.1)
        Mk, mk, lm = band_moments(lo, hi); S = cov6(mom=(Mk, mk))
        row = {'lo': lo, 'hi': hi, 'items': []}
        for nm, pr, (i, j) in zip(names, prods, idx):
            x = pr[msk]; mean = float(x.mean()); se = blocks_se(x)
            scale = math.sqrt(S[i, i]*S[j, j]); pred = S[i, j]
            row['items'].append({'name': nm, 'measured': mean, 'se': se, 'pred': pred, 'scale': scale,
                                 'pass': bool(abs(mean - pred) <= max(3*se, 0.03*scale))})
        out['rows'].append(row)
        print('[%5.0f, %5.0f]' % (lo, hi))
        for it in row['items']:
            print('   %-8s measured %10.4f +- %7.4f  formula %10.4f  diff/scale %+.4f  %s' % (
                it['name'], it['measured'], it['se'], it['pred'], (it['measured'] - it['pred'])/it['scale'], 'pass' if it['pass'] else 'FAIL'))
    out['RA1'] = bool(all(it['pass'] for it in out['rows'][0]['items'][:7]))
    # RA2: partial correlation in 10 bands
    def partial(msk):
        X = np.vstack([z1[msk], a1[msk], a2[msk], z2[msk]])
        C = X @ X.T/X.shape[1]
        A = C[:2, :2]; B = C[:2, 2:]; Cc = C[2:, 2:] - B.T @ np.linalg.solve(A, B)
        return Cc[0, 1]/math.sqrt(Cc[0, 0]*Cc[1, 1])
    xs, ys, ws = [], [], []
    for lo, hi in zip(BANDS10[:-1], BANDS10[1:]):
        ii = np.nonzero((t >= lo) & (t < hi))[0]
        r = partial(ii)
        jk = np.array([partial(np.concatenate([q for m_, q in enumerate(np.array_split(ii, 8)) if m_ != k_])) for k_ in range(8)])
        se = float(math.sqrt(7/8*np.sum((jk - jk.mean())**2)))
        Mk, mk, lm = band_moments(lo, hi); rp = model(mom=(Mk, mk, lm))['r']
        out['bands10'].append({'lo': lo, 'hi': hi, 'l': lm, 'r_hat': float(r), 'se': se, 'r_pred': rp})
        xs.append(rp); ys.append(r); ws.append(1/se**2)
        print('band [%7.1f, %7.1f] l = %.3f  r_hat = %+.4f +- %.4f  r_pred = %+.4f' % (lo, hi, lm, r, se, rp))
    xs, ys, ws = map(np.array, (xs, ys, ws))
    A = np.vstack([np.ones_like(xs), xs]).T
    Cm = np.linalg.inv(A.T @ (A*ws[:, None])); ab = Cm @ A.T @ (ws*ys)
    chi2 = float(np.sum(ws*(ys - A @ ab)**2))
    out['RA2'] = {'a': float(ab[0]), 'b': float(ab[1]), 'se_a': float(math.sqrt(Cm[0, 0])), 'se_b': float(math.sqrt(Cm[1, 1])),
                  'chi2': chi2, 'dof': 8, 'pass': bool(0.85 <= ab[1] <= 1.15 and abs(ab[0]) <= 0.04)}
    print('RA1', out['RA1'], ' RA2', out['RA2'])
    json.dump(out, open(os.path.join(DATA, 'r214_cov.json'), 'w'), indent=1)

# ------------------------------------------------------------------ asym
def asym_mode(scratch):
    r206, t, z1, z2 = load(scratch)
    h = t[1] - t[0]
    rng = np.random.default_rng(214)
    reps = [extrema(r206, t, z1, z2), extrema(r206, t, z2, z1)]
    out = {'n_extrema': [len(e['tc']) for e in reps], 'min_gap': [float(np.nanmin(e['gap'])) for e in reps]}
    print('extrema per replica', out['n_extrema'], 'smallest gaps', out['min_gap'], '(2 h = %.3f)' % (2*h))
    P = {k: np.concatenate([e[k] for e in reps]) for k in ('tc', 'v', 'c', 'z', 'gap')}
    assert np.all(P['v']*P['c'] < 0), 'an extremum of the base function on the wrong side'
    ec = np.abs(P['v']/P['z']); sgn = np.sign(P['z']*P['c'])
    Ntot = len(P['tc'])
    th = json.load(open(os.path.join(DATA, 'r214_theory.json')))
    pred = {(b['lo'], b['hi']): b for b in th['bands']}
    def ratio(msk, eps, nboot=400):
        ip = msk & (ec < eps) & (sgn > 0); im = msk & (ec < eps) & (sgn < 0)
        n = int(msk.sum()); kp, km = int(ip.sum()), int(im.sum())
        # bootstrap over extrema: multinomial counts of the three classes
        pr = np.array([kp, km, n - kp - km])/n
        bs = rng.multinomial(n, pr, size=nboot)
        lr = np.log(np.maximum(bs[:, 1], 0.5)/np.maximum(bs[:, 0], 0.5))
        return kp, km, n, float(np.std(lr))
    out['RA3'] = {}
    for eps in (0.2, 0.1, 0.05):
        cells = []
        for lo, hi in BANDS:
            cells.append([lo, hi])
        # merge upward until every cell has >= 30 of each sign
        k = 0
        while k < len(cells):
            lo, hi = cells[k]
            kp, km, n, se = ratio((P['tc'] >= lo) & (P['tc'] < hi), eps)
            if min(kp, km) < 30 and k + 1 < len(cells):
                cells[k] = [lo, cells[k+1][1]]; del cells[k+1]; continue
            k += 1
        rows = []
        for lo, hi in cells:
            kp, km, n, se = ratio((P['tc'] >= lo) & (P['tc'] < hi), eps)
            Mk, mk, lm = band_moments(lo, hi)
            p4 = model(mom=(Mk, mk, lm), k=4); p2 = model(mom=(Mk, mk, lm), k=2)
            R = km/max(kp, 0.5)
            rows.append({'lo': lo, 'hi': hi, 'N_plus': kp, 'N_minus': km, 'n_extrema': n, 'R': R, 'se_ln': se, 'R4': p4['ratio'], 'R2': p2['ratio'],
                         'pass4': bool(abs(math.log(R/p4['ratio'])) <= max(2.5*se, math.log(1.25))),
                         'pass2': bool(abs(math.log(R/p2['ratio'])) <= max(2.5*se, math.log(1.25))), 'enough': bool(min(kp, km) >= 30)})
            print('eps %.2f band [%5.0f, %5.0f]: N+ %4d N- %4d  R = %.2f (x/ %.3f)  Palm-4 %.2f %s  Palm-2 %.2f %s' % (
                eps, lo, hi, kp, km, R, math.exp(se), p4['ratio'], 'pass' if rows[-1]['pass4'] else 'FAIL', p2['ratio'], 'pass' if rows[-1]['pass2'] else 'FAIL'))
        kp, km, n, se = ratio(P['tc'] > 0, eps)
        out['RA3'][str(eps)] = {'bands': rows, 'all': {'N_plus': kp, 'N_minus': km, 'R': km/kp, 'se_ln': se}}
        print('eps %.2f all: N+ %d N- %d R = %.2f (x/ %.3f)' % (eps, kp, km, km/kp, math.exp(se)))
    b = out['RA3']['0.2']['bands']
    out['RA3_pass'] = bool(all(r['pass4'] for r in b)); out['RA4'] = bool(b[0]['R'] > b[-1]['R'])
    # RA5 constants
    eps5 = [0.0132, 0.0181, 0.0247, 0.0339, 0.0464]
    nsh = int(round(137.5/h))
    ctl = extrema(r206, t[:len(t) - nsh], z1[:len(t) - nsh], z1[nsh:])
    ecc = np.abs(ctl['v']/ctl['z'])
    rows = []
    for e in eps5:
        rows.append({'eps': e, 'c_plus': float(np.sum((ec < e) & (sgn > 0))/(Ntot*e**1.5)), 'c_minus': float(np.sum((ec < e) & (sgn < 0))/(Ntot*e**1.5)),
                     'n_plus': int(np.sum((ec < e) & (sgn > 0))), 'n_minus': int(np.sum((ec < e) & (sgn < 0))),
                     'c_control': float(np.sum(ecc < e)/(2*len(ecc)*e**1.5)), 'n_control': int(np.sum(ecc < e))})
        print('eps %.4f  c+ %.3f (%d)  c- %.3f (%d)  control per sign %.3f (%d)' % (e, rows[-1]['c_plus'], rows[-1]['n_plus'], rows[-1]['c_minus'], rows[-1]['n_minus'], rows[-1]['c_control'], rows[-1]['n_control']))
    med = {k: float(np.median([r[k] for r in rows])) for k in ('c_plus', 'c_minus', 'c_control')}
    pa = pred[(14.0, 8000.0)]['palm4']
    f = lambda x, y: bool(1/1.5 <= x/y <= 1.5)
    out['RA5'] = {'rows': rows, 'median': med, 'pred': {'c_plus': pa['c_plus'], 'c_minus': pa['c_minus'], 'c_control': pa['c_generic']},
                  'pass_plus': f(med['c_plus'], pa['c_plus']), 'pass_minus': f(med['c_minus'], pa['c_minus']), 'pass_control': f(med['c_control'], pa['c_generic'])}
    print('RA5 medians', med, 'Palm-4', out['RA5']['pred'], out['RA5']['pass_plus'], out['RA5']['pass_minus'], out['RA5']['pass_control'])
    # RA6 and diagnostics: the 5 % closest pairs
    l = ell(P['tc']); sn = P['gap']*l/math.pi
    q = np.quantile(sn, 0.05); cl = sn <= q
    same = (P['z']*P['v'] > 0)
    p = float(same[cl].mean()); se = math.sqrt(p*(1 - p)/cl.sum())
    Mc = np.array([M(4, x) - M(2, x)**2/M(0, x) for x in l[cl]])
    d1 = float(np.mean(P['c'][cl]**2/Mc))
    g15 = float(np.mean(np.abs(z2[(t > 14)])**1.5))
    w = np.abs(P['z'][cl])**1.5
    lc = ell(ctl['tc']); snc = ctl['gap']*lc/math.pi; clc = snc <= np.quantile(snc, 0.05)
    pc = float((ctl['z']*ctl['v'] > 0)[clc].mean())
    out['RA6'] = {'quantile_s': float(q), 'n': int(cl.sum()), 'p_same': p, 'se': se, 'palm4': 0.681, 'palm2': 0.638,
                  'pass': bool(abs(p - 0.681) <= max(2.5*se, 0.03)), 'control_p_same': pc, 'control_n': int(clc.sum()),
                  'p_same_all_extrema': float(same.mean())}
    out['D1'] = {'E_c2_over_sc2': d1, 'E_c2_over_sc2_all_extrema': float(np.mean(P['c']**2/np.array([M(4, x) - M(2, x)**2/M(0, x) for x in l[::7]]).mean())),
                 'E_c4_over_sc4': float(np.mean(P['c'][cl]**4/Mc**2))}
    out['D2'] = {'boost_abs_z_1.5': float(w.mean()/g15), 'share_same_sign': float(w[same[cl]].sum()/w.sum()),
                 'control_boost': float(np.mean(np.abs(ctl['z'][clc])**1.5)/np.mean(np.abs(z1[t > 14])**1.5)),
                 'boost_same': float(w[same[cl]].mean()/g15), 'boost_opposite': float(w[~same[cl]].mean()/g15),
                 'E_z2_over_var': float(np.mean(P['z'][cl]**2)/np.mean(z2[t > 14]**2))}
    # sign fraction and |z| by gap quantile (reported)
    qs = [0, 0.01, 0.05, 0.2, 0.5, 1.0]; out['by_gap'] = []
    for a, b_ in zip(qs[:-1], qs[1:]):
        mk_ = (sn > np.quantile(sn, a)) & (sn <= np.quantile(sn, b_))
        out['by_gap'].append({'q_lo': a, 'q_hi': b_, 'n': int(mk_.sum()), 'p_same': float(same[mk_].mean()),
                              'E_abs_z_1.5_rel': float(np.mean(np.abs(P['z'][mk_])**1.5)/g15),
                              'E_c2_rel': float(np.mean(P['c'][mk_]**2)/Mc.mean())})
    print('RA6', out['RA6']); print('D1', out['D1']); print('D2', out['D2'])
    for r in out['by_gap']: print('  ', r)
    # small-gap law itself: P(s < x) against pi^2 x^3 / 9
    out['gap_law'] = [{'x': x, 'frac': float(np.mean(sn < x)), 'gue': math.pi**2*x**3/9} for x in (0.1, 0.15, 0.2, 0.3, 0.4, 0.5)]
    print('gap law', out['gap_law'])
    json.dump(out, open(os.path.join(DATA, 'r214_asym.json'), 'w'), indent=1)


# ------------------------------------------------------------------ lam
def L1L2(E, eps, T, tmin=14.0):
    """first-order (L1) and local-quadratic (L2) return time of every extremum below T; envelopes"""
    mk_ = (E['tc'] <= T) & (E['tc'] >= tmin)
    v, c, z, zp, c2 = (E[k][mk_] for k in ('v', 'c', 'z', 'zp', 'c2'))
    t1 = 4*(v + eps*z)/c
    cc = c + eps*c2
    t2 = 2*(2*(v + eps*z)*cc - eps*eps*zp*zp)/cc**2
    ok = np.abs(eps*c2) <= 0.5*np.abs(c)
    return E['tc'][mk_], t1, t2, ok

def solve_offline(r206, th, seeds, T, steps=40, chunk=200):
    F = r206.Ftheta(th)
    found = []
    seeds = sorted(seeds, key=lambda w: w.imag)
    for k in range(0, len(seeds), chunk):
        s0 = np.array(seeds[k:k+chunk])
        zz, rr = r206.newton(F, s0, steps)
        ok = (rr < 1e-9) & (zz.real > 0.5 + 1e-7) & (zz.real < 7.9) & (np.abs(zz.imag - s0.imag) < 1.5) & (zz.imag > 0.2)
        found += list(zz[ok])
    return found

def dedupe(zs, tol=1e-6):
    out = []
    for w in sorted(zs, key=lambda w: (w.imag, w.real)):
        if all(abs(w - u) > tol for u in out[-6:]): out.append(w)
    return out

def rb4(r206, t, z1, z2, a1, b1, E8):
    """RB4: the closest pair of Z1 below T; -(gap^2)/2 of that pair in Z1 + eps Z2 at 8 values of eps."""
    h = t[1] - t[0]; res = []
    for TT in (1000.0, 8000.0):
        mk_ = E8['tc'] <= TT
        j = int(np.argmin(np.where(mk_, E8['gap'], np.inf)))
        tcj, vj, cj, zj, zpj, c2j, gj = (float(E8[k][j]) for k in ('tc', 'v', 'c', 'z', 'zp', 'c2', 'gap'))
        delta = 0.2*abs(vj/zj)
        i0 = int(round(tcj/h)); sl = slice(i0 - 120, i0 + 120)
        xs, ys = [], []
        for q in (-4, -3, -2, -1, 1, 2, 3, 4):
            eps = q*delta
            zr = zeros_of(t[sl], z1[sl] + eps*z2[sl], a1[sl] + eps*b1[sl])
            lo = zr[np.argsort(np.abs(zr - tcj))[:2]]            # the two zeros nearest the extremum
            xs.append(eps); ys.append(-float(abs(lo[0] - lo[1]))**2/2)
        b, a = np.polyfit(xs, ys, 1); q2 = np.polyfit(xs, ys, 2)
        kap = 4*zj/cj
        res.append({'T': TT, 'tc': tcj, 'gap': gj, 't_L': gj*gj/2, 'four_v_over_c': 4*vj/cj, 'kappa_L': kap, 'eps_c': abs(vj/zj), 'delta': delta,
                    'slope': float(b), 'intercept': float(a), 'quadratic': float(q2[0]),
                    'quadratic_L2': float(-2*zpj*zpj/cj**2 - 4*zj*c2j/cj**2 + 4*vj*c2j*c2j/cj**3),
                    'points': [[float(x), float(y)] for x, y in zip(xs, ys)], 'pass': bool(abs(b/kap - 1) <= 0.10)})
        print('RB4 T = %.0f: pair at %.3f gap %.5f t_L %.6f (4v/c %.6f) kappa_L %+.4f eps_c %.5f | slope %+.4f intercept %+.6f quad %+.3f (L2 %+.3f) %s' % (
            TT, tcj, gj, gj*gj/2, 4*vj/cj, kap, abs(vj/zj), b, a, q2[0], res[-1]['quadratic_L2'], 'pass' if res[-1]['pass'] else 'FAIL'))
    return res

def rb4_mode(scratch):
    """rerun of RB4 alone (the first run picked the wrong zeros: a bug); patches r214_lam.json"""
    r206, t, z1, z2 = load(scratch); h = t[1] - t[0]
    a1 = r206.deriv(z1, h); b1 = r206.deriv(z2, h)
    R = json.load(open(os.path.join(DATA, 'r214_lam.json')))
    R['RB4_first_run_bug'] = R.get('RB4_first_run_bug', R['RB4'])
    R['RB4'] = rb4(r206, t, z1, z2, a1, b1, extrema(r206, t, z1, z2))
    json.dump(R, open(os.path.join(DATA, 'r214_lam.json'), 'w'), indent=1)


def lam_mode(scratch, T=1000.0):
    r206, t, z1, z2 = load(scratch)
    h = t[1] - t[0]; t0 = time.time()
    out = {'T': T}
    # pre-run checks
    L5 = 2*math.log((1 + math.sqrt(5))/2)/math.sqrt(5)
    k1 = 2*math.cos(2*ALPHA)*L5
    zz, rr = r206.newton(r206.Ftheta(math.pi/4), np.array([0.8 + 85.7j]), 40)
    out['K1'] = k1; out['K2'] = [float(zz[0].real), float(zz[0].imag), float(rr[0])]
    print('K1 %.6f   K2 %.10f + %.10f i  residual %.1e' % (k1, zz[0].real, zz[0].imag, rr[0]))
    assert abs(k1 - 0.732255) < 1e-6 and abs(zz[0] - (0.8085171825 + 85.6993484854j)) < 1e-9
    g = r206.gfun(t)
    a1 = r206.deriv(z1, h); b1 = r206.deriv(z2, h)
    D1 = a1 + g*z1; D2 = b1 + g*z2
    E8 = extrema(r206, t, z1, z2)
    n = int(round((T + 3)/h)); ts = t[:n]
    _, _, _, zref, _, _ = r206.analyse(ts, z1[:n], D1[:n])
    Tp = [x for x in (125.0, 250.0, 500.0, 1000.0) if x <= T]
    rows = []
    for sgn in (+1, -1):
        for e in EPS12:
            eps = sgn*e; th = math.atan(eps)
            Z = z1[:n] + eps*z2[:n]; D = D1[:n] + eps*D2[:n]
            tc, v, sg, zc, tb, vb = r206.analyse(ts, Z, D)
            deficit = lambda x: (np.sum(zref <= x) - np.sum(zc <= x))/2
            seeds = []
            for x, vv in zip(tb, vb):
                if x > T + 1: continue
                i0 = int(round(x/h)) - 1
                zpp = (Z[i0+1] - 2*Z[i0] + Z[i0-1])/h**2
                y0 = min(max(math.sqrt(abs(2*vv/zpp)) if zpp != 0 else 0.01, 1e-4), 2.0)
                seeds += [0.5 + y + 1j*x for y in (y0, 0.5*y0 + 0.02, 0.1, 0.3, 0.7, 1.2)]
            found = dedupe(solve_offline(r206, th, seeds, T)) if seeds else []
            # completeness: local boxes where the cumulative deficit is not accounted for
            unresolved = []; boxes = 0
            chk = np.arange(2.0, T + 0.01, 2.0)
            dcum = np.array([deficit(x) for x in chk])
            while boxes < 80:
                acc = np.array([sum(1 for w in found if w.imag <= x) + sum(1 for u in unresolved if u <= x) for x in chk])
                bad = np.nonzero(dcum - acc >= 0.75)[0]
                if len(bad) == 0: break
                x = chk[bad[0]]; boxes += 1
                new = [w for w in r206.box_search(th, False, max(x - 4.5, 0.0), x + 0.5, dt=0.1) if all(abs(w - u) > 1e-6 for u in found)]
                new = [w for w in new if w.imag <= x + 0.5]
                if new: found = dedupe(found + new)
                else: unresolved.append(x)
            pairs = [w for w in found if w.imag <= T]
            row = {'eps': eps, 'theta': th, 'n_bad': int(np.sum(tb <= T)), 'deficit': float(deficit(T)), 'found': len(pairs),
                   'unresolved': unresolved, 'boxes': boxes, 'complete': bool(abs(len(pairs) - deficit(T)) <= 0.6 and not unresolved),
                   'pairs': [[float(w.real), float(w.imag)] for w in pairs[:400]]}
            dZ = a1[:n] + eps*b1[:n]
            zr = zeros_of(ts, Z, dZ); zr = zr[zr >= 14.0]
            row['Lambda'] = {}; row['L1'] = {}; row['L2'] = {}; row['n_pairs_at'] = {}
            for x in Tp:
                pp = [w for w in pairs if w.imag <= x]
                if pp: lam = max(2*(w.real - 0.5)**2 for w in pp)
                else: lam = -float(np.min(np.diff(zr[zr <= x]))**2)/2
                tcs, t1, t2, ok = L1L2(E8, eps, x)
                row['Lambda'][str(x)] = float(lam); row['L1'][str(x)] = float(t1.max()); row['L2'][str(x)] = float(t2[ok].max())
                row['n_pairs_at'][str(x)] = len(pp)
            # RB1: pair by pair against the local model
            tcs, t1, t2, ok = L1L2(E8, eps, T + 1)
            cmpr = []
            for w in pairs:
                j = int(np.argmin(np.abs(tcs - w.imag)))
                if abs(tcs[j] - w.imag) < 0.4:
                    cmpr.append([float(w.imag), float((w.real - 0.5)**2), float(t1[j]/2), float(t2[j]/2), bool(ok[j])])
            row['compare'] = cmpr[:400]
            rows.append(row)
            lt = str(T)
            print('eps %+.4f bad %4d deficit %6.1f found %4d boxes %2d %s | Lambda_2b %+.5f  L2 %+.5f  L1 %+.5f  (%.0fs)' % (
                eps, row['n_bad'], row['deficit'], row['found'], boxes, 'complete' if row['complete'] else 'INCOMPLETE',
                row['Lambda'][lt], row['L2'][lt], row['L1'][lt], time.time() - t0), flush=True)
    out['rows'] = rows
    # RB1
    rat2 = [c[3]/c[1] for r in rows if abs(r['eps']) <= 0.11 for c in r['compare'] if math.sqrt(c[1]) <= 0.15 and c[4]]
    rat1 = [c[2]/c[1] for r in rows if abs(r['eps']) <= 0.11 for c in r['compare'] if math.sqrt(c[1]) <= 0.15]
    out['RB1'] = {'n': len(rat2), 'median_abs_dev_L2': float(np.median(np.abs(np.array(rat2) - 1))) if rat2 else None,
                  'median_abs_dev_L1': float(np.median(np.abs(np.array(rat1) - 1))) if rat1 else None,
                  'median_ratio_L2': float(np.median(rat2)) if rat2 else None, 'median_ratio_L1': float(np.median(rat1)) if rat1 else None}
    out['RB1']['pass'] = bool(rat2 and out['RB1']['median_abs_dev_L2'] <= 0.15)
    # RB2
    lt = str(T); n_ok = 0; n_rows = 0
    for r in rows:
        if abs(r['eps']) <= 0.11:
            n_rows += 1
            r['RB2'] = bool(r['complete'] and abs(r['Lambda'][lt] - r['L2'][lt]) <= 0.25*abs(r['Lambda'][lt]) + 0.005)
            n_ok += r['RB2']
    out['RB2'] = {'passes': int(n_ok), 'rows': n_rows, 'pass': bool(n_ok >= 13)}
    # RB5
    pts = [(math.log(abs(r['eps'])), math.log(r['Lambda'][lt]), 1.0 if r['eps'] > 0 else 0.0) for r in rows if r['found'] >= 10 and r['Lambda'][lt] > 0]
    if len(pts) >= 8:
        A = np.array([[1.0, p[2], p[0]] for p in pts]); y = np.array([p[1] for p in pts])
        co, res, rk, sv = np.linalg.lstsq(A, y, rcond=None)
        dof = len(pts) - 3; s2 = float(np.sum((y - A @ co)**2)/dof); cv = s2*np.linalg.inv(A.T @ A)
        out['RB5'] = {'n': len(pts), 'slope': float(co[2]), 'se': float(math.sqrt(cv[2, 2])), 'offset_plus_vs_minus': float(co[1]),
                      'pass': bool(1.2 <= co[2] <= 1.7)}
    else: out['RB5'] = {'n': len(pts), 'verdict': 'none'}
    print('RB1', out['RB1']); print('RB2', out['RB2']); print('RB5', out['RB5'])
    out['RB4'] = rb4(r206, t, z1, z2, a1, b1, E8)
    # growth with T from the grid: Lehmer pair, and the envelopes for the 12 eps, both signs
    out['growth'] = []
    for TT in (125.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0, 8000.0):
        mk_ = E8['tc'] <= TT
        j = int(np.argmin(np.where(mk_, E8['gap'], np.inf)))
        row = {'T': TT, 'n_extrema': int(mk_.sum()), 'tc': float(E8['tc'][j]), 't_L': float(E8['gap'][j]**2/2), 'kappa_L': float(4*E8['z'][j]/E8['c'][j]),
               'max_abs_kappa': float(np.max(np.abs(4*E8['z'][mk_]/E8['c'][mk_]))), 'q99_abs_kappa': float(np.quantile(np.abs(4*E8['z'][mk_]/E8['c'][mk_]), 0.99)),
               'L1': {}, 'L2': {}}
        for sgn in (+1, -1):
            for e in EPS12:
                tcs, t1, t2, ok = L1L2(E8, sgn*e, TT)
                row['L1']['%+.6f' % (sgn*e)] = float(t1.max()); row['L2']['%+.6f' % (sgn*e)] = float(t2[ok].max())
        out['growth'].append(row)
        print('T %5.0f  Lehmer pair at %8.2f t_L %.5f kappa_L %+.3f  max|kappa| %.2f  L2 envelope at eps = +-0.0109, +-0.1044: %+.5f %+.5f %+.5f %+.5f' % (
            TT, row['tc'], row['t_L'], row['kappa_L'], row['max_abs_kappa'], row['L2']['%+.6f' % EPS12[3]], row['L2']['%+.6f' % -EPS12[3]],
            row['L2']['%+.6f' % EPS12[7]], row['L2']['%+.6f' % -EPS12[7]]))
    json.dump(out, open(os.path.join(DATA, 'r214_lam.json'), 'w'), indent=1)
    # seeds-only run to 8000 at eps = +-0.1044
    hi = []
    _, _, _, zref8, _, _ = r206.analyse(t, z1, D1)
    for eps in (EPS12[7], -EPS12[7]):
        th = math.atan(eps)
        tc, v, sg, zc, tb, vb = r206.analyse(t, z1 + eps*z2, D1 + eps*D2)
        seeds = []
        for x, vv in zip(tb, vb):
            i0 = int(round(x/h)) - 1
            Zl = z1[i0-1:i0+2] + eps*z2[i0-1:i0+2]
            zpp = (Zl[2] - 2*Zl[1] + Zl[0])/h**2
            y0 = min(max(math.sqrt(abs(2*vv/zpp)) if zpp != 0 else 0.01, 1e-4), 2.0)
            seeds += [0.5 + y0 + 1j*x, 0.5 + 0.6*y0 + 0.1 + 1j*x]
        found = dedupe(solve_offline(r206, th, seeds, 8000.0, steps=30, chunk=100))
        row = {'eps': eps, 'n_bad': len(tb), 'found': len(found), 'deficit': float((len(zref8) - len(zc))/2), 'Lambda': {}, 'n_pairs_at': {}, 'top': {}}
        for TT in (125.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0, 8000.0):
            pp = [w for w in found if w.imag <= TT]
            row['n_pairs_at'][str(TT)] = len(pp)
            if pp:
                w = max(pp, key=lambda w: w.real)
                row['Lambda'][str(TT)] = float(2*(w.real - 0.5)**2); row['top'][str(TT)] = [float(w.real), float(w.imag)]
        hi.append(row)
        print('seeds-only to 8000, eps %+.4f: bad %d found %d deficit %.1f | Lambda_2b at T\' = 125 ... 8000:' % (eps, len(tb), len(found), row['deficit']),
              ' '.join('%s' % ('%.4f' % row['Lambda'][k] if k in row['Lambda'] else '-') for k in map(str, (125.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0, 8000.0))),
              '(%.0fs)' % (time.time() - t0), flush=True)
    out['seeds_8000'] = hi
    out['seconds'] = time.time() - t0
    json.dump(out, open(os.path.join(DATA, 'r214_lam.json'), 'w'), indent=1)


# ------------------------------------------------------------------ heat
def heat_mode():
    """K3 and RB3: return times by the exact heat flow (Fourier form of r208.py, 260 bits)."""
    import r208, mpmath as mp
    t0 = time.time(); out = {}
    ts, x = r208.collision_time(mp.pi/4, 85.6993484854, 0.05, 0.25)
    out['K3'] = {'t': ts, 'place': x, 'pass': bool(abs(ts - 0.176505) < 1e-5)}
    print('K3 return time of the DH pair: %.6f at %.4f  (%.0fs)' % (ts, x, time.time() - t0), flush=True)
    assert out['K3']['pass']
    R = json.load(open(os.path.join(DATA, 'r214_lam.json')))
    rows = [{'eps': 1.0, 'sigma': 0.8085171825, 'gamma': 85.6993484854, 'two_body': 2*0.3085171825**2, 't': ts, 'place': x, 'ratio': ts/(2*0.3085171825**2)}]
    for r in R['rows']:
        if abs(abs(r['eps']) - EPS12[9]) > 1e-9: continue
        pp = [w for w in r['pairs'] if 14 < w[1] <= 119 and w[0] - 0.5 <= 0.45]
        th = mp.atan(mp.mpf(r['eps']))
        if pp:
            top_all = max((w for w in r['pairs'] if w[1] <= 120), key=lambda w: w[0])
            w = max(pp, key=lambda w: w[0])
        else:
            # no off-line pair of replica A below 120 (slip, see the note): the mirror replica (gamma < 0),
            # the pair of round 208 near -85.3, located with r208's own function
            zz = r208.complex_zero(th, 0, mp.mpc(-85.36, -0.28))
            w = [0.5 + abs(float(zz.imag)), float(zz.real)]; top_all = None
        y = w[0] - 0.5; t2 = 2*y*y
        res = None
        for lo, hi in ((0.5*t2, 1.15*t2), (0.2*t2, 1.5*t2), (0.05*t2, 2.5*t2)):
            try:
                res = r208.collision_time(th, w[1], lo, hi, tol=1e-7); break
            except AssertionError:
                continue
        # local-model value for the same pair is in the compare list
        l2 = [c for c in r['compare'] if abs(c[0] - w[1]) < 1e-9]
        row = {'eps': r['eps'], 'sigma': w[0], 'gamma': w[1], 'two_body': t2, 'largest_pair_below_120': top_all,
               't': res[0] if res else None, 'place': res[1] if res else None, 'ratio': res[0]/t2 if res else None,
               'L2_time': 2*l2[0][3] if l2 else None, 'L1_time': 2*l2[0][2] if l2 else None}
        rows.append(row)
        print('eps %+.4f pair %.6f + %.4f i: two-body %.6f, flow %s, ratio %s, L2 %s  (%.0fs)' % (
            r['eps'], w[0], w[1], t2, row['t'], row['ratio'], row['L2_time'], time.time() - t0), flush=True)
    out['rows'] = rows
    out['RB3'] = bool(all(r['ratio'] is not None and 0.85 <= r['ratio'] <= 1.12 for r in rows))
    # round 208's pair curve against the local model (known data, reported): base Z2 on t > 0 (the pair of
    # L(s, chi-bar) at 84.83, 85.40), plus sign
    print('RB3', out['RB3'])
    json.dump(out, open(os.path.join(DATA, 'r214_heat.json'), 'w'), indent=1)

def curve_mode(scratch):
    """round 208's curve t_k(theta) of the pair near 85 against L1 and L2 (known data; reported)"""
    r206, t, z1, z2 = load(scratch)
    n = int(200/0.025)
    E = extrema(r206, t[:n], z2[:n], z1[:n])
    j = int(np.argmin(np.abs(E['tc'] - 85.15)))
    X = json.load(open(os.path.join(DATA, 'r208_explore.json')))['rows']
    v, c, z, zp, c2 = (float(E[k][j]) for k in ('v', 'c', 'z', 'zp', 'c2'))
    rows = []
    for r in X:
        e = r['eps']; cc = c + e*c2
        rows.append({'eps': e, 'flow': r['t'], 'L1': 4*(v + e*z)/c, 'L2': 2*(2*(v + e*z)*cc - e*e*zp*zp)/cc**2})
        print('eps %.4f  flow %+.4f  L1 %+.4f  L2 %+.4f' % (e, r['t'], rows[-1]['L1'], rows[-1]['L2']))
    json.dump({'extremum': dict(tc=float(E['tc'][j]), v=v, c=c, z=z, zp=zp, c2=c2, gap=float(E['gap'][j])), 'rows': rows},
              open(os.path.join(DATA, 'r214_curve.json'), 'w'), indent=1)


# ------------------------------------------------------------------ post hoc
def posthoc_mode(scratch):
    """NOT registered. The size of the perturbation at close pairs against the covariance of the log-amplitudes
    kappa = cov(ln|L|, ln|pert|) (prime sum): shifted copies Z1(t + Delta) (kappa = (1/2) sum cos(k Delta ln p)/(k^2 p^k))
    and the family (kappa = (1/2) sum (p/5)^k/(k^2 p^k))."""
    from sympy import primerange
    r206, t, z1, z2 = load(scratch); h = t[1] - t[0]
    pr = np.array([p for p in primerange(2, 100000) if p != 5], dtype=float)
    leg = np.where(np.isin(pr % 5, (1, 4)), 1.0, -1.0)
    def kap_shift(D): return 0.5*sum(np.sum(np.cos(k*D*np.log(pr))/(k*k*pr**k)) for k in (1, 2, 3, 4))
    kfam = 0.5*sum(np.sum(leg**k/(k*k*pr**k)) for k in (1, 2, 3, 4))
    g15 = float(np.mean(np.abs(z1[t > 14])**1.5))
    rows = []
    def stats(E, name, kap):
        l = ell(E['tc']); sn = E['gap']*l/math.pi; cl = sn <= np.quantile(sn, 0.05)
        ec = np.abs(E['v']/E['z']); n = len(ec)
        row = {'name': name, 'kappa': float(kap), 'boost': float(np.mean(np.abs(E['z'][cl])**1.5)/g15),
               'boost_se': float(np.std(np.abs(E['z'][cl])**1.5)/g15/math.sqrt(cl.sum())),
               'c_sum_per_sign': float(np.median([np.sum(ec < e)/(2*n*e**1.5) for e in (0.0247, 0.0339, 0.0464)])),
               'p_same': float(np.mean((E['z']*E['v'] > 0)[cl]))}
        rows.append(row)
        print('%-14s kappa %+.3f  boost of |z|^1.5 at close pairs %.3f +- %.3f  c per sign %.3f  p_same %.3f' % (
            name, kap, row['boost'], row['boost_se'], row['c_sum_per_sign'], row['p_same']), flush=True)
    stats(extrema(r206, t, z1, z2), 'family', kfam)
    for D in (37.5, 61.3, 88.8, 100.0, 117.3, 137.5, 151.9, 169.2, 186.5, 203.8, 221.1, 238.4, 255.7, 290.3):
        nsh = int(round(D/h)); nn = len(t) - nsh
        stats(extrema(r206, t[:nn], z1[:nn], z1[nsh:]), 'shift %.1f' % D, kap_shift(D))
    x = np.array([r['kappa'] for r in rows[1:]]); y = np.log([r['boost'] for r in rows[1:]]); yc = np.log([r['c_sum_per_sign'] for r in rows[1:]])
    b, a = np.polyfit(x, y, 1); bc, ac = np.polyfit(x, yc, 1)
    out = {'rows': rows, 'fit_shifts_ln_boost': {'slope': float(b), 'intercept': float(a), 'corr': float(np.corrcoef(x, y)[0, 1])},
           'fit_shifts_ln_c': {'slope': float(bc), 'intercept': float(ac), 'corr': float(np.corrcoef(x, yc)[0, 1])},
           'family_predicted_boost_from_shifts': float(math.exp(a + b*kfam)), 'family_predicted_c_from_shifts': float(math.exp(ac + bc*kfam)),
           'c_at_kappa_0': float(math.exp(ac))}
    print({k: v for k, v in out.items() if k != 'rows'})
    json.dump(out, open(os.path.join(DATA, 'r214_posthoc.json'), 'w'), indent=1)

if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'theory': theory()
    if mode == 'cov': cov_mode(sys.argv[2])
    if mode == 'asym': asym_mode(sys.argv[2])
    if mode == 'lam': lam_mode(sys.argv[2], float(sys.argv[3]) if len(sys.argv) > 3 else 1000.0)
    if mode == 'heat': heat_mode()
    if mode == 'curve': curve_mode(sys.argv[2])
    if mode == 'rb4': rb4_mode(sys.argv[2])
    if mode == 'posthoc': posthoc_mode(sys.argv[2])
