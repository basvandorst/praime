#!/usr/bin/env python3
"""Round 228: the Palm moment at close pairs of zeros (the factor 1.29 of round 224) from the primes.

K = (small-height law of the extrema)/(discrete moment of |Z'|^(-3/2) at the zeros); CUE(N): K(N) exact (round 224).
Identity (local, proved): Palm ratio P = 4.2426 K / a, a = small-gap coefficient relative to GUE (limit of zero gap).
Estimator: Khat = P(gaps < 0.35) a(gaps < 0.35) rho / 4.2426, rho = a(0)/a(0.35) from the pair-correlation formula
(full swap term), so that the finite-gap excess of the measured a is divided out.
Law registered here (derivation in notes/PALM_23DEC.md):

    K_L = K(N*),   N* = 2 l / (1 + 2|c(q)|),   c(q) = lim_X [ sum_{p^k <= X, p not | q} ln p/(k p^k) - ln X ]

  l = vartheta'(t) (half the log conductor), c(1) = -1.0117.  First order in 1/l derived (slow prime field: amplitude
  e^X and density 1 - eps, cov(eps, X) = (ln X + c)/(2l) against ln X/(2l) for CUE(2l)); the use of K(N*) beyond
  first order is an ansatz.  Competitors: K(N_eff), N_eff = (1 - a)^(-1/2) (round 224, law A); K(2l) (no primes).

Usage: r228.py consts                                    exact constants, Monte Carlo CUE(2), c(q), a_k
       r228.py known <r206dir> <r217dir> <r224dir>       ingredient checks on the KNOWN grids q = 5, 7, 11, 13
       r228.py theory                                    fresh objects and predictions -> r228_theory.json
       r228.py grid <scratch> <object>                   build a fresh grid (zeta_a zeta_b zeta_c chi3 chi12 q17)
       r228.py run <scratch>                             measure the fresh objects, rules -> r228_run.json
Every mode prints to stdout: redirect to a log file.  Output: writeup/data/study/r228_<mode>.json."""
import sys, os, json, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r217 as R
DATA = R.DATA
R.GEN[11] = 2; R.GEN[17] = 3; R.GEN[3] = 2
EPS5 = R.EPS5
XS = (0.0175, 0.035, 0.07, 0.14)   # heights (in units of sqrt(M0)) of the small-height law (reported; biased at finite x)
XREG = 0.07
GAPA = 0.3                    # small-gap coefficient from normalised gaps below GAPA
GAPP = 0.35                   # Palm moment over pairs of normalised gap below GAPP
RPC = 0.03                    # the pair-correlation formula is read at r = RPC
NBLK = 20; NBOOT = 400; SEED = 228
C43 = 4/(3*math.pi); CP = 12*2**-1.5          # P = CP K/(1 - N^-2)
OBJ = {  # fresh objects.  kind em: Euler-Maclaurin class sums on t = h .. t1; rs: Riemann-Siegel on T0 + [0, L]
    'zeta_a': dict(q=1, kind='rs', T0=2000.0, L=20000.0, h=0.025, tol=2.0e-3),
    'zeta_b': dict(q=1, kind='rs', T0=1.0e6, L=31500.0, h=0.016, tol=2.0e-4),
    'zeta_c': dict(q=1, kind='rs', T0=1.0e8, L=7580.0, h=0.012, tol=2.0e-4),
    'chi3':   dict(q=3, kind='em', t1=6000.0, h=0.025, tmin=500.0),
    'chi12':  dict(q=12, kind='em', t1=4000.0, h=0.025, tmin=300.0),
    'q17':    dict(q=17, kind='em', t1=3000.0, h=0.025, tmin=100.0),
}
ORDER = ['zeta_a', 'zeta_b', 'zeta_c', 'chi3', 'chi12', 'q17']
HIGH = ['zeta_b', 'zeta_c']; LOW = ['zeta_a', 'chi3', 'chi12', 'q17']

def usage(msg=''):
    if msg: print('ERROR:', msg)
    print('Usage:' + __doc__.split('Usage:')[1]); sys.exit(2)

# ------------------------------------------------------------------ random-matrix constants (exact)
def EL(N, s):
    """E_CUE(N) |Lambda|^s = prod_{j<=N} Gamma(j) Gamma(j+s)/Gamma(j+s/2)^2, continued to real N by Barnes G"""
    import mpmath as mp
    G = mp.barnesg
    return float(G(1 + s/2)**2/G(1 + s)*G(N + 1)*G(N + 1 + s)/G(N + 1 + s/2)**2)

def Kn(N):
    return EL(N - 2, 2.5)/(N**1.5*EL(N - 1, 0.5))

_KT = None
def Kint(N):
    """K(N) by interpolation in ln N on 1.2 <= N <= 60 (clipped)"""
    global _KT
    if _KT is None:
        g = np.linspace(math.log(1.2), math.log(60.0), 160); _KT = (g, np.array([Kn(math.exp(x)) for x in g]))
    return np.interp(np.log(np.clip(N, 1.2, 60.0)), _KT[0], _KT[1])

# ------------------------------------------------------------------ primes: c(q), a_k(q), pair-correlation formula
def pdiv(q):
    return [p for p in (2, 3, 5, 7, 11, 13, 17, 19) if q % p == 0]

_C1 = None
def cq(q):
    """c(q) = -gamma - sum_p ln p sum_{k>=2} (1 - 1/k) p^-k - sum_{p | q} ln p * (-ln(1 - 1/p))
    (sum_{p^k <= X} ln p/p^k = ln X - gamma + o(1); the weight 1/k instead of 1 costs the second term)"""
    global _C1
    if _C1 is None:
        p = R.primes(2000000).astype(float)
        _C1 = -np.euler_gamma - float(np.sum(np.log(p)*(1/(p*(p - 1)) + np.log1p(-1/p) + 1/p))) - 1/(2*2e6)
    return _C1 - sum(math.log(p)*(-math.log1p(-1.0/p)) for p in pdiv(q))

def Nstar(l, q):
    return 2*np.asarray(l, dtype=float)/(1 - 2*cq(q))

def a_k(q, k, P=100000):
    """arithmetic factor of the 2k-th moment: prod_p (1 - 1/p)^(k^2) 2F1(k, k; 1; 1/p), the 2F1 dropped for p | q"""
    from scipy.special import hyp2f1
    p = R.primes(P).astype(float)
    f = k*k*np.log1p(-1/p) + np.where(np.array([q % int(x) == 0 for x in p]), 0.0, np.log(hyp2f1(k, k, 1.0, 1/p)))
    return float(np.exp(f.sum()))

_PC = {}
def pc_consts(q):
    """D = sum_{(n,q)=1} Lambda(n)^2 n^(-1-ir) and G = |zeta_q(1+ir)|^2 A(ir) at r = RPC (formulas of round 222)"""
    if q not in _PC:
        import mpmath as mp
        mp.mp.dps = 20
        s = mp.mpc(1, RPC); z0 = mp.zeta(s); z1 = mp.zeta(s, derivative=1); z2 = mp.zeta(s, derivative=2)
        d2 = complex(z2/z0 - (z1/z0)**2); L = complex(z0); sc = complex(s)
        for p in pdiv(q):
            u = p**(-sc); d2 += -math.log(p)**2*u/(1 - u)**2; L *= (1 - u)
        pr = R.primes(30000).astype(float); good = np.array([q % int(x) != 0 for x in pr])
        z = pr[good]**(-sc); d2 -= np.sum(np.log(pr[good])**2*z**2/(1 - z)**2)
        A = np.exp(np.sum(np.log((1 - z)*(1 + z - 2/pr[good])/(1 - 1/pr[good])**2)))
        for p in pdiv(q): A *= (1 - 1.0/p)**-2
        _PC[q] = (d2, abs(L)**2*A)
    return _PC[q]

def a_formula(q, l):
    """small-gap coefficient relative to GUE from R2 = 1 + Re[D + e^{-2ilr} G]/(2 l^2) at r = RPC: a = 3 R2/(l r)^2"""
    D, G = pc_consts(q); l = np.asarray(l, dtype=float)
    R2 = 1 + (D.real + (np.exp(-2j*l*RPC)*G).real)/(2*l*l)
    return 3*R2/(l*RPC)**2

_PT = {}
RGRID = np.linspace(0.02, 0.52, 26)
def a_int(q, l, s0):
    """the measured small-gap coefficient predicted at threshold s0: int_0^{pi s0/l} R2(r) (l/pi) dr divided by the GUE
    count (pi^2/9) s0^3 (1 - (18 pi^2/225) s0^2); R2 with the full swap term on RGRID (r^2 D and r^2 G interpolated),
    below r = 0.02 the quadratic law with a_formula.  Scalar l."""
    global RPC
    if q not in _PT:
        tab = []; r0 = RPC
        for r in RGRID:
            RPC = float(r); _PC.pop(q, None); tab.append(pc_consts(q))
        RPC = r0; _PC.pop(q, None)
        _PT[q] = (np.array([x[0].real*r*r for x, r in zip(tab, RGRID)]), np.array([x[1].real*r*r for x, r in zip(tab, RGRID)]), np.array([x[1].imag for x in tab]))
    d2, g2, gi = _PT[q]; l = float(l); rr = np.linspace(0, math.pi*s0/l, 201); r2 = np.maximum(rr, 1e-9)**2
    R2 = 1 + (np.interp(rr, RGRID, d2)/r2 + np.cos(2*l*rr)*np.interp(rr, RGRID, g2)/r2 + np.sin(2*l*rr)*np.interp(rr, RGRID, gi))/(2*l*l)
    lo = rr < 0.02; R2[lo] = float(a_formula(q, l))*(l*rr[lo])**2/3
    return float(np.sum(0.5*(R2[1:] + R2[:-1])*np.diff(rr))*l/math.pi/(math.pi**2/9*s0**3*(1 - 18*math.pi**2/225*s0*s0)))

def Neff(q, l):
    return (1 - np.clip(a_formula(q, l), 0.05, 0.95))**-0.5

def M0f(q, l):
    """E Z^2 = (phi(q)/q)(2 l + 2 gamma + 2 sum_{p | q} ln p/(p - 1))"""
    f = 1.0; s = 0.0
    for p in pdiv(q): f *= 1 - 1.0/p; s += math.log(p)/(p - 1)
    return f*(2*np.asarray(l, dtype=float) + 2*np.euler_gamma + 2*s)

# ------------------------------------------------------------------ functions: characters, grids
def chartab(q, k):
    if q == 1: return np.array([1.0 + 0j])
    if q == 4: return np.array([0, 1, 0, -1], dtype=complex)
    if q == 12: return np.array([0, 1, 0, 0, 0, -1, 0, -1, 0, 0, 0, 1], dtype=complex)
    return R.chi_table(q, k)

def par_of(q, k):
    if q == 1: return 0
    return 0 if abs(chartab(q, k)[q - 1] - 1) < 1e-9 else 1

def Z_em(t, q, ks):
    """Z_k(t) = omega^-1 e^{i vartheta} L(1/2 + it, chi_k), omega = sqrt(tau(chi)/(i^a sqrt q)); zeta: class 1 mod 2"""
    s = 0.5 + 1j*np.asarray(t, dtype=float)
    if q == 1:
        S = R.class_sums(s, 2)[:, 1]/(1 - 2.0**(-s))
        return (np.exp(1j*R.vartheta(t, 1, 0))*S)[:, None]
    S = R.class_sums(s, q); out = np.empty((len(t), len(ks)), dtype=complex)
    for j, k in enumerate(ks):
        tab = chartab(q, k); a = par_of(q, k)
        W = sum(tab[n]*np.exp(2j*np.pi*n/q) for n in range(q))/((1j)**a*math.sqrt(q))
        out[:, j] = np.exp(1j*R.vartheta(t, q, a))*(S @ tab)/np.sqrt(W)
    return out

def ks_of(q):
    return [0] if q == 1 else [1] if q in (3, 4, 12) else R.complex_ks(q)

def grid_em(q, t1, h):
    ks = ks_of(q); t = h*np.arange(1, int(round(t1/h)) + 1); z = np.empty((len(t), len(ks))); im = 0.0; i = 0
    qq = 2 if q == 1 else q
    while i < len(t):
        terms = qq*max(12, 2.5*t[min(i + 2000, len(t) - 1)]/(2*np.pi))
        nb = int(max(50, min(2000, 2.5e6/terms)))
        zz = Z_em(t[i:i+nb], q, ks); im = max(im, float(np.abs(zz.imag).max())); z[i:i+nb] = zz.real; i += nb
    return t, z, ks, im

LD = np.longdouble
PI_LD = LD('3.14159265358979323846264338327950288')
def theta_ld(t):
    """Riemann-Siegel theta, asymptotic series (t >= 1e5: error < 1e-20), long double"""
    t = np.asarray(t, dtype=LD)
    return t/2*np.log(t/(2*PI_LD)) - t/2 - PI_LD/8 + 1/(48*t) + 7/(5760*t**3)

def zeta_rs(T0, L, h, tau=None):
    """Z(T0 + tau) by the Riemann-Siegel sum with the first remainder term C0 (error O(t^-3/4) times |C1| < 0.03).
    Phases T0 ln n and theta are reduced mod 2 pi in long double."""
    if tau is None: tau = h*np.arange(int(round(L/h)) + 1)
    tau = np.asarray(tau, dtype=float); t = LD(T0) + tau.astype(LD)
    th = np.asarray(np.mod(theta_ld(t), 2*PI_LD), dtype=float)
    a = np.asarray(np.sqrt(t/(2*PI_LD)), dtype=float); Nj = np.floor(a).astype(int); p = a - Nj
    Nmax = int(Nj.max()); n = np.arange(1, Nmax + 1)
    lnn = np.log(n.astype(LD)); ph0 = np.asarray(np.mod(-LD(T0)*lnn, 2*PI_LD), dtype=float); lnf = np.asarray(lnn, dtype=float)
    w = 2/np.sqrt(n); out = np.empty(len(tau)); ch = max(100, int(3.0e6/Nmax))
    for i in range(0, len(tau), ch):
        ph = th[i:i+ch, None] - tau[i:i+ch, None]*lnf[None, :] + ph0[None, :]
        c = np.cos(ph); c *= w[None, :]; c[n[None, :] > Nj[i:i+ch, None]] = 0.0
        out[i:i+ch] = c.sum(axis=1)
    den = np.cos(2*np.pi*p); bad = np.abs(den) < 1e-6; p2 = np.where(bad, p + 2e-6, p)
    C0 = np.cos(2*np.pi*(p2*p2 - p2 - 1/16))/np.cos(2*np.pi*p2)
    return out + (-1.0)**(Nj - 1)*a**-0.5*C0

def build(scratch, name):
    if name not in OBJ: usage('unknown object ' + name)
    o = OBJ[name]; t0 = time.time(); fn = os.path.join(scratch, 'grid228_%s.npz' % name)
    if o['kind'] == 'em':
        t, z, ks, im = grid_em(o['q'], o['t1'], o['h'])
        np.savez(fn, t=t, z=z, ks=np.array(ks), imag=im)
        print('grid %s: q = %d, %d points to %g, functions %s, max imaginary part %.2e, %.0f s' % (name, o['q'], len(t), o['t1'], ks, im, time.time() - t0))
    else:
        tau = o['h']*np.arange(int(round(o['L']/o['h'])) + 1); z = zeta_rs(o['T0'], o['L'], o['h'])
        import mpmath as mp
        mp.mp.dps = 30; err = 0.0
        for j in (0, len(tau)//3, len(tau)//2, len(tau) - 1):
            err = max(err, abs(float(mp.siegelz(mp.mpf(o['T0']) + mp.mpf(float(tau[j])))) - z[j]))
        np.savez(fn, t=tau, z=z[:, None], ks=np.array([0]), imag=err, T0=o['T0'])
        print('grid %s: zeta, T0 = %g, %d points, step %g, largest difference from mpmath.siegelz at 4 points %.2e, %.0f s' % (name, o['T0'], len(tau), o['h'], err, time.time() - t0))
        if err > o['tol']: print('ERROR: Riemann-Siegel grid differs from mpmath'); sys.exit(1)

# ------------------------------------------------------------------ single-function data and block sums
def deriv(z, h):
    return R.deriv(z, h)

def single(t, Z, h, q, a, tmin, T0=0.0):
    """zeros (Newton on the 4-point Lagrange interpolant, as round 224), Z' there; extrema of the completed function
    (zeros of Z' + g Z, linear interpolation), value v and curvature C = Z'' there.  t is the grid, T0 + t the height."""
    tt = T0 + t
    D1 = deriv(Z, h); D2 = deriv(D1, h)
    i = np.nonzero(Z[:-1]*Z[1:] < 0)[0]; i = i[(i > 3) & (i < len(t) - 5)]
    f = Z[i]/(Z[i] - Z[i+1])
    for _ in range(4): f = f - R.lag(Z, i, f)/(R.lag(D1, i, f)*h)
    zs = t[i] + f*h; dz = R.lag(D1, i, f); ok = (zs >= tmin) & (zs < t[-1] - 1); zs, dz = zs[ok], dz[ok]
    g = R.gfun(tt, a); Dc = D1 + g*Z
    j = np.nonzero(Dc[:-1]*Dc[1:] < 0)[0]; j = j[(j > 3) & (j < len(t) - 5)]
    fr = Dc[j]/(Dc[j] - Dc[j+1]); tc = t[j] + fr*h; v = R.lag(Z, j, fr); C = R.lag(D2, j, fr)
    ok = (tc >= tmin) & (tc < t[-1] - 1); tc, v, C = tc[ok], v[ok], C[ok]
    m = (t >= tmin) & (t < t[-1] - 1)
    zn = np.sort(np.abs(Z[m][::4])/np.sqrt(M0f(q, R.ell(tt[m][::4], q, a))))
    return dict(zeros=zs, dz=np.abs(dz), tc=tc, v=v, C=np.abs(C), zn=zn, bad=int(np.sum(v*C > 0)))

def block_sums(s, q, a, T0=0.0):
    """per-block sums (NBLK blocks of equal length in t) from which every statistic of this round is a ratio"""
    zs, dz, tc = s['zeros'], s['dz'], s['tc']
    l = R.ell(T0 + zs, q, a); M0 = M0f(q, l); w = (2*l*np.sqrt(M0)/dz)**1.5
    lc = R.ell(T0 + tc, q, a); vn = np.abs(s['v'])/np.sqrt(M0f(q, lc))
    mid = 0.5*(zs[1:] + zs[:-1]); gp = np.diff(zs)*R.ell(T0 + mid, q, a)/math.pi
    jj = np.searchsorted(zs, tc); ok = (jj > 0) & (jj < len(zs)); gg = np.full(len(tc), 9.0)
    gg[ok] = (zs[jj[ok]] - zs[jj[ok] - 1])*lc[ok]/math.pi
    pal = (4*lc**2/s['C'])**1.5; selp = gg < GAPP
    m15 = float(np.mean(s['zn']**1.5)); m05 = float(np.mean(s['zn']**0.5)); m25 = float(np.mean(s['zn']**2.5))
    surv = [1.0 - np.searchsorted(s['zn'], vn/e)/len(s['zn']) for e in EPS5]
    ed = np.linspace(zs[0], zs[-1] + 1e-9, NBLK + 1)
    bz = np.clip(np.searchsorted(ed, zs, side='right') - 1, 0, NBLK - 1)
    bc = np.clip(np.searchsorted(ed, tc, side='right') - 1, 0, NBLK - 1)
    bm = np.clip(np.searchsorted(ed, mid, side='right') - 1, 0, NBLK - 1)
    def S(b, x): return np.bincount(b, weights=x, minlength=NBLK)
    one = np.ones
    out = dict(nz=S(bz, one(len(zs))), sw=S(bz, w), sj=S(bz, (2*l/dz)**1.5), sl=S(bz, l),
               sKw=S(bz, Kint(Nstar(l, q))*w), sKAw=S(bz, Kint(Neff(q, l))*w), sK0w=S(bz, Kint(2*l)*w),
               sKwm=S(bz, Kint(Nstar(l, q))*w)*m15, sKAwm=S(bz, Kint(Neff(q, l))*w)*m15,
               next=S(bc, one(len(tc))), ngap=S(bm, one(len(mid))), n3=S(bm, (gp < GAPA)*1.0), n35=S(bm, (gp < GAPP)*1.0),
               npair=S(bc, selp*1.0), spal=S(bc, pal*selp))
    for x in XS: out['nx%g' % x] = S(bc, (vn < x)*1.0)
    for e, sv in zip(EPS5, surv): out['sv%g' % e] = S(bc, sv)
    return out, dict(zeros=len(zs), extrema=len(tc), bad=s['bad'], m05=m05, m15=m15, m25=m25, l_mean=float(l.mean()))

def stats(B):
    """statistics from summed block sums B (dict of scalars)"""
    o = {}
    J = B['sw']/B['nz']
    for x in XS: o['K%g' % x] = (B['nx%g' % x]/B['next'])/x**1.5/(C43*J)
    o['K'] = o['K%g' % XREG]
    o['a'] = (B['n3']/B['ngap'])/(math.pi**2/9*GAPA**3*(1 - 18*math.pi**2/225*GAPA**2))
    o['P'] = (B['spal']/B['npair'])/(B['sj']/B['nz'])
    o['a35'] = (B['n35']/B['ngap'])/(math.pi**2/9*GAPP**3*(1 - 18*math.pi**2/225*GAPP**2))
    o['Pa'] = o['P']*o['a']/CP; o['Pa35'] = o['P']*o['a35']/CP
    o['c0B'] = float(np.median([B['sv%g' % e]/(2*B['next']*e**1.5) for e in EPS5]))
    o['c0As'] = 2/(3*math.pi)*B['sKwm']/B['nz']; o['c0A'] = 2/(3*math.pi)*B['sKAwm']/B['nz']
    o['Kw_star'] = B['sKw']/B['sw']; o['Kw_A'] = B['sKAw']/B['sw']; o['Kw_0'] = B['sK0w']/B['sw']
    o['l'] = B['sl']/B['nz']; o['pairs'] = B['npair']; o['n3'] = B['n3']; o['zeros'] = B['nz']
    return o

def boot(blocks, rng, extra=None):
    """blocks: dict of arrays (number of blocks,).  Returns the statistics and their bootstrap sd (of ln for positive ones)."""
    n = len(blocks['nz']); full = stats({k: v.sum() for k, v in blocks.items()})
    idx = rng.integers(0, n, size=(NBOOT, n)); reps = []
    for r in range(NBOOT):
        reps.append(stats({k: v[idx[r]].sum() for k, v in blocks.items()}))
    sd = {k: float(np.std([math.log(max(x[k], 1e-300)) for x in reps])) for k in ('K', 'K0.14', 'K0.035', 'K0.0175', 'a', 'a35', 'P', 'Pa', 'Pa35', 'c0B', 'c0As')}
    sd['shape'] = float(np.std([math.log(max(x['K0.14'], 1e-300)/max(x['K0.035'], 1e-300)) for x in reps]))
    sd['c0ratio'] = float(np.std([math.log(x['c0B']/x['c0As']) for x in reps]))
    sd['KoverKw'] = float(np.std([math.log(x['K']/x['Kw_star']) for x in reps]))
    return full, sd

def cat(blist):
    return {k: np.concatenate([b[k] for b in blist]) for k in blist[0]}

# ------------------------------------------------------------------ deterministic predictions for a window
def window_pred(q, a, lo, hi, n=4001):
    """density-weighted means over [lo, hi] (weight l(t), the zero density): K(N*), K(N_eff), K(2l), a, l"""
    t = np.linspace(lo, hi, n); l = R.ell(t, q, a); w = l/l.sum()
    Ks = float(np.sum(w*Kint(Nstar(l, q)))); KA = float(np.sum(w*Kint(Neff(q, l)))); K0 = float(np.sum(w*Kint(2*l)))
    af = float(np.sum(w*np.clip(a_formula(q, l), 0.05, 0.95))); lm = float(np.sum(w*l))
    lg = np.linspace(l.min(), l.max(), 25); a35 = float(np.sum(w*np.interp(l, lg, [a_int(q, x, GAPP) for x in lg])))
    return dict(l=lm, c=cq(q), Nstar=float(np.sum(w*Nstar(l, q))), Neff=float(np.sum(w*Neff(q, l))), K_star=Ks, K_A=KA, K_0=K0,
                K_first=float(np.sum(w*Kint(2*l)*np.exp(9*cq(q)/(8*l)))), a_formula=af, a35=a35, rho=af/a35, P_star=CP*Ks/af,
                P_A=CP*float(np.sum(w*Kint(Neff(q, l))/(1 - Neff(q, l)**-2.0))),
                zeros=float(np.sum(0.5*(l[1:] + l[:-1])*np.diff(t))/math.pi))

def obj_window(name):
    o = OBJ[name]
    if o['kind'] == 'rs': return o['T0'] + 0.5, o['T0'] + o['L'] - 1
    return o['tmin'], o['t1'] - 1

# ------------------------------------------------------------------ modes
def consts():
    t0 = time.time(); res = {}; ok = True
    def line(nm, cond, txt):
        nonlocal ok
        ok &= bool(cond); print('%-34s %s  %s' % (nm, 'ok ' if cond else 'BAD', txt))
    res['E2_N2'] = EL(2, 2.0); line('E|Lam_2|^2 = 3', abs(res['E2_N2'] - 3) < 1e-9, '%.10f' % res['E2_N2'])
    res['E4_N4'] = EL(4, 4.0); line('E|Lam_4|^4 = 105', abs(res['E4_N4'] - 105) < 1e-7, '%.8f' % res['E4_N4'])
    res['K2'] = Kn(2); line('K(2) = 0.3278', abs(res['K2'] - 0.327757) < 2e-6, '%.6f' % res['K2'])
    import mpmath as mp
    G = mp.barnesg; res['Kinf'] = float(G(2.25)**2/G(3.5)/(G(1.25)**2/G(1.5)))
    line('K(inf) = 0.6974', abs(res['Kinf'] - 0.697366) < 2e-6, '%.6f' % res['Kinf'])
    res['kappa1'] = {str(N): N*math.log(Kn(N)/res['Kinf']) for N in (100, 1000, 10000)}
    line('N ln(K(N)/K(inf)) -> -9/8', abs(res['kappa1']['10000'] + 1.125) < 2e-4, str({k: round(v, 5) for k, v in res['kappa1'].items()}))
    # Monte Carlo CUE(2): density of (th1, th2) proportional to |e^{i th1} - e^{i th2}|^2 (rejection sampling)
    rng = np.random.default_rng(SEED); th = rng.uniform(0, 2*np.pi, (400000, 2))
    keep = rng.uniform(0, 4, 400000) < np.abs(np.exp(1j*th[:, 0]) - np.exp(1j*th[:, 1]))**2; th = th[keep]
    m2 = float(np.mean(np.abs(1 - np.exp(1j*th[:, 0]))**2*np.abs(1 - np.exp(1j*th[:, 1]))**2)); se = float(np.std(np.abs(1 - np.exp(1j*th[:, 0]))**2*np.abs(1 - np.exp(1j*th[:, 1]))**2)/math.sqrt(len(th)))
    res['mc_E2_N2'] = [m2, se, int(len(th))]; line('Monte Carlo E|Lam_2|^2', abs(m2 - 3) < 4*se, '%.4f +- %.4f (%d samples)' % (m2, se, len(th)))
    g = np.abs(th[:, 0] - th[:, 1]); hgt = np.concatenate([4*np.sin(g/4)**2, 4*np.sin((2*np.pi - g)/4)**2])   # the two extrema of a matrix
    x = 0.05; Bm = float(np.mean(hgt < x)/x**1.5); Bx = 4/(6*math.pi)
    res['mc_B2'] = [Bm, Bx]; line('Monte Carlo B_2 = 4/(6 pi)', abs(Bm/Bx - 1) < 0.05, '%.4f against %.4f (x = 0.05)' % (Bm, Bx))
    res['c'] = {str(q): cq(q) for q in (1, 3, 4, 5, 7, 11, 12, 13, 17)}
    pr = R.primes(1000000); s = 0.0
    for p in pr:
        p = int(p); pk = p; k = 1
        while pk <= 1000000: s += math.log(p)/(k*pk); pk *= p; k += 1
    res['c1_direct_1e6'] = s - math.log(1e6)
    line('c(1) closed form against sum to 1e6', abs(res['c1_direct_1e6'] - cq(1)) < 1e-3, '%.5f against %.5f' % (res['c1_direct_1e6'], cq(1)))
    res['a_k'] = {'a_1(1)': a_k(1, 1.0), 'a_1(5)': a_k(5, 1.0), 'a_2(1)': a_k(1, 2.0), 'a_1/4(1)': a_k(1, 0.25), 'a_5/4(1)': a_k(1, 1.25), 'a_-3/4(1)': a_k(1, -0.75)}
    line('a_1 = 1 (zeta), 4/5 (q = 5)', abs(res['a_k']['a_1(1)'] - 1) < 1e-9 and abs(res['a_k']['a_1(5)'] - 0.8) < 1e-9, '%.10f %.10f' % (res['a_k']['a_1(1)'], res['a_k']['a_1(5)']))
    line('a_2 = 6/pi^2 (zeta)', abs(res['a_k']['a_2(1)'] - 6/math.pi**2) < 1e-5, '%.6f' % res['a_k']['a_2(1)'])
    # small-gap coefficient: the full swap term Re[e^{-2ilr} G]; round 224 used cos(2lr) Re G (the fault of round 222, see round 226)
    global RPC
    af = float(a_formula(5, 3.9447)); D, G = pc_consts(5); l = 3.9447
    acoded = 3*(1 + (D.real + math.cos(2*l*RPC)*G.real)/(2*l*l))/(l*RPC)**2
    RPC = 0.01; _PC.clear(); af1 = float(a_formula(5, 3.9447)); RPC = 0.03; _PC.clear()
    res['a_formula_q5_l3.9447'] = dict(full=af, full_r001=af1, as_coded_round224=acoded, bk_first_order=1 - 3*(1.57314 - math.log(5)**2/16)/l**2)
    line('a formula, q = 5, l = 3.9447', abs(af - af1) < 0.002 and abs(acoded - 0.677) < 0.003, 'full swap term %.4f (r = 0.01: %.4f); as coded in round 224 %.4f; 1 - 3 Lambda_q/l^2 = %.4f' % (af, af1, acoded, res['a_formula_q5_l3.9447']['bk_first_order']))
    # zeros and grids: first zeros of zeta from the Euler-Maclaurin code, Riemann-Siegel against mpmath
    t = 0.025*np.arange(400, 1000); Z = Z_em(t, 1, [0])[:, 0].real; s1 = single(t, Z, 0.025, 1, 0, 12.0)
    res['first_zeros'] = [float(x) for x in s1['zeros'][:2]]
    line('first zeros of zeta', abs(s1['zeros'][0] - 14.134725) < 2e-6 and abs(s1['zeros'][1] - 21.022040) < 2e-6, '%.6f %.6f' % tuple(s1['zeros'][:2]))
    mp.mp.dps = 30; er = 0.0
    for T0 in (1e6, 1e8):
        tau = np.array([0.0, 1.234, 7.5]); z = zeta_rs(T0, 0, 0, tau=tau)
        er = max(er, max(abs(float(mp.siegelz(mp.mpf(T0) + float(x))) - y) for x, y in zip(tau, z)))
    res['rs_err'] = er; line('Riemann-Siegel against mpmath', er < 1e-4, '%.2e' % er)
    # the Euler-Maclaurin Z for q = 3, 12, 17 against mpmath.dirichlet at two heights below every registered window
    er = 0.0; im = 0.0
    for q in (3, 12, 17):
        ks = ks_of(q)[:2]; tt = np.array([20.3, 55.7]); Zc = Z_em(tt, q, ks)
        for j, k in enumerate(ks):
            chi = [complex(x) for x in chartab(q, k)]
            for i, x in enumerate(tt):
                er = max(er, abs(abs(Zc[i, j]) - abs(complex(mp.dirichlet(mp.mpc(0.5, float(x)), chi))))); im = max(im, abs(Zc[i, j].imag))
    res['Z_em_check'] = [er, im]; line('Z for q = 3, 12, 17 against mpmath', er < 1e-8 and im < 1e-8, 'modulus %.1e, imaginary part %.1e' % (er, im))
    res['seconds'] = time.time() - t0
    json.dump(res, open(os.path.join(DATA, 'r228_consts.json'), 'w'), indent=1)
    print('c(q):', {k: round(v, 4) for k, v in res['c'].items()}, ' a_k:', {k: round(v, 5) for k, v in res['a_k'].items()})
    print('CONSTS', 'PASS' if ok else 'FAIL'); sys.exit(0 if ok else 1)

def load_known(d206, d217, d224):
    out = {}
    fn = os.path.join(d206, 'grid_8000_0.025.npz')
    if not os.path.exists(fn): usage('missing ' + fn)
    d = np.load(fn); out[5] = (d['t'], {1: d['z1'], 3: d['z2']})
    for q, dd, T in ((7, d217, 5000), (13, d217, 4700), (11, d224, 4800)):
        fn = os.path.join(dd, 'grid217_q%d_%d.npz' % (q, T))
        if not os.path.exists(fn): usage('missing ' + fn)
        d = np.load(fn); out[q] = (d['t'], {int(k): d['z'][:, j] for j, k in enumerate(d['ks'])})
    return out

def slow_fields(t, q, k, X):
    """primes p <= X, p not | q: amplitude X_P = -sum ln|1 - z_p| and density deficit eps*l = sum ln p Re z_p/(1 - z_p),
    z_p = chi(p) p^(-1/2 - it)"""
    tab = chartab(q, k); Xp = np.zeros(len(t)); el = np.zeros(len(t))
    for p in (2, 3, 5, 7, 11, 13):
        if p > X or q % p == 0: continue
        z = tab[p % q]*p**-0.5*np.exp(-1j*t*math.log(p)); Xp -= np.log(np.abs(1 - z)); el += math.log(p)*(z/(1 - z)).real
    return Xp, el

def known(d206, d217, d224):
    t0 = time.time(); Gd = load_known(d206, d217, d224); rng = np.random.default_rng(SEED); res = {'rows': [], 'bands': [], 'tilt': [], 'moments': []}
    for q in (5, 7, 11, 13):
        t, Zs = Gd[q]; bl = []; bands = [[], [], []]; infos = []; tl = {2: [], 3: []}
        for k, Z in Zs.items():
            a = par_of(q, k); s = single(t, Z, 0.025, q, a, 100.0)
            b, info = block_sums(s, q, a); bl.append(b); infos.append(info)
            ed = np.quantile(s['zeros'], [0, 1/3, 2/3, 1])
            for i in range(3):
                s2 = dict(s); mz = (s['zeros'] >= ed[i]) & (s['zeros'] <= ed[i+1]); mc = (s['tc'] >= ed[i]) & (s['tc'] <= ed[i+1])
                s2.update(zeros=s['zeros'][mz], dz=s['dz'][mz], tc=s['tc'][mc], v=s['v'][mc], C=s['C'][mc])
                bands[i].append(block_sums(s2, q, a)[0])
            # the slow prime field at zeros and at close pairs (raw selection: gap * l/pi < GAPP)
            zs = s['zeros']; tc = s['tc']; jj = np.searchsorted(zs, tc); ok = (jj > 0) & (jj < len(zs))
            lc = R.ell(tc, q, a); sel = np.zeros(len(tc), dtype=bool); sel[ok] = (zs[jj[ok]] - zs[jj[ok] - 1])*lc[ok]/math.pi < GAPP
            tu = t[(t >= 100) & (t < t[-1] - 1)][::8]
            for X in (2, 3):
                _, eu = slow_fields(tu, q, k, X); lam = 1 - eu/R.ell(tu, q, a)
                _, ez = slow_fields(zs, q, k, X); _, ec = slow_fields(tc[sel], q, k, X)
                tl[X].append(dict(n_z=len(zs), n_p=int(sel.sum()), mz=float(np.mean(ez/R.ell(zs, q, a))), mp=float(np.mean(ec/lc[sel])), sp=float(np.std(ec/lc[sel])/math.sqrt(sel.sum())),
                                  pz=float(np.mean(lam*(1 - lam))/np.mean(lam)), pp=float(np.mean(lam**4*(1 - lam))/np.mean(lam**4)), neg=float(np.mean(lam <= 0))))
        allb = cat(bl); full, sd = boot(allb, rng); wp = window_pred(q, 1, 100.0, float(t[-1]) - 1)
        row = dict(q=q, functions=len(bl), **{k: float(v) for k, v in full.items()}, sd=sd, pred=wp,
                   m05=float(np.mean([i['m05'] for i in infos])), m25=float(np.mean([i['m25'] for i in infos])), m15=float(np.mean([i['m15'] for i in infos])))
        res['rows'].append(row)
        Kh = full['Pa35']*wp['rho']; row['Khat'] = float(Kh)
        print('q %2d (%d functions, %d zeros) l %.3f | Khat %.4f (sd of ln %.3f) | K(N*) %.4f [N* %.3f]  first order %.4f  K(N_eff) %.4f  K(2l) %.4f | ln Khat/K(N*) %+.3f  /first %+.3f  /K(N_eff) %+.3f  /K(2l) %+.3f' % (
            q, len(bl), full['zeros'], full['l'], Kh, sd['Pa35'], wp['K_star'], wp['Nstar'], wp['K_first'], wp['K_A'], wp['K_0'],
            math.log(Kh/wp['K_star']), math.log(Kh/wp['K_first']), math.log(Kh/wp['K_A']), math.log(Kh/wp['K_0'])))
        print('      a(gaps < 0.35) %.3f (sd ln %.3f) predicted %.3f; a(0) %.3f; rho %.3f | P(gaps < 0.35) %.3f (sd ln %.3f)  P* = CP K(N*)/a(0) %.3f  CUE(N_eff) %.3f | K(x = 0.0175, 0.035, 0.07, 0.14) %.4f %.4f %.4f %.4f (sd ln %.3f %.3f %.3f %.3f)' % (
            full['a35'], sd['a35'], wp['a35'], wp['a_formula'], wp['rho'], full['P'], sd['P'], wp['P_star'], wp['P_A'], full['K0.0175'], full['K0.035'], full['K'], full['K0.14'], sd['K0.0175'], sd['K0.035'], sd['K'], sd['K0.14']))
        print('      c0: B %.4f  A* %.4f  A(N_eff) %.4f  ln B/A* %+.3f (sd %.3f)' % (full['c0B'], full['c0As'], full['c0A'], math.log(full['c0B']/full['c0As']), sd['c0ratio']))
        for i in range(3):
            fb, sb = boot(cat(bands[i]), rng); lb = float(fb['l']); rb = float(a_formula(q, lb))/a_int(q, lb, GAPP); Kb = fb['Pa35']*rb
            r = dict(q=q, band=i, l=lb, Khat=float(Kb), sd=sb['Pa35'], K07=float(fb['K']), Kw_star=float(fb['Kw_star']), Kw_A=float(fb['Kw_A']), Kw_0=float(fb['Kw_0']), a35=float(fb['a35']), a35_pred=a_int(q, lb, GAPP), P=float(fb['P']))
            res['bands'].append(r)
            print('      band %d: l %.3f  Khat %.4f (sd ln %.3f)  K(N*) %.4f  ln Khat/K(N*) %+.3f | a35 %.3f predicted %.3f | P %.3f | K(x = 0.07) %.4f' % (i, lb, Kb, sb['Pa35'], fb['Kw_star'], math.log(Kb/fb['Kw_star']), fb['a35'], r['a35_pred'], fb['P'], fb['K']))
        for X in (2, 3):
            w = np.array([x['n_p'] for x in tl[X]], dtype=float); wz = np.array([x['n_z'] for x in tl[X]], dtype=float)
            r = dict(q=q, X=X, eps_zeros=float(np.sum(wz*[x['mz'] for x in tl[X]])/wz.sum()), eps_zeros_pred=float(np.mean([x['pz'] for x in tl[X]])),
                     eps_pairs=float(np.sum(w*[x['mp'] for x in tl[X]])/w.sum()), eps_pairs_se=float(math.sqrt(np.sum((w*np.array([x['sp'] for x in tl[X]]))**2))/w.sum()),
                     eps_pairs_pred=float(np.mean([x['pp'] for x in tl[X]])), pairs=int(w.sum()))
            res['tilt'].append(r)
            print('      slow field, primes <= %d: mean eps at zeros %+.4f (density model %+.4f); at close pairs %+.4f +- %.4f (model lambda^4: %+.4f; %d pairs)' % (
                X, r['eps_zeros'], r['eps_zeros_pred'], r['eps_pairs'], r['eps_pairs_se'], r['eps_pairs_pred'], r['pairs']))
        # moments of |Z| against a_k x exact finite-N CUE moments, N = 2l and N = N_2 (second moment matched)
        lm = full['l']; M0 = float(M0f(q, lm)); a1 = a_k(q, 1.0); N2 = M0/a1 - 1
        mom = dict(q=q, l=float(lm), N2=N2)
        for kk, key in ((0.25, 'm05'), (1.25, 'm25')):
            mom[key] = row[key]; ak = a_k(q, kk)
            mom[key + '_N2l'] = ak*EL(2*lm, 2*kk)/M0**kk; mom[key + '_N2'] = ak*EL(N2, 2*kk)/M0**kk; mom[key + '_gauss'] = R.absmom(2*kk)
        res['moments'].append(mom)
        print('      moments of |Z|/sqrt(M0): power 1/2: measured %.4f, a_k CUE(2l) %.4f, a_k CUE(N_2 = %.2f) %.4f, Gaussian %.4f | power 5/2: %.4f, %.4f, %.4f, %.4f' % (
            mom['m05'], mom['m05_N2l'], N2, mom['m05_N2'], mom['m05_gauss'], mom['m25'], mom['m25_N2l'], mom['m25_N2'], mom['m25_gauss']), flush=True)
    res['seconds'] = time.time() - t0
    json.dump(res, open(os.path.join(DATA, 'r228_known.json'), 'w'), indent=1)

def theory():
    res = {'objects': {}, 'order': ORDER, 'c': {str(q): cq(q) for q in (1, 3, 12, 17)}}
    for nm in ORDER:
        o = OBJ[nm]; lo, hi = obj_window(nm); wp = window_pred(o['q'], par_of(o['q'], 1), lo, hi)
        wp['functions'] = len(ks_of(o['q'])); wp['window'] = [lo, hi]; res['objects'][nm] = wp
        print('%-7s q %2d window [%g, %g] functions %2d zeros/function %.0f | l %.3f c %.4f N* %.3f N_eff %.3f | K(N*) %.4f  first order %.4f  K(N_eff) %.4f  K(2l) %.4f | a(0) %.3f a(<0.35) %.3f rho %.3f | P* %.3f  P_A %.3f' % (
            nm, o['q'], lo, hi, wp['functions'], wp['zeros'], wp['l'], wp['c'], wp['Nstar'], wp['Neff'], wp['K_star'], wp['K_first'], wp['K_A'], wp['K_0'], wp['a_formula'], wp['a35'], wp['rho'], wp['P_star'], wp['P_A']))
    json.dump(res, open(os.path.join(DATA, 'r228_theory.json'), 'w'), indent=1, sort_keys=True)

SHAPE = {2: 0.95, 3: 0.954, 4: 0.881, 8: 0.723, 16: 0.57}     # CUE(N) Monte Carlo: K(x = 0.14)/K(x = 0.035), x in units of sqrt(N + 1)
def shape_cue(N):
    k = sorted(SHAPE); return float(np.interp(math.log(min(max(N, 2), 16)), [math.log(x) for x in k], [SHAPE[x] for x in k]))

def run(scratch):
    t0 = time.time(); th = json.load(open(os.path.join(DATA, 'r228_theory.json')))['objects']
    rng = np.random.default_rng(SEED); rows = {}; blocks = {}
    for nm in ORDER:
        o = OBJ[nm]; fn = os.path.join(scratch, 'grid228_%s.npz' % nm)
        if not os.path.exists(fn): usage('missing %s (run mode grid)' % fn)
        d = np.load(fn); t = d['t']; T0 = float(d['T0']) if 'T0' in d else 0.0; bl = []; infos = []
        tmin = o['tmin'] if o['kind'] == 'em' else 0.5
        for j, k in enumerate(d['ks']):
            a = par_of(o['q'], int(k)); s = single(t, d['z'][:, j], o['h'], o['q'], a, tmin, T0)
            b, info = block_sums(s, o['q'], a, T0); bl.append(b); infos.append(info)
        blocks[nm] = cat(bl); full, sd = boot(blocks[nm], rng); p = th[nm]; Kh = full['Pa35']*p['rho']
        r = dict(**{k: float(v) for k, v in full.items()}, sd=sd, pred=p, bad=int(sum(i['bad'] for i in infos)), functions=len(bl), Khat=float(Kh),
                 y=math.log(Kh/p['K_star']), yA=math.log(Kh/p['K_A']), y0=math.log(Kh/p['K_0']), yF=math.log(Kh/p['K_first']),
                 yP=math.log(full['P']/p['P_star']), yPA=math.log(full['P']/p['P_A']), yc=math.log(full['c0B']/full['c0As']), ycA=math.log(full['c0B']/full['c0A']),
                 ya=math.log(full['a35']/p['a35']), shape=float(full['K0.14']/full['K0.035']), shape_Nstar=shape_cue(p['Nstar']), shape_2l=shape_cue(2*p['l']))
        rows[nm] = r
        print('%-7s zeros %6d l %.3f | Khat %.4f (sd ln %.3f) | K(N*) %.4f  first %.4f  K(N_eff) %.4f  K(2l) %.4f | y* %+.3f  y first %+.3f  yA %+.3f  y0 %+.3f' % (
            nm, full['zeros'], full['l'], Kh, sd['Pa35'], p['K_star'], p['K_first'], p['K_A'], p['K_0'], r['y'], r['yF'], r['yA'], r['y0']))
        print('        a(<0.35) %.3f predicted %.3f (sd ln %.3f) ln %+.3f | P(<0.35) %.3f (sd ln %.3f; %d pairs) P* %.3f P_A %.3f  ln P/P* %+.3f  ln P/P_A %+.3f | K(x = 0.0175, 0.035, 0.07, 0.14) %.4f %.4f %.4f %.4f; shape K(0.14)/K(0.035) %.3f +- %.3f (CUE(N*) %.3f, CUE(2l) %.3f)' % (
            full['a35'], p['a35'], sd['a35'], r['ya'], full['P'], sd['P'], full['pairs'], p['P_star'], p['P_A'], r['yP'], r['yPA'], full['K0.0175'], full['K0.035'], full['K'], full['K0.14'], r['shape'], r['shape']*sd['shape'], r['shape_Nstar'], r['shape_2l']))
        print('        c0 B %.4f A* %.4f A(N_eff) %.4f  ln B/A* %+.3f (sd %.3f)  ln B/A %+.3f | wrong-side extrema %d' % (full['c0B'], full['c0As'], full['c0A'], r['yc'], sd['c0ratio'], r['ycA'], r['bad']), flush=True)
    def pool(key, sdkey, names=ORDER):
        y = np.array([rows[n][key] for n in names]); s = np.array([max(rows[n]['sd'][sdkey], 1e-3) for n in names]); w = 1/s**2
        return float(np.sum(w*y)/w.sum()), float(1/math.sqrt(w.sum()))
    rules = {}
    def rule(nm, cond, txt):
        rules[nm] = dict(passed=bool(cond), text=txt); print('%-4s %s  %s' % (nm, 'pass' if cond else 'FAIL', txt))
    rms = lambda key: float(np.sqrt(np.mean([rows[n][key]**2 for n in ORDER])))
    m, se = pool('y', 'Pa35', HIGH); rule('R1', abs(m) <= 0.10, 'zeta at 1e6 and 1e8, pooled ln Khat/K(N*) = %+.4f +- %.4f (bound 0.10); single %+.3f, %+.3f' % (m, se, rows['zeta_b']['y'], rows['zeta_c']['y']))
    rule('R2', all(rows[n]['y0'] < -0.07 for n in HIGH), 'no-primes law K(2l) rejected at 1e6 and 1e8: ln Khat/K(2l) = %+.3f, %+.3f (must be below -0.07)' % (rows['zeta_b']['y0'], rows['zeta_c']['y0']))
    m, se = pool('y', 'Pa35'); rule('R3', -0.17 <= m <= 0.05, 'pooled ln Khat/K(N*), 6 objects = %+.4f +- %.4f (interval [-0.17, +0.05])' % (m, se))
    inb = [n for n in ORDER if -0.25 - 3*rows[n]['sd']['Pa35'] <= rows[n]['y'] <= 0.12 + 3*rows[n]['sd']['Pa35']]
    rule('R4', len(inb) >= 5, '%d of 6 objects with ln Khat/K(N*) in [-0.25, +0.12] widened by 3 sd; outside: %s' % (len(inb), [n for n in ORDER if n not in inb]))
    rule('R5', rms('y') < rms('yA') and rms('y') < rms('y0'), 'rms of ln Khat/law over the 6 objects: K(N*) %.3f, K(N_eff) %.3f, K(2l) %.3f, first order %.3f' % (rms('y'), rms('yA'), rms('y0'), rms('yF')))
    dq = math.log(rows['chi12']['Khat']/rows['q17']['Khat']); dqp = math.log(th['chi12']['K_star']/th['q17']['K_star']); dqs = math.hypot(rows['chi12']['sd']['Pa35'], rows['q17']['sd']['Pa35'])
    d3 = math.log(rows['chi3']['Khat']/rows['zeta_a']['Khat']); d3p = math.log(th['chi3']['K_star']/th['zeta_a']['K_star']); d3s = math.hypot(rows['chi3']['sd']['Pa35'], rows['zeta_a']['sd']['Pa35'])
    rule('R6', dq < -0.12, 'Euler factors at 2 and 3: ln Khat(chi12)/Khat(q17) = %+.3f +- %.3f (predicted %+.3f; must be below -0.12); reported: ln Khat(chi3)/Khat(zeta_a) = %+.3f +- %.3f (predicted %+.3f)' % (dq, dqs, dqp, d3, d3s, d3p))
    m, se = pool('yP', 'P'); mA, _ = pool('yPA', 'P', LOW); mAh, _ = pool('yPA', 'P', HIGH)
    rule('R7', -0.22 <= m <= 0.0 and mA > 0.15, 'Palm ratio: pooled ln P/P* = %+.4f +- %.4f (interval [-0.22, 0]); ln P/P_CUE(N_eff) pooled over the 4 objects with l < 4.5 = %+.4f (must exceed 0.15); at 1e6, 1e8 (reported): %+.4f' % (m, se, mA, mAh))
    rule('R8', abs(rows['zeta_c']['yF']) <= 0.10, 'first-order law at 1e8: ln Khat/[K(2l) e^{9c/8l}] = %+.3f +- %.3f (bound 0.10); at 1e6: %+.3f' % (rows['zeta_c']['yF'], rows['zeta_c']['sd']['Pa35'], rows['zeta_b']['yF']))
    m, se = pool('ya', 'a35'); rule('R9', abs(m) <= 0.06, 'small-gap coefficient at gaps < 0.35 against the integrated formula: pooled ln = %+.4f +- %.4f (bound 0.06)' % (m, se))
    m, se = pool('yc', 'c0ratio', LOW); mA, _ = pool('ycA', 'c0ratio', LOW); rule('R10', -0.15 <= m <= 0.05, 'c0: pooled ln c0B/c0A* over the 4 objects with l < 4.5 = %+.4f +- %.4f (interval [-0.15, +0.05]); with K(N_eff): %+.4f; at 1e6, 1e8 (reported): %+.3f, %+.3f' % (m, se, mA, rows['zeta_b']['yc'], rows['zeta_c']['yc']))
    json.dump({'rows': rows, 'rules': rules, 'seconds': time.time() - t0}, open(os.path.join(DATA, 'r228_run.json'), 'w'), indent=1)
    print('rules passed: %d of %d' % (sum(r['passed'] for r in rules.values()), len(rules)))

if __name__ == '__main__':
    if len(sys.argv) < 2: usage('mode missing')
    m = sys.argv[1]; a = sys.argv[2:]
    if m == 'consts' and not a: consts()
    elif m == 'known' and len(a) == 3: known(*a)
    elif m == 'theory' and not a: theory()
    elif m == 'grid' and len(a) == 2: build(*a)
    elif m == 'run' and len(a) == 1: run(a[0])
    else: usage('bad arguments')
