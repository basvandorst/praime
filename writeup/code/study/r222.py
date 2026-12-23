#!/usr/bin/env python3
"""Round 222: the first correction to the independence of the zeros of two L-functions.

Laws tested (heuristic; derivation in notes/CROSSZEROS_23DEC.md, registration in
writeup/data/study/preregister/round222.txt):
  cov(S_a(t), S_b(t + D)) = kappa/pi^2,  kappa = (1/2) Re sum_{p,k} (psi(p) p^{iD})^k/(k^2 p^k),  psi = chi_a conj(chi_b);
  cross cluster function of the zeros (r = gamma_a - gamma_b):
  C_ab(r) = (1/(2 pi^2)) Re[ D_psi(1 + ir) + [q_a = q_b] E_ab e^{-2i(vartheta_a(t+r) - vartheta_a(t))} |L(1 + ir, psi)|^2 A_psi(ir) ].

Usage: r222.py theory [--select]          no data: kappa, D_psi, A_psi, all predictions -> r222_theory.json
       r222.py zeros <scratch> <r206dir> <r217dir>   zero lists from the stored grids + validation of the single
                                          lists and of the code on known constants -> <scratch>/zeros222.npz, r222_validate.json
       r222.py run <scratch>              cross statistics and rules -> r222_run.json
<scratch> = working folder of this round; <r206dir> holds grid_8000_0.025.npz; <r217dir> holds grid217_q7_5000.npz
and grid217_q13_4700.npz (r217.py grid builds them)."""
import sys, os, json, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r217 as R
DATA = os.path.join(HERE, '..', '..', 'data', 'study')
ZEROFILE = os.path.join(HERE, '..', '..', 'data', 'riemann', 'zeros_40000_flint.txt')
PI = math.pi
ZETA = (1, 0)
TOP = {1: 33180.0, 5: 8000.0, 7: 5000.0, 13: 4700.0}     # lists are complete below these heights
T0S, BLOCK, STEP = 20.0, 100.0, 0.05                        # S covariance: lower end, bootstrap block, sampling step
T0P, MARG = 100.0, 25.0                                     # pair statistics: lower end, margin at the top
HFD = 1e-3                                                  # finite-difference step in s for (ln L)''
NBOOT = 1000

def usage(msg=''):
    if msg: print('ERROR:', msg)
    print('Usage:' + __doc__.split('Usage:')[1]); sys.exit(2)

# ------------------------------------------------------------------ characters, smooth parts
def tab(c):
    return np.ones(1, dtype=complex) if c[0] == 1 else R.chi_table(*c)
def par(c): return 0 if c[0] == 1 else R.parity(*c)
def theta(c, t): return R.vartheta(np.asarray(t, dtype=float), c[0], par(c))
def ell(c, t): return R.ell(t, c[0], par(c))               # vartheta'(t) = pi * smooth density
def rootW(c): return 1.0 + 0j if c[0] == 1 else R.root_number(*c)
def conj_char(c): return c if c[0] == 1 else (c[0], c[0] - 1 - c[1])
def name(c): return 'zeta' if c[0] == 1 else 'chi%d_%d' % c

_S0 = {}
def s0(c):
    """S(t) = N(t) - vartheta(t)/pi + s0;  zeta: s0 = -1;  chi: s0 = Arg L(1/2, chi)/pi (principal value; Re L(sigma, chi) > 0
    is checked for sigma in [1/2, 6], so the principal value is the continuous one from sigma = +infinity)."""
    if c[0] == 1: return -1.0
    if c not in _S0:
        import mpmath as mp
        mp.mp.dps = 20
        t = R.mp_chi(*c)
        vals = [R.L_mp(mp.mpf(x), t) for x in (0.5, 0.6, 0.75, 0.9, 1.25, 1.5, 2, 3, 4, 6)]
        assert all(mp.re(v) > 0 for v in vals), 'Re L(sigma, chi) changes sign: principal value is not the continuous branch'
        _S0[c] = float(mp.arg(vals[0])/mp.pi)
    return _S0[c]

def Sfun(c, zeros, t):
    return np.searchsorted(zeros, t, side='right') - theta(c, t)/PI + s0(c)

def psi_tab(a, b):
    Q = a[0]*b[0]//math.gcd(a[0], b[0]); n = np.arange(Q)
    return Q, tab(a)[n % a[0]]*np.conj(tab(b)[n % b[0]])

def principal(a, b): return a == b

# ------------------------------------------------------------------ L(s, psi) near the line Re s = 1
def Lpsi(s, a, b):
    """L(s, psi), psi = chi_a conj(chi_b), on an array s (never s = 1 exactly)."""
    s = np.asarray(s, dtype=complex)
    if principal(a, b):
        import mpmath as mp
        mp.mp.dps = 16
        z = np.array([complex(mp.zeta(complex(x))) for x in s])
        return z*(1 - a[0]**(-s)) if a[0] > 1 else z
    Q, tb = psi_tab(a, b)
    out = np.empty(len(s), dtype=complex)
    for i in range(0, len(s), 400):
        out[i:i+400] = R.class_sums(s[i:i+400], Q) @ tb
    return out

def psi_p(a, b, P=30000):
    p = R.primes(P); Q, tb = psi_tab(a, b)
    return p, tb[p % Q]

def Dpsi(r, a, b):
    """D_psi(1 + ir) = sum_n Lambda(n)^2 psi(n) n^(-1-ir) = (ln L)''(1 + ir, psi) - sum_p ln^2 p z^2/(1 - z)^2, z = psi(p) p^(-1-ir).
    (ln L)'': principal psi by mpmath derivatives; else central second difference in s with step HFD."""
    r = np.asarray(r, dtype=float); s = 1 + 1j*r
    if principal(a, b):
        import mpmath as mp
        mp.mp.dps = 16
        d2 = np.empty(len(s), dtype=complex)
        for i, x in enumerate(s):
            x = complex(x); z0 = mp.zeta(x); z1 = mp.zeta(x, derivative=1); z2 = mp.zeta(x, derivative=2)
            d2[i] = complex(z2/z0 - (z1/z0)**2)
        if a[0] > 1:
            u = a[0]**(-s); d2 += -math.log(a[0])**2*u/(1 - u)**2
    else:
        f0 = Lpsi(s, a, b); fp = Lpsi(s + HFD, a, b); fm = Lpsi(s - HFD, a, b)
        d2 = np.log(fp*fm/f0**2)/HFD**2
    p, ps = psi_p(a, b); lp = np.log(p); corr = np.empty(len(s), dtype=complex)
    for i in range(0, len(s), 200):
        z = ps[None, :]*np.exp(-np.outer(s[i:i+200], lp))
        corr[i:i+200] = ((lp**2)[None, :]*z**2/(1 - z)**2).sum(axis=1)
    return d2 - corr

def Gpsi(r, a, b):
    """|L(1 + ir, psi)|^2 A_psi(ir),  A = prod_{p | Q} (1 - 1/p)^-2 prod_{p not | Q} (1 - w)(1 + w - 2/p)/(1 - 1/p)^2,  w = psi(p) p^(-1-ir)."""
    r = np.asarray(r, dtype=float); s = 1 + 1j*r
    L2 = np.abs(Lpsi(s, a, b))**2
    p, ps = psi_p(a, b); lp = np.log(p); Q = psi_tab(a, b)[0]
    good = (Q % p) != 0 if Q > 1 else np.ones(len(p), dtype=bool)
    A = np.empty(len(s), dtype=complex)
    for i in range(0, len(s), 200):
        w = ps[None, good]*np.exp(-np.outer(s[i:i+200], lp[good])); pp = p[None, good].astype(float)
        A[i:i+200] = np.exp(np.sum(np.log((1 - w)*(1 + w - 2/pp)/(1 - 1/pp)**2), axis=1))
    for pb in p[~good]: A *= (1 - 1.0/pb)**-2
    return L2*A

def kappa(a, b, D, P=100000):
    """kappa = (1/2) Re[ ln L(1 - iD, psi) - sum_p sum_{k >= 2} (1/k - 1/k^2) (psi(p) p^{iD})^k/p^k ]."""
    import mpmath as mp
    mp.mp.dps = 20
    s = mp.mpc(1, -D)
    if principal(a, b):
        if D == 0: raise ValueError('infinite')
        lnabs = float(mp.log(abs(mp.zeta(s)))) + (float(mp.log(abs(1 - mp.mpf(a[0])**(-s)))) if a[0] > 1 else 0.0)
    else:
        Q, tb = psi_tab(a, b)
        if a[0] == 1: mt = [mp.conj(x) for x in R.mp_chi(*b)]
        elif b[0] == 1: mt = R.mp_chi(*a)
        else:
            ma, mb = R.mp_chi(*a), R.mp_chi(*b); mt = [ma[n % a[0]]*mp.conj(mb[n % b[0]]) for n in range(Q)]
        lnabs = float(mp.log(abs(R.L_mp(s, mt))))
    p, ps = psi_p(a, b, P); z = ps*np.exp(1j*D*np.log(p))/p
    corr = 0.0; zk = z.copy()
    for k in range(2, 60):
        zk = zk*z; corr += (1/k - 1/(k*k))*float(np.sum(zk).real)
    return 0.5*(lnabs - corr)

def kappa_scan(a, b, Ds, P=100000, K=6):
    """truncated prime sum (selection only)"""
    p, ps = psi_p(a, b, P); w = ps/p; lp = np.log(p); out = np.empty(len(Ds))
    for i, D in enumerate(Ds):
        z = w*np.exp(1j*D*lp); out[i] = 0.5*sum(np.sum(z**k).real/(k*k) for k in range(1, K + 1))
    return out

def Eab(a, b, t):
    """W_a conj(W_b) exp(-2i (vartheta_a(t) - vartheta_b(t)))  (same modulus)"""
    return rootW(a)*np.conj(rootW(b))*np.exp(-2j*(theta(a, t) - theta(b, t)))

# ------------------------------------------------------------------ objects
SEL = dict(zeta_shifts=[], zeta_chi5_shifts=[])     # filled by theory --select, frozen below
SEL = dict(zeta_shifts=[280.8, 185.4, 129.0, 242.2], zeta_chi5_shifts=[55.9, -55.9])     # frozen (theory --select reproduces it)

def objects():
    """(name, kind, reps); a replica is (a, b, D): S_a(t) against S_b(t + D); b's zeros are moved to gamma_b - D.
    Mirror rule (t -> -t): (a, b, D) and (conj a, conj b, -D) have the same kappa and independent data."""
    obs = []
    def add(nm, kind, a, b, D, mirror=True):
        reps = [(a, b, D)]
        m = (conj_char(a), conj_char(b), -D)
        if mirror and m != reps[0] and (m[1], m[0], -m[2]) != reps[0]: reps.append(m)
        obs.append(dict(name=nm, kind=kind, reps=reps))
    add('zeta x chi5_1', 'zetaL', ZETA, (5, 1), 0.0)
    for D in SEL['zeta_chi5_shifts']: add('zeta x chi5_1 D=%.1f' % D, 'zetaL', ZETA, (5, 1), D)
    for q, ks in ((7, (1, 2)), (13, (1, 2, 3, 4, 5))):
        for k in ks: add('zeta x chi%d_%d' % (q, k), 'zetaL', ZETA, (q, k), 0.0)
    for q in (5, 7, 13):
        ks = R.complex_ks(q); seen = set()
        for i, ka in enumerate(ks):
            for kb in ks[i+1:]:
                key = frozenset([(ka, kb), (kb, ka), (q - 1 - ka, q - 1 - kb), (q - 1 - kb, q - 1 - ka)])
                if key in seen: continue
                seen.add(key)
                add('chi%d_%d x chi%d_%d' % (q, ka, q, kb), 'same', (q, ka), (q, kb), 0.0)
    for k7 in (1, 5, 2, 4): add('chi5_1 x chi7_%d' % k7, 'cross', (5, 1), (7, k7), 0.0)
    for D in (231.4, 326.1, 245.4, 105.2, 120.0, 158.2): add('chi5_1 shift %.1f' % D, 'shift', (5, 1), (5, 1), D)
    for D in (217.8, 231.8): add('chi7_1 shift %.1f' % D, 'shift', (7, 1), (7, 1), D)
    for D in (185.5, 280.7): add('chi13_1 shift %.1f' % D, 'shift', (13, 1), (13, 1), D)
    for D in SEL['zeta_shifts'][:2]: add('zeta shift %.1f' % D, 'shift', ZETA, ZETA, D)
    for D in (53.2, 273.4, 292.7): add('control chi5_1 shift %.1f' % D, 'control', (5, 1), (5, 1), D)
    for D in (29.9, 120.0, 284.0): add('control chi5_1 x chi7_1 D=%.1f' % D, 'control', (5, 1), (7, 1), D)
    for D in SEL['zeta_shifts'][2:]: add('control zeta shift %.1f' % D, 'control', ZETA, ZETA, D)
    return obs

LAGPAIRS = [(ZETA, (5, 1)), (ZETA, (5, 3)), ((5, 1), (5, 3)), ((5, 1), (7, 1)), ((5, 1), (7, 2)), ((5, 1), (7, 4)), ((5, 1), (7, 5)),
            ((7, 1), (7, 5)), ((7, 2), (7, 4)), ((7, 1), (7, 2)), ((13, 1), (13, 11)), ((13, 3), (13, 9)), ((13, 2), (13, 10)),
            ((13, 1), (13, 2)), ((13, 1), (13, 3)), (ZETA, (13, 1))]
LAGEDGES = np.arange(-20.0, 20.5, 1.0)

def window(a, b, D, t0, marg):
    """range of t (the coordinate of a; b sits at t + D)"""
    lo = t0 + max(0.0, -D); hi = min(TOP[a[0]], TOP[b[0]] - D) - marg
    return lo, hi

# ------------------------------------------------------------------ predictions
_C = {}
def terms(a, b, rgrid_key):
    """D_psi and G on a lag grid (lag = gamma_a - gamma_b); cached by psi"""
    Q, tb = psi_tab(a, b)
    same = (a[0] == b[0])
    key = (Q, tuple(np.round(tb, 9)), principal(a, b), same, rgrid_key)
    if key not in _C:
        lo, hi, st = rgrid_key
        r = lo + st*(np.arange(int(round((hi - lo)/st))) + 0.5)
        _C[key] = (r, Dpsi(r, a, b), Gpsi(r, a, b) if same else None)
    return _C[key]

def cinterp(x, xp, fp): return np.interp(x, xp, fp.real) + 1j*np.interp(x, xp, fp.imag)

def pred_short(a, b, D, nt=80, nx=401):
    """U = <int_{-1}^{1} (R - 1) dx>, V = <int_{-1}^{1} (R - 1) e^{2 pi i x} dx>, x = unfolded lag (vartheta_a/pi), average over
    the smooth density of b's zeros in the window.  R - 1 = Re[D_psi(1 + i(r - D)) + osc]/(2 l_a l_b); osc only for D = 0, same modulus."""
    lo, hi = window(a, b, D, T0P, MARG)
    t = lo + (hi - lo)*(np.arange(nt) + 0.5)/nt
    la = ell(a, t); lb = ell(b, t + D); wt = lb/lb.sum()
    r, Dv, Gv = terms(a, b, (-D - 2.6, -D + 2.6, 0.01))
    x = np.linspace(-1, 1, nx); U = 0.0; V = 0.0; Ud = 0.0; Vd = 0.0
    osc = (a[0] == b[0]) and D == 0 and a != b
    E = Eab(a, b, t) if osc else None
    for i in range(nt):
        lag = PI*x/la[i] - D
        c = cinterp(lag, r, Dv); cd = c.real.copy()
        tot = cd.astype(complex)
        if osc:
            g = np.interp(lag, r, Gv.real); o = E[i]*np.exp(-2j*PI*x)*g
            tot = cd + 0.5*(o + np.conj(o))          # Re o, kept as a real function of x
        f = tot.real/(2*la[i]*lb[i])
        U += wt[i]*np.trapezoid(f, x); V += wt[i]*np.trapezoid(f*np.exp(2j*PI*x), x); Ud += wt[i]*np.trapezoid(cd/(2*la[i]*lb[i]), x); Vd += wt[i]*np.trapezoid(cd/(2*la[i]*lb[i])*np.exp(2j*PI*x), x)
    return float(U), complex(V), float(Ud), complex(Vd)

def pred_kosc(a, b):
    """oscillating part of cov(S_a, S_b) at D = 0, same modulus: (1/(8 pi^2 l^2)) Re[E_ab] |L(1, psi)|^2 A_psi(0), window average"""
    lo, hi = window(a, b, 0.0, T0S, 1.0); t = np.linspace(lo, hi, 400)
    g = float(Gpsi(np.array([1e-6]), a, b)[0].real)
    return float(np.mean(Eab(a, b, t).real/(8*PI**2*ell(a, t)*ell(b, t))))*g

def pred_lag(a, b, edges=LAGEDGES, T0=T0P, nt=200, st=0.02, self_pair=False):
    """per bin of the lag r = gamma_a - gamma_b: E0 (pairs expected under independence) and the predicted excess"""
    lo = T0; hi = min(TOP[a[0]], TOP[b[0]]) - MARG - (edges[-1] if True else 0)
    tt = np.arange(lo, hi, 0.5) + 0.25
    db = ell(b, tt)/PI
    E0 = np.array([np.sum(db*(theta(a, tt + e1) - theta(a, tt + e0))/PI)*0.5 for e0, e1 in zip(edges[:-1], edges[1:])])
    r, Dv, Gv = terms(a, b, (float(edges[0]), float(edges[-1]), st))
    exc = np.zeros(len(edges) - 1); t = lo + (hi - lo)*(np.arange(nt) + 0.5)/nt
    same = a[0] == b[0]
    osc = np.zeros(len(r))
    if same:
        E = Eab(a, b, t) if a != b else np.ones(nt)
        for i in range(nt):
            osc += (E[i]*np.exp(-2j*(theta(a, t[i] + r) - theta(a, t[i])))).real
        osc = osc/nt*Gv.real
    dens = (Dv.real + osc)/(2*PI**2)
    for k, (e0, e1) in enumerate(zip(edges[:-1], edges[1:])):
        m = (r > e0) & (r < e1); exc[k] = dens[m].sum()*st*(hi - lo)
    return E0, exc, (lo, hi)

# ------------------------------------------------------------------ data statistics
def load_zeros(scratch):
    fn = os.path.join(scratch, 'zeros222.npz')
    if not os.path.exists(fn): usage('missing %s: run mode zeros first' % fn)
    d = np.load(fn); return {(int(k.split('_')[1]), int(k.split('_')[2])): d[k] for k in d.files}

def boot_cov(x, y, nb, rng):
    """covariance of two series sampled on a regular grid, block bootstrap with nb samples per block"""
    n = (len(x)//nb)*nb; X = x[:n].reshape(-1, nb); Y = y[:n].reshape(-1, nb)
    sx, sy, sxy = X.sum(1), Y.sum(1), (X*Y).sum(1); B = len(sx)
    c = sxy.sum()/n - sx.sum()/n*sy.sum()/n
    idx = rng.integers(0, B, size=(NBOOT, B))
    cb = sxy[idx].sum(1)/n - sx[idx].sum(1)/n*sy[idx].sum(1)/n
    vx = (X*X).sum()/n - (sx.sum()/n)**2; vy = (Y*Y).sum()/n - (sy.sum()/n)**2
    return float(c), float(cb.std()), float(vx), float(vy), B

def scov(Z, a, b, D, rng):
    lo, hi = window(a, b, D, T0S, 1.0)
    t = np.arange(lo, hi, STEP)
    return boot_cov(Sfun(a, Z[a], t), Sfun(b, Z[b], t + D), int(round(BLOCK/STEP)), rng) + (lo, hi)

def short_stat(Z, a, b, D, rng):
    """per zero of b (moved to gamma_b - D) in the window: n = number of a-zeros with |x| < 1, v = sum e^{2 pi i x},
    x = (vartheta_a(gamma_a) - vartheta_a(gamma_b - D))/pi.  U = mean(n) - 2, V = mean(v).  Block bootstrap over blocks of height BLOCK."""
    lo, hi = window(a, b, D, T0P, MARG)
    tb = Z[b] - D; tb = tb[(tb >= lo) & (tb <= hi)]
    xa = theta(a, Z[a])/PI; xb = theta(a, tb)/PI
    i0 = np.searchsorted(xa, xb - 1, 'left'); i1 = np.searchsorted(xa, xb + 1, 'right')
    ce = np.concatenate([[0], np.cumsum(np.exp(2j*PI*xa))])
    n = (i1 - i0).astype(float); v = (ce[i1] - ce[i0])*np.exp(-2j*PI*xb)
    blk = ((tb - lo)//BLOCK).astype(int); B = blk.max() + 1
    cn = np.bincount(blk, minlength=B).astype(float); sn = np.bincount(blk, weights=n, minlength=B)
    svr = np.bincount(blk, weights=v.real, minlength=B); svi = np.bincount(blk, weights=v.imag, minlength=B)
    idx = rng.integers(0, B, size=(NBOOT, B)); N = cn[idx].sum(1)
    Ub = sn[idx].sum(1)/N - 2; Vr = svr[idx].sum(1)/N; Vi = svi[idx].sum(1)/N
    # nearest neighbour of each b-zero among the a-zeros (unfolded by a) against the superposition formula from a's own gaps
    j = np.searchsorted(xa, xb); u = np.minimum(xb - xa[j - 1], xa[j] - xb)
    ja = (Z[a] >= lo) & (Z[a] <= hi); s = np.diff(xa[ja])
    us = np.sort(u); F = 1 - np.array([np.maximum(s - 2*x, 0).sum() for x in us[::7]])/s.sum()
    emp = (np.arange(len(us))[::7] + 0.5)/len(us)
    return dict(N=int(len(tb)), U=float(n.mean() - 2), U_se=float(Ub.std()), V=[float(v.real.mean()), float(v.imag.mean())],
                V_se=[float(Vr.std()), float(Vi.std())], ks=float(np.abs(emp - F).max()), mean_u=float(u.mean()),
                mean_u_pred=float((s*s).sum()/(4*s.sum())), frac_u_lt_0p1=float(np.mean(u < 0.1)),
                frac_pred=float(1 - np.maximum(s - 0.2, 0).sum()/s.sum()), window=[lo, hi])

def lag_stat(Z, a, b, edges, T0, rng, E0, exc, win):
    lo, hi = win
    tb = Z[b][(Z[b] >= lo) & (Z[b] <= hi)]
    idx = np.stack([np.searchsorted(Z[a], tb + e) for e in edges], axis=1)
    cnt = np.diff(idx, axis=1).astype(float)
    blk = ((tb - lo)//BLOCK).astype(int); B = blk.max() + 1
    cb = np.zeros((B, cnt.shape[1])); np.add.at(cb, blk, cnt)
    yp = exc/E0
    def fit(c):
        ym = c/E0 - 1; A = np.column_stack([np.ones(len(yp)), yp]); co = np.linalg.lstsq(A, ym, rcond=None)[0]
        return co[1], co[0], float(np.sum(ym*yp)/np.sum(yp*yp)), ym
    sl, ic, sl0, ym = fit(cb.sum(0))
    bs = np.array([fit(cb[rng.integers(0, B, B)].sum(0)*1.0)[:3] for _ in range(300)])
    return dict(N=int(len(tb)), y_meas=ym.tolist(), y_pred=yp.tolist(), slope=float(sl), slope_se=float(bs[:, 0].std()), intercept=float(ic),
                intercept_se=float(bs[:, 1].std()), slope_origin=sl0, slope_origin_se=float(bs[:, 2].std()),
                corr=float(np.corrcoef(ym, yp)[0, 1]), rms_pred=float(np.sqrt(np.mean(yp**2))), rms_resid=float(np.sqrt(np.mean((ym - yp)**2))),
                rms_meas=float(np.sqrt(np.mean(ym**2))))

def ols(x, y):
    A = np.column_stack([np.ones(len(y)), x]); co = np.linalg.lstsq(A, y, rcond=None)[0]
    res = y - A @ co; s2 = float(res @ res)/max(len(y) - 2, 1); se = np.sqrt(np.diag(s2*np.linalg.inv(A.T @ A)))
    return float(co[1]), float(se[1]), float(co[0]), float(se[0])

# ------------------------------------------------------------------ modes
def theory():
    t0 = time.time(); out = {}
    # kappa against round 217
    th = json.load(open(os.path.join(DATA, 'r217_theory.json'))); old = {r['name']: r['kappa'] for r in th['objects']}
    chk = [('family q=13 k=3 (order 4)', (13, 3), (13, 9), 0.0), ('shift q=5 D=231.4', (5, 1), (5, 1), 231.4), ('cross q=5 k=1 x q=7 k=4', (5, 1), (7, 4), 0.0),
           ('family q=7 k=1 (order 6)', (7, 1), (7, 5), 0.0), ('shift q=13 k=1 D=280.7', (13, 1), (13, 1), 280.7), ('control q=5 k=1 x q=7 k=1 D=120.0', (5, 1), (7, 1), 120.0)]
    mx = 0.0
    for nm, a, b, D in chk:
        k = kappa(a, b, D); mx = max(mx, abs(k - old[nm])); print('kappa %-36s %+.6f  round 217 %+.6f' % (nm, k, old[nm]))
    k5 = kappa((5, 1), (5, 3), 0.0); print('kappa mod-5 family %+.6f (round 217: -0.459798)' % k5); mx = max(mx, abs(k5 + 0.459798))
    out['kappa_vs_r217_max'] = mx
    global SEL
    if '--select' in sys.argv:
        Ds = np.round(np.arange(25.0, 300.05, 0.1), 1); ks = kappa_scan(ZETA, ZETA, Ds)
        third = [np.nonzero((Ds >= lo) & (Ds < hi))[0] for lo, hi in ((25, 162.5), (162.5, 300.1))]
        zs = [float(Ds[np.argmax(ks)]), float(Ds[np.argmin(ks)])] + [float(Ds[i[np.argmin(np.abs(ks[i]))]]) for i in third]
        Dc = np.round(np.arange(-60.0, 60.05, 0.1), 1); kc = kappa_scan(ZETA, (5, 1), Dc)
        zc = [float(Dc[np.argmax(kc)]), float(Dc[np.argmin(kc)])]
        print('SELECT zeta_shifts', zs, 'zeta_chi5_shifts', zc); out['select'] = dict(zeta_shifts=zs, zeta_chi5_shifts=zc)
        if SEL['zeta_shifts']: assert SEL == out['select'], 'selection differs from the frozen lists'
        SEL = out['select']
    rows = []
    for ob in objects():
        a, b, D = ob['reps'][0]
        kap = kappa(a, b, D); kreps = [kappa(*r) for r in ob['reps']]
        # predictions per replica; the object's value is the mean (for V: V_1 and conj(V_2), since the mirror replica has x -> -x)
        ko = [pred_kosc(*r[:2]) if ob['kind'] == 'same' else 0.0 for r in ob['reps']]; kosc = float(np.mean(ko))
        ps = [pred_short(*r) for r in ob['reps']]
        cj = lambda i, v: v if i == 0 else np.conj(v)
        U = float(np.mean([x[0] for x in ps])); Ud = float(np.mean([x[2] for x in ps]))
        V = complex(np.mean([cj(i, x[1]) for i, x in enumerate(ps)])); Vd = complex(np.mean([cj(i, x[3]) for i, x in enumerate(ps)]))
        row = dict(name=ob['name'], kind=ob['kind'], reps=[[list(r[0]), list(r[1]), r[2]] for r in ob['reps']], kappa=kap, kappa_rep_spread=max(kreps) - min(kreps),
                   cov_pred=kap/PI**2 + kosc, cov_osc=kosc, cov_osc_reps=ko, U_pred=U, V_pred=[V.real, V.imag], U_pred_diag=Ud, V_pred_diag=[Vd.real, Vd.imag],
                   U_pred_reps=[x[0] for x in ps], V_pred_reps=[[x[1].real, x[1].imag] for x in ps])
        if ob['kind'] in ('same', 'zetaL', 'cross') and D == 0:
            Q, tb = psi_tab(a, b)
            import mpmath as mp
            d = Dpsi(np.array([1e-7]), a, b)[0]; row['D_psi_1'] = [d.real, d.imag]
            L1 = Lpsi(np.array([1 + 1e-7j]), a, b)[0]; row['L_1_psi'] = [L1.real, L1.imag]
            if ob['kind'] == 'same':
                row['G_0'] = float(Gpsi(np.array([1e-7]), a, b)[0].real); row['W_a_conjW_b'] = [float((rootW(a)*np.conj(rootW(b))).real), float((rootW(a)*np.conj(rootW(b))).imag)]
                row['parity'] = [par(a), par(b)]
        rows.append(row)
        print('%-36s kappa %+.4f (rep spread %.0e) cov_pred %+.5f (osc %+.5f)  U_pred %+.4f (diag %+.4f)  V_pred %+.4f %+.4fi' % (
            ob['name'], kap, row['kappa_rep_spread'], row['cov_pred'], kosc, U, Ud, V.real, V.imag), flush=True)
    out['objects'] = rows
    lag = []
    for a, b in LAGPAIRS:
        E0, exc, win = pred_lag(a, b)
        lag.append(dict(pair=[list(a), list(b)], E0=E0.tolist(), y_pred=(exc/E0).tolist(), window=list(win)))
        print('lag %s x %s: rms predicted excess %.4f, max |.| %.4f, pairs per bin %.0f' % (name(a), name(b), np.sqrt(np.mean((exc/E0)**2)), np.abs(exc/E0).max(), E0.mean()), flush=True)
    out['lag'] = lag; out['seconds'] = time.time() - t0
    json.dump(out, open(os.path.join(DATA, 'r222_theory.json'), 'w'), indent=1)
    print('theory done in %.0f s' % out['seconds'])

def lagr(Zc, i, x): return R.lag(Zc, i, x)

def zeros_from_grid(t, Z):
    """sign changes refined on the 4-point Lagrange interpolant (bisection, 45 steps) + pairs of zeros inside one grid cell
    (interpolant changes sign inside a cell whose ends have equal sign)."""
    h = t[1] - t[0]; n = len(t)
    i = np.nonzero(Z[:-1]*Z[1:] < 0)[0]; i = i[(i >= 1) & (i < n - 2)]
    lo = np.zeros(len(i)); hi = np.ones(len(i)); flo = Z[i]
    for _ in range(45):
        mid = 0.5*(lo + hi); fm = lagr(Z, i, mid); left = fm*flo > 0
        lo = np.where(left, mid, lo); hi = np.where(left, hi, mid)
    z = list(t[i] + 0.5*(lo + hi)*h)
    j = np.nonzero(Z[:-1]*Z[1:] > 0)[0]; j = j[(j >= 1) & (j < n - 2)]
    fr = np.linspace(0, 1, 21)[1:-1]; close = 0
    vals = np.stack([lagr(Z, j, f) for f in fr], axis=1)
    bad = np.nonzero((vals*Z[j][:, None] < 0).any(axis=1))[0]
    for b in bad:
        f = np.concatenate([[0.0], fr, [1.0]]); v = np.concatenate([[Z[j[b]]], vals[b], [Z[j[b] + 1]]])
        for k in np.nonzero(v[:-1]*v[1:] < 0)[0]:
            a_, b_ = f[k], f[k + 1]
            for _ in range(45):
                m = 0.5*(a_ + b_)
                if lagr(Z, np.array([j[b]]), m)[0]*v[k] > 0: a_ = m
                else: b_ = m
            z.append(t[j[b]] + 0.5*(a_ + b_)*h); close += 1
    return np.sort(np.array(z)), close

def Zmp(c, t):
    import mpmath as mp
    q, k = c; a = par(c); t = mp.mpf(t)
    th = t/2*mp.log(mp.mpf(q)/mp.pi) + mp.im(mp.loggamma(mp.mpf(1)/4 + mp.mpf(a)/2 + 1j*t/2))
    W = complex(rootW(c)); om = mp.sqrt(mp.mpc(W.real, W.imag))
    return mp.re(mp.exp(1j*th)*R.L_mp(mp.mpc(0.5, t), R.mp_chi(q, k))/om)

def zeros_mode(scratch, d206, d217):
    import mpmath as mp
    t0 = time.time(); ok = True; out = {}
    def line(nm, cond, txt):
        nonlocal ok
        ok = ok and bool(cond); print('%s %s  %s' % (nm, 'PASS' if cond else 'FAIL', txt), flush=True)
    Z = {ZETA: np.loadtxt(ZEROFILE)}
    d = np.load(os.path.join(d206, 'grid_8000_0.025.npz')); lists = {}
    out['close_pairs'] = {}
    for c, z in (((5, 1), d['z1']), ((5, 3), d['z2'])):
        Z[c], cl = zeros_from_grid(d['t'], z); out['close_pairs'][name(c)] = cl
    for q in (7, 13):
        t, G, im = R.grid(d217, q, int(TOP[q]))
        for k in sorted(G):
            Z[(q, k)], cl = zeros_from_grid(t, G[k]); out['close_pairs'][name((q, k))] = cl
    np.savez(os.path.join(scratch, 'zeros222.npz'), **{'z_%d_%d' % c: z for c, z in Z.items()})
    print('zeros in one grid cell (pairs counted twice):', {k: v for k, v in out['close_pairs'].items() if v})
    # V1 first zeros
    mp.mp.dps = 20
    f1 = {}
    for c in ((5, 1), (5, 3), (7, 1), (13, 1), (13, 11)):
        g = float(mp.findroot(lambda x: Zmp(c, x), Z[c][0])); f1[name(c)] = [g, float(Z[c][0])]
    out['first_zeros'] = f1; out['chi5_1_second_zero'] = float(Z[(5, 1)][1])
    e1 = max(abs(v[0] - v[1]) for v in f1.values())
    line('V1', abs(Z[ZETA][0] - 14.134725141734693) < 1e-9 and e1 < 1e-6 and abs(f1['chi5_1'][0] - 6.18357819) < 1e-7 and abs(Z[(5, 1)][1] - 8.45722917) < 1e-7,
         'first zeros: zeta %.9f; mpmath chi5_1 %.8f (second zero of the list %.8f), chi5_3 %.8f, chi7_1 %.8f, chi13_1 %.8f; grid lists differ by at most %.1e' % (
             Z[ZETA][0], f1['chi5_1'][0], Z[(5, 1)][1], f1['chi5_3'][0], f1['chi7_1'][0], f1['chi13_1'][0], e1))
    # V2 counts and S
    rows = []; worst = 0.0; wm = 0.0
    for c in sorted(Z):
        top = TOP[c[0]]; Ts = np.array([top*f for f in (0.1, 0.25, 0.5, 0.75, 1.0)])
        S = Sfun(c, Z[c], Ts); tt = np.arange(T0S, top, STEP); Sall = Sfun(c, Z[c], tt)
        rows.append(dict(char=name(c), n=int(np.sum(Z[c] <= top)), S_at=S.tolist(), S_mean=float(Sall.mean()), S_var=float(Sall.var()), S_max=float(np.abs(Sall).max()), s0=s0(c)))
        worst = max(worst, float(np.abs(Sall).max())); wm = max(wm, abs(float(Sall.mean())))
        print('  %-9s zeros below %5.0f: %5d   S at 5 heights %s  mean S %+.4f  var S %.4f  max |S| %.3f' % (name(c), top, rows[-1]['n'], np.round(S, 2), Sall.mean(), Sall.var(), np.abs(Sall).max()))
    out['counts'] = rows
    line('V2', worst < 2.0 and wm < 0.03, 'N(t) - vartheta(t)/pi + s0 on the whole grid of every list: max |S| %.3f (< 2), max |mean S| %.4f (< 0.03)' % (worst, wm))
    # V3 spacings
    sp = []; 
    for c in sorted(Z):
        z = Z[c][(Z[c] > 100) & (Z[c] < TOP[c[0]])]; s = np.diff(theta(c, z))/PI
        sp.append(dict(char=name(c), mean=float(s.mean()), var=float(s.var()), min=float(s.min()), frac_lt_0p2=float(np.mean(s < 0.2))))
    out['spacings'] = sp
    line('V3', all(abs(x['mean'] - 1) < 0.002 and 0.14 < x['var'] < 0.19 for x in sp), 'unfolded spacings above 100: mean in [%.4f, %.4f], variance in [%.4f, %.4f] (GUE 0.178), smallest %.4f' % (
        min(x['mean'] for x in sp), max(x['mean'] for x in sp), min(x['var'] for x in sp), max(x['var'] for x in sp), min(x['min'] for x in sp)))
    # V4 L on Re s = 1 against mpmath
    w = 0.0
    for a, b in (((5, 1), (5, 3)), ((13, 1), (13, 2)), ((5, 1), (7, 4)), (ZETA, (13, 5))):
        Q, tb = psi_tab(a, b); ma = [mp.mpc(complex(x)) for x in tb]
        for r in (0.37, -7.3, 19.9):
            ref = complex(R.L_mp(mp.mpc(1, r), ma)) if True else 0
            w = max(w, abs(ref - Lpsi(np.array([1 + 1j*r]), a, b)[0]))
    dref = complex(mp.diff(lambda s: mp.log(R.L_mp(s, [mp.mpc(complex(x)) for x in psi_tab((5, 1), (5, 3))[1]])), mp.mpc(1, 0.37), 2))
    p = R.primes(100000); ps = psi_tab((5, 1), (5, 3))[1][p % 5]; z = ps*np.exp(-(1 + 0.37j)*np.log(p))
    dref -= np.sum(np.log(p)**2*z**2/(1 - z)**2); dmine = Dpsi(np.array([0.37]), (5, 1), (5, 3))[0]
    out['V4'] = dict(L_diff=w, D_diff=abs(dref - dmine))
    line('V4', w < 1e-6 and abs(dref - dmine) < 5e-4, 'L(1 + ir, psi) against mpmath (12 values; table in double precision): %.1e; D_psi(1 + 0.37i) against mpmath diff with primes to 1e5: %.1e (tail bound of the sum to 3e4: 4e-4)' % (w, abs(dref - dmine)))
    # V5 kappa
    th = json.load(open(os.path.join(DATA, 'r222_theory.json')))
    line('V5', th['kappa_vs_r217_max'] < 1e-6, 'kappa against 7 values of round 217: max diff %.1e' % th['kappa_vs_r217_max'])
    # V6 classical case: pair correlation of the zeta zeros (Bogomolny-Keating), lags 0.25 .. 20.25 in bins of 0.5
    rng = np.random.default_rng(6)
    edges = np.arange(0.25, 20.3, 0.5)
    E0, exc, win = pred_lag(ZETA, ZETA, edges=edges, T0=1000.0, st=0.005)
    ls = lag_stat(Z, ZETA, ZETA, edges, 1000.0, rng, E0, exc, win)
    out['V6'] = ls
    line('V6', abs(ls['slope'] - 1) < 0.1 and ls['corr'] > 0.9, 'zeta against itself, %d zeros, 40 lag bins: slope %.3f +- %.3f, intercept %+.4f, corr %.3f, rms predicted %.4f, rms residual %.4f' % (
        ls['N'], ls['slope'], ls['slope_se'], ls['intercept'], ls['corr'], ls['rms_pred'], ls['rms_resid']))
    out['seconds'] = time.time() - t0
    json.dump(out, open(os.path.join(DATA, 'r222_validate.json'), 'w'), indent=1)
    print('VALIDATION', 'PASS' if ok else 'FAIL', '(%.0f s)' % out['seconds'])
    if not ok: sys.exit(1)

def run(scratch):
    t0 = time.time(); Z = load_zeros(scratch); rng = np.random.default_rng(222)
    th = json.load(open(os.path.join(DATA, 'r222_theory.json'))); pred = {r['name']: r for r in th['objects']}
    rows = []
    for ob in objects():
        p = pred[ob['name']]; cs = []; sh = []
        for (a, b, D) in ob['reps']:
            c, se, vx, vy, B, lo, hi = scov(Z, a, b, D, rng); cs.append((c, se, vx, vy, B, lo, hi))
            sh.append(short_stat(Z, a, b, D, rng))
        n = len(cs); cov = float(np.mean([c[0] for c in cs])); se = float(np.sqrt(sum(c[1]**2 for c in cs))/n)
        rho = float(np.mean([c[0]/math.sqrt(c[2]*c[3]) for c in cs]))
        U = float(np.mean([s['U'] for s in sh])); Use = float(np.sqrt(sum(s['U_se']**2 for s in sh))/n)
        # V: the mirror replica predicts the conjugate; combine V_1 and conj(V_2)
        Vc = [complex(*s['V']) for s in sh]; V = (Vc[0] + (np.conj(Vc[1]) if n > 1 else 0))/n
        Vse = [float(np.sqrt(sum(s['V_se'][i]**2 for s in sh))/n) for i in (0, 1)]
        row = dict(name=ob['name'], kind=ob['kind'], kappa=p['kappa'], cov_pred=p['cov_pred'], cov=cov, cov_se=se, corr_coef=rho, var_S=[[c[2], c[3]] for c in cs],
                   blocks=[c[4] for c in cs], windows=[[c[5], c[6]] for c in cs], cov_reps=[c[0] for c in cs],
                   U_pred=p['U_pred'], U=U, U_se=Use, V_pred=p['V_pred'], V=[V.real, V.imag], V_se=Vse, short=sh)
        rows.append(row)
        print('%-36s cov %+.5f +- %.5f pred %+.5f (z %+.1f) rho %+.3f | U %+.4f +- %.4f pred %+.4f | V %+.4f%+.4fi +- %.4f pred %+.4f%+.4fi | KS %.4f' % (
            ob['name'], cov, se, p['cov_pred'], (cov - p['cov_pred'])/se, rho, U, Use, p['U_pred'], V.real, V.imag, Vse[0], p['V_pred'][0], p['V_pred'][1], max(s['ks'] for s in sh)), flush=True)
    res = dict(rows=rows, rules={}); Rr = res['rules']
    # R1
    P1 = [r for r in rows if r['kind'] != 'control']
    x = np.array([r['cov_pred'] for r in P1]); y = np.array([r['cov'] for r in P1]); se = np.array([r['cov_se'] for r in P1])
    sl, slse, ic, icse = ols(x, y); z = (y - x)/se
    res['R1'] = dict(n=len(P1), slope=sl, slope_se=slse, intercept=ic, intercept_se=icse, corr=float(np.corrcoef(x, y)[0, 1]), z_rms=float(np.sqrt(np.mean(z*z))),
                     n_within=int(np.sum(np.abs(y - x) <= np.maximum(3*se, 0.004))), sign_n=int(np.sum(np.abs(x) >= 0.015)), sign_ok=int(np.sum((np.abs(x) >= 0.015) & (x*y > 0))),
                     rms_about_pred=float(np.sqrt(np.mean((y - x)**2))), rms_about_zero=float(np.sqrt(np.mean(y*y))))
    Rr['R1a'] = bool(res['R1']['n_within'] >= 0.9*len(P1))
    Rr['R1b'] = bool(abs(sl - 1) <= max(3*slse, 0.10) and abs(ic) <= max(3*icse, 0.002))
    Rr['R1c'] = bool(res['R1']['sign_ok'] == res['R1']['sign_n'])
    Rr['R1d'] = bool(res['R1']['rms_about_pred'] < 0.5*res['R1']['rms_about_zero'])
    # R2 short distance, D = 0 objects of two different lists
    P2 = [r for r in rows if r['kind'] in ('zetaL', 'same', 'cross') and 'D=' not in r['name']]
    x = np.array([r['U_pred'] for r in P2]); y = np.array([r['U'] for r in P2]); se = np.array([r['U_se'] for r in P2])
    sl, slse, ic, icse = ols(x, y); big = np.abs(x) >= 0.03
    res['R2U'] = dict(n=len(P2), slope=sl, slope_se=slse, intercept=ic, intercept_se=icse, corr=float(np.corrcoef(x, y)[0, 1]), n_big=int(big.sum()), sign_ok=int(np.sum(big & (x*y > 0))),
                      n_within=int(np.sum(np.abs(y - x) <= np.maximum(3*se, 0.01))), median_se=float(np.median(se)), z_rms=float(np.sqrt(np.mean(((y - x)/se)**2))),
                      z_rms_null=float(np.sqrt(np.mean((y/se)**2))))
    Rr['R2a'] = bool(abs(sl - 1) <= max(3*slse, 0.25) and abs(ic) <= max(3*icse, 0.01))
    Rr['R2b'] = bool(res['R2U']['sign_ok'] >= math.ceil(0.9*res['R2U']['n_big']))
    Rr['R2c'] = bool(res['R2U']['n_within'] >= 0.9*len(P2))
    # oscillating term: every replica of the same-modulus objects against its own prediction (the mirror replica of a pair of
    # different parities has another E_ab, so the replicas are not averaged here); diagonal part of replica 2 = conj of replica 1
    vp, vm, vs, alt = [], [], [], []
    for r in [r for r in P2 if r['kind'] == 'same']:
        p = pred[r['name']]; L1 = complex(*p['L_1_psi']); vd = complex(*p['V_pred_diag'])
        for i, (sh, pv) in enumerate(zip(r['short'], p['V_pred_reps'])):
            pv = complex(*pv); d_ = vd if i == 0 else np.conj(vd); ph = np.conj(L1)**2/abs(L1)**2 if i == 0 else L1**2/abs(L1)**2
            vp.append(pv); vm.append(complex(*sh['V'])); vs.append(math.hypot(*sh['V_se'])); alt.append(d_ + (pv - d_)*ph)
    vp, vm, vs, alt = np.array(vp), np.array(vm), np.array(vs), np.array(alt)
    proj = float(np.sum((vm*np.conj(vp)).real)/np.sum(np.abs(vp)**2)); quad = float(np.sum((vm*np.conj(vp)).imag)/np.sum(np.abs(vp)**2))
    pse = float(np.sqrt(np.sum(np.abs(vp)**2*vs**2/2))/np.sum(np.abs(vp)**2))
    proj2 = float(np.sum((vm*np.conj(alt)).real)/np.sum(np.abs(alt)**2))
    res['R2V'] = dict(n=len(vp), slope=proj, quadrature=quad, se=pse, slope_H2=proj2, n_big=int(np.sum(np.abs(vp) >= 0.02)),
                      n_phase_ok=int(np.sum((np.abs(vp) >= 0.02) & ((vm*np.conj(vp)).real > 0))), rms_V_pred=float(np.sqrt(np.mean(np.abs(vp)**2))),
                      V_pred=[[x.real, x.imag] for x in vp], V_meas=[[x.real, x.imag] for x in vm], V_se=vs.tolist())
    Rr['R2d'] = bool(abs(proj - 1) <= max(3*pse, 0.25) and abs(quad) <= max(3*pse, 0.25))
    PX = [r for r in P2 if r['kind'] != 'same']
    zz = np.array([[(r['V'][0] - r['V_pred'][0])/r['V_se'][0], (r['V'][1] - r['V_pred'][1])/r['V_se'][1]] for r in PX]).ravel()
    res['R2V_null'] = dict(n=len(zz), z_rms=float(np.sqrt(np.mean(zz*zz))), n_gt3=int(np.sum(np.abs(zz) > 3)), z_mean=float(zz.mean()))
    Rr['R2e'] = bool(res['R2V_null']['n_gt3'] <= 1 and abs(zz.mean()) <= 3/math.sqrt(len(zz)))
    # shifted objects (D != 0, controls included): the same statistic at a long lag
    PG = [r for r in rows if r not in P2]
    x = np.array([r['U_pred'] for r in PG]); y = np.array([r['U'] for r in PG]); se = np.array([r['U_se'] for r in PG])
    sl, slse, ic, icse = ols(x, y)
    res['R2g'] = dict(n=len(PG), slope=sl, slope_se=slse, intercept=ic, intercept_se=icse, corr=float(np.corrcoef(x, y)[0, 1]), z_rms=float(np.sqrt(np.mean(((y - x)/se)**2))))
    Rr['R2g'] = bool(abs(sl - 1) <= max(3*slse, 0.25) and abs(ic) <= max(3*icse, 0.01))
    # lag-resolved
    lags = []
    for (a, b), pl in zip(LAGPAIRS, th['lag']):
        assert pl['pair'] == [list(a), list(b)]
        E0 = np.array(pl['E0']); exc = np.array(pl['y_pred'])*E0; win = tuple(pl['window']); ls = lag_stat(Z, a, b, LAGEDGES, T0P, rng, E0, exc, win); ls['pair'] = name(a) + ' x ' + name(b); lags.append(ls)
        print('lag %-22s N %d slope %.3f +- %.3f (through origin %.3f +- %.3f) intercept %+.4f corr %.3f rms pred %.4f resid %.4f meas %.4f' % (
            ls['pair'], ls['N'], ls['slope'], ls['slope_se'], ls['slope_origin'], ls['slope_origin_se'], ls['intercept'], ls['corr'], ls['rms_pred'], ls['rms_resid'], ls['rms_meas']), flush=True)
    res['lags'] = lags
    npass = sum(abs(l['slope'] - 1) <= max(3*l['slope_se'], 0.2) for l in lags); res['R2f_pass'] = [int(npass), len(lags)]
    Rr['R2f'] = bool(npass >= len(lags) - 2 and np.median([l['corr'] for l in lags]) >= 0.7)
    # R3 controls
    C = [r for r in rows if r['kind'] == 'control']
    zc = np.array([r['cov']/r['cov_se'] for r in C]); zu = np.array([(r['U'] - r['U_pred'])/r['U_se'] for r in C])
    res['R3'] = dict(n=len(C), z_cov=zc.tolist(), z_U=zu.tolist(), max_abs_cov=float(max(abs(r['cov']) for r in C)))
    Rr['R3'] = bool(np.sum(np.abs(zc) > 3) <= 1 and abs(zc.mean()) <= 3/math.sqrt(len(zc)) and np.sum(np.abs(zu) > 3) <= 1)
    # R4 nearest neighbours
    ks = np.array([max(s['ks'] for s in r['short']) for r in P2]); du = np.array([max(abs(s['mean_u'] - s['mean_u_pred']) for s in r['short']) for r in P2])
    fr = np.array([s['frac_u_lt_0p1'] for r in P2 for s in r['short']])
    frp = float(np.mean([s['frac_pred'] for r in P2 for s in r['short']]))
    res['R4'] = dict(ks_max=float(ks.max()), ks_median=float(np.median(ks)), mean_u_dev_max=float(du.max()), frac_min=float(fr.min()), frac_max=float(fr.max()), frac_pred=frp)
    Rr['R4'] = bool(ks.max() <= 0.03 and du.max() <= 0.01 and fr.min() >= 0.17 and fr.max() <= 0.23)
    res['seconds'] = time.time() - t0
    json.dump(res, open(os.path.join(DATA, 'r222_run.json'), 'w'), indent=1)
    for k in ('R1', 'R2U', 'R2V', 'R2V_null', 'R2g', 'R2f_pass', 'R3', 'R4'): print(k, res[k])
    for k in sorted(Rr): print('%s %s' % (k, 'PASS' if Rr[k] else 'FAIL'))
    print('run done in %.0f s' % res['seconds'])

if __name__ == '__main__':
    if len(sys.argv) < 2: usage('missing mode')
    m = sys.argv[1]
    if m == 'theory': theory()
    elif m == 'zeros':
        if len(sys.argv) < 5: usage('zeros needs <scratch> <r206dir> <r217dir>')
        zeros_mode(*sys.argv[2:5])
    elif m == 'run':
        if len(sys.argv) < 3: usage('run needs <scratch>')
        run(sys.argv[2])
    else: usage('unknown mode %r' % m)
