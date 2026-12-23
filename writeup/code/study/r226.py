#!/usr/bin/env python3
"""Round 226: two local laws of round 222 put right.
 (1) zeta self pair correlation: r222.py kept Re G(r) in the swap term Re[e^{-2i(theta(t+r)-theta(t))} G(r)], G = |zeta(1+ir)|^2 A(ir);
     A(ir) is complex, the term -sin(.) Im G was missing.
 (2) nearest-neighbour law of two zero lists to first order in the cross cluster function c = R_ab - 1 (unfolded by a, density 1):
       P(u > x) = E_a(0; 2x) (1 + delta(x)),   delta(x) = int c(y) w_x(y) dy,   w_x = S^{-1} m_x,
       m_x(y) = rho_J(y) - 1 outside J = [-x, x], -1 inside;  rho_J = density of the sine process given J empty
              = 1 + int int_J K(y,s) (1 - K_J)^{-1}(s,t) K(t,y);  S^{-1}: Fourier multiplier 1/min(|k|/2pi, 1).
     E_a(0; 2x) is taken from the gaps of list a (exact for an independent uniform point).
Derivation: notes/LOCAL_LAWS_23DEC.md.  Registration: writeup/data/study/preregister/round226.txt.

Usage: r226.py selftest                  code against exact constants (PASS/FAIL, exit 1 on failure)
       r226.py pc <scratch> <1|2>        zeta pair correlation on zeros 1-20000 (1) or 20001-40000 (2) -> r226_pc<h>.json
       r226.py null <scratch>            null calibration of sqrt(N) * Kolmogorov distance (mirrored lists) -> r226_null.json
       r226.py theory <scratch>          predictions (no statistic between two lists) -> r226_theory.json
       r226.py thresholds                rule thresholds from r226_null.json and r226_theory.json -> r226_thresholds.json
       r226.py run <scratch>             blind statistics and rules -> r226_run.json
<scratch> holds zeros222.npz (written by `r222.py zeros`)."""
import sys, os, json, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
DATA = os.path.join(HERE, '..', '..', 'data', 'study')
PI = math.pi; ZETA = (1, 0)
DY, MBIG, YMAX, XMAX, NGL = 0.02, 32768, 10.0, 1.6, 40     # y grid step, FFT length, |y| range of c, largest x, Gauss-Legendre nodes
HFD, STR = 1e-3, 0.04                                      # finite-difference step in s for (ln L)''; step of the lag grid of D_psi
NULLQ = None

def usage(msg=''):
    if msg: print('ERROR:', msg)
    print('Usage:' + __doc__.split('Usage:')[1]); sys.exit(2)

# ------------------------------------------------------------------ sine kernel, Fredholm determinants (Bornemann: Nystrom with Gauss-Legendre)
def gl(m, lo, hi):
    x, w = np.polynomial.legendre.leggauss(m); return 0.5*(hi - lo)*x + 0.5*(hi + lo), 0.5*(hi - lo)*w
def gapprob(s, m=NGL):
    """E(0; s) = det(1 - K) on an interval of length s, K(x,y) = sin(pi(x-y))/(pi(x-y))"""
    x, w = gl(m, 0.0, s); sw = np.sqrt(w)
    return float(np.linalg.det(np.eye(m) - sw[:, None]*np.sinc(x[:, None] - x[None, :])*sw[None, :]))
def rho_gap(x, y, m=NGL):
    """density at y of the sine process conditioned on no point in [-x, x] (y outside)"""
    t, w = gl(m, -x, x); sw = np.sqrt(w)
    Rm = np.linalg.inv(np.eye(m) - sw[:, None]*np.sinc(t[:, None] - t[None, :])*sw[None, :])
    ky = np.sinc(y[:, None] - t[None, :])*sw[None, :]
    return 1.0 + np.einsum('ij,jk,ik->i', ky, Rm, ky)
def ybig(): return (np.arange(MBIG) + 0.5)*DY - MBIG*DY/2
def sinv(f):
    """S^{-1} f on the big grid: multiplier 2 pi/|k| for 0 < |k| < 2 pi, 1 beyond, 0 at k = 0 (f has zero sum)"""
    k = 2*PI*np.fft.fftfreq(MBIG, DY); mult = np.ones(MBIG); lowk = (np.abs(k) < 2*PI) & (k != 0)
    mult[lowk] = 2*PI/np.abs(k[lowk]); mult[0] = 0.0
    return np.fft.ifft(np.fft.fft(f)*mult).real
def m_fun(x):
    yb = ybig(); out = -np.ones(MBIG); o = np.abs(yb) > x; out[o] = rho_gap(x, yb[o]) - 1.0
    return yb, out
_W = None
def wmatrix():
    """rows: x_j = 0.02 j, j = 0..80; columns: y midpoints in [-YMAX, YMAX]; delta(x_j) = DY * W[j] @ c"""
    global _W
    if _W is None:
        yb = ybig(); sel = np.abs(yb) < YMAX; xs = DY*np.arange(int(round(XMAX/DY)) + 1); W = np.zeros((len(xs), sel.sum()))
        for j, x in enumerate(xs):
            if j == 0: continue
            _, m = m_fun(x); m = m - m.mean(); W[j] = sinv(m)[sel]
        _W = (xs, yb[sel], W)
    return _W

# ------------------------------------------------------------------ arithmetic side (r222 conventions; own D_psi in double precision)
def Lany(s, a, b):
    import r222 as Q
    s = np.asarray(s, dtype=complex)
    if Q.principal(a, b):
        out = np.empty(len(s), dtype=complex)
        for i in range(0, len(s), 400):
            ss = s[i:i+400]; out[i:i+400] = Q.R.class_sums(ss, 2)[:, 1]/(1 - 2.0**(-ss))
        return out*(1 - a[0]**(-s)) if a[0] > 1 else out
    return Q.Lpsi(s, a, b)
def Dfun(r, a, b):
    """D_psi(1 + ir) = (ln L)''(1 + ir, psi) - sum_p ln^2 p z^2/(1 - z)^2; second difference with step HFD (not for principal psi at |r| < 0.05)"""
    import r222 as Q
    r = np.asarray(r, dtype=float); s = 1 + 1j*r
    d2 = np.log(Lany(s + HFD, a, b)*Lany(s - HFD, a, b)/Lany(s, a, b)**2)/HFD**2
    p, ps = Q.psi_p(a, b); lp = np.log(p); corr = np.empty(len(s), dtype=complex)
    for i in range(0, len(s), 200):
        z = ps[None, :]*np.exp(-np.outer(s[i:i+200], lp)); corr[i:i+200] = ((lp**2)[None, :]*z**2/(1 - z)**2).sum(axis=1)
    return d2 - corr
def cinterp(x, xp, fp): return np.interp(x, xp, fp.real) + 1j*np.interp(x, xp, fp.imag)
def cgrid(a, b, D, nt=60, ymax=YMAX):
    """window average (weight: density of b) of c_t(y) = Re[D_psi(1 + i(pi y/l_a - D)) + osc]/(2 l_a l_b) on the y midpoints;
    osc = E_ab(t) e^{-2 pi i y} G(pi y/l_a) for D = 0, same modulus, a != b.  Returns y, c (full), c as coded in r222 (Re G only), diagonal part."""
    import r222 as Q
    lo, hi = Q.window(a, b, D, Q.T0P, Q.MARG); t = lo + (hi - lo)*(np.arange(nt) + 0.5)/nt
    la = Q.ell(a, t); lb = Q.ell(b, t + D); wt = lb/lb.sum()
    n = int(round(ymax/DY)); y = (np.arange(-n, n) + 0.5)*DY
    rmax = ymax*PI/la.min() + 2*STR; r = -D + STR*(np.arange(-int(rmax/STR) - 2, int(rmax/STR) + 2) + 0.5)
    Dv = Dfun(r, a, b); osc = (a[0] == b[0]) and D == 0 and a != b
    if osc: Gv = Q.Gpsi(r, a, b); E = Q.Eab(a, b, t)
    cf = np.zeros(len(y)); cc = np.zeros(len(y)); cd = np.zeros(len(y))
    for i in range(nt):
        lag = PI*y/la[i] - D; d = np.interp(lag, r, Dv.real); f = d.copy(); c0 = d.copy()
        if osc:
            ph = E[i]*np.exp(-2j*PI*y); f = d + (ph*cinterp(lag, r, Gv)).real; c0 = d + ph.real*np.interp(lag, r, Gv.real)
        k = wt[i]/(2*la[i]*lb[i]); cf += k*f; cc += k*c0; cd += k*d
    return y, cf, cc, cd
def shortUV(y, c):
    m = np.abs(y) < 1; return float(c[m].sum()*DY), complex((c[m]*np.exp(2j*PI*y[m])).sum()*DY)
def delta_of(c):
    xs, yw, W = wmatrix(); assert len(c) == W.shape[1]; return DY*(W @ c)

# ------------------------------------------------------------------ nearest neighbours
def Eemp_fun(s):
    """x -> sum max(s_n - 2x, 0)/sum s_n from the gaps s of list a"""
    ss = np.sort(s); cs = np.concatenate([[0.0], np.cumsum(ss)]); tot = cs[-1]; n = len(ss)
    def f(x):
        i = np.searchsorted(ss, 2*np.asarray(x)); return ((tot - cs[i]) - 2*np.asarray(x)*(n - i))/tot
    return f
def ksdist(us, F):
    n = len(us); return float(max(np.max(np.arange(1, n + 1)/n - F), np.max(F - np.arange(n)/n)))
def nn_data(Z, a, b, D):
    """u = unfolded (by a) distance from each zero of b (moved to gamma_b - D) in the window to the nearest zero of a; gaps of a in the window"""
    import r222 as Q
    lo, hi = Q.window(a, b, D, Q.T0P, Q.MARG)
    tb = Z[b] - D; tb = tb[(tb >= lo) & (tb <= hi)]; xa = Q.theta(a, Z[a])/PI; xb = Q.theta(a, tb)/PI
    j = np.searchsorted(xa, xb); u = np.minimum(xb - xa[j - 1], xa[j] - xb)
    s = np.diff(xa[(Z[a] >= lo) & (Z[a] <= hi)])
    return np.sort(u), s
def gaps_only(Z, a, b, D):
    import r222 as Q
    lo, hi = Q.window(a, b, D, Q.T0P, Q.MARG); tb = Z[b] - D
    return int(np.sum((tb >= lo) & (tb <= hi))), np.diff(Q.theta(a, Z[a][(Z[a] >= lo) & (Z[a] <= hi)])/PI)

# ------------------------------------------------------------------ replicas
OLD_SHIFTS = {(5, 1): [231.4, 326.1, 245.4, 105.2, 120.0, 158.2, 53.2, 273.4, 292.7], (7, 1): [217.8, 231.8], (13, 1): [185.5, 280.7],
              ZETA: [280.8, 185.4, 129.0, 242.2]}
FRESH_BASES = [((5, 1), (5, 1)), ((7, 1), (7, 1)), ((13, 1), (13, 1)), (ZETA, ZETA), ((5, 1), (5, 3))]
def old_replicas():
    """the 76 replicas of rule R4 of round 222 (objects with D = 0 between two different lists), with r222's Kolmogorov distance"""
    import r222 as Q
    run = {r['name']: r for r in json.load(open(os.path.join(DATA, 'r222_run.json')))['rows']}; out = []
    for ob in Q.objects():
        if ob['kind'] in ('zetaL', 'same', 'cross') and 'D=' not in ob['name']:
            for i, rep in enumerate(ob['reps']): out.append(dict(name=ob['name'], cls='old', rep=i, a=rep[0], b=rep[1], D=rep[2], ks222=run[ob['name']]['short'][i]['ks']))
    return out
def mirror_reps(a, b, D):
    import r222 as Q
    reps = [(a, b, D)]; m = (Q.conj_char(a), Q.conj_char(b), -D)
    if m != reps[0] and (m[1], m[0], -m[2]) != reps[0]: reps.append(m)
    return reps

# ------------------------------------------------------------------ modes
def line(ok, nm, cond, txt):
    ok[0] = ok[0] and bool(cond); print('%s %s  %s' % (nm, 'PASS' if cond else 'FAIL', txt), flush=True)

def selftest():
    ok = [True]; rng = np.random.default_rng(226)
    e1 = gapprob(1.0); line(ok, 'T1', abs(e1 - 0.17021742) < 2e-8, 'E(0; 1) = %.10f (0.17021742...); 30 nodes: %.10f' % (e1, gapprob(1.0, 30)))
    d = [gapprob(s) - (1 - s + PI**2*s**4/36) for s in (0.05, 0.1, 0.2)]
    line(ok, 'T2', all(abs(x) <= 2*PI**4*s**6/675 for x, s in zip(d, (0.05, 0.1, 0.2))), 'E(0; s) - (1 - s + pi^2 s^4/36) at s = 0.05, 0.1, 0.2: %.2e %.2e %.2e (next term -pi^4 s^6/675: %.2e %.2e %.2e)' % (
        *d, *[-PI**4*s**6/675 for s in (0.05, 0.1, 0.2)]))
    sg, wg = gl(60, 0.0, 5.0); v = 2*sum(w*gapprob(s) for s, w in zip(sg, wg)) - 1
    line(ok, 'T3', abs(v - 0.17999) < 5e-5, 'variance of the GUE spacing density 2 int E(0; s) ds - 1 = %.6f (0.1799...; tail beyond 5 below 1e-12)' % v)
    yb, m = m_fun(0.5); tot = m.sum()*DY
    line(ok, 'T4', abs(tot) < 0.01, 'number conservation int m_x = %.5f at x = 0.5 (0 on the whole line; tail beyond %.0f missing)' % (tot, MBIG*DY/2))
    # T5: (1 + T2 *) w_x = m_x with T2 = -sinc^2, by direct convolution on |y| < 40
    m0 = m - m.mean(); w = sinv(m0); sel = np.abs(yb) < 4; T2 = -np.sinc(yb)**2
    conv = np.array([np.sum(T2[np.abs(yb - y0) < 300]*np.interp(y0 - yb[np.abs(yb - y0) < 300], yb, w))*DY for y0 in yb[sel][::20]])
    err = np.abs(w[sel][::20] + conv - m0[sel][::20]).max()
    line(ok, 'T5', err < 0.02, 'response identity w + T2 * w = m at x = 0.5 on 20 points with |y| < 4 (direct convolution, lags to 300): max error %.4f' % err)
    # T6: first-order law against the exact tilted determinant, h = eps g, on [-L, L]
    L, npan, mp_ = 14.0, 56, 10; nodes = []; wts = []
    for i in range(npan):
        t, w_ = gl(mp_, -L + 2*L*i/npan, -L + 2*L*(i + 1)/npan); nodes.append(t); wts.append(w_)
    t = np.concatenate(nodes); w_ = np.concatenate(wts); sw = np.sqrt(w_); K = sw[:, None]*np.sinc(t[:, None] - t[None, :])*sw[None, :]
    g = np.cos(2*PI*t + 0.3)*np.exp(-t*t/8) + 0.5*np.exp(-(t - 1)**2/2); x = 0.5; inJ = (np.abs(t) < x).astype(float); eps = 1e-3
    def Eh(e):
        h = e*g; return np.linalg.det(np.eye(len(t)) + (h - inJ - h*inJ)[:, None]*K)/np.linalg.det(np.eye(len(t)) + h[:, None]*K)
    num = (Eh(eps) - Eh(-eps))/(2*eps)/Eh(0.0)
    out = np.abs(t) > x; mth = -inJ.copy(); mth[out] = rho_gap(x, t[out]) - 1; ana = float(np.sum(w_*g*mth))
    line(ok, 'T6', abs(num - ana) < 2e-3 and abs(Eh(0.0) - gapprob(1.0)) < 1e-6, 'd ln E/d eps for the tilt prod(1 + eps g(x_i)), J = [-0.5, 0.5]: exact determinants (central difference, eps = 1e-3) %.6f, formula int g m_x %.6f; kernel cut at |y| = %.0f' % (num, ana, L))
    # T7: Poisson
    a = np.sort(rng.uniform(0, 20000, 20000)); b = np.sort(rng.uniform(100, 19900, 5000)); j = np.searchsorted(a, b); u = np.sort(np.minimum(b - a[j - 1], a[j] - b))
    f = Eemp_fun(np.diff(a)); xs = np.linspace(0, 2, 41); dmax = np.abs(f(xs) - np.exp(-2*xs)).max(); k1 = math.sqrt(len(u))*ksdist(u, 1 - np.exp(-2*u)); k2 = math.sqrt(len(u))*ksdist(u, 1 - f(u))
    line(ok, 'T7', dmax < 0.01 and k1 < 1.95 and k2 < 1.95, 'Poisson lists: gap formula against exp(-2x): max %.4f; sqrt(N) KS of u against 1 - exp(-2x): %.2f, against the gap formula: %.2f (Kolmogorov 99.9 %%: 1.95)' % (dmax, k1, k2))
    z1 = float(open(os.path.join(HERE, '..', '..', 'data', 'riemann', 'zeros_40000_flint.txt')).readline())
    line(ok, 'T8', abs(z1 - 14.134725) < 1e-6, 'first zero of zeta in the list: %.9f' % z1)
    import r222 as Q
    r = np.array([-185.4 + 0.3, 30.7, -3.1]); e9 = max(np.abs(Dfun(r, ZETA, ZETA) - Q.Dpsi(r, ZETA, ZETA)).max(), np.abs(Dfun(r, (5, 1), (5, 1)) - Q.Dpsi(r, (5, 1), (5, 1))).max())
    line(ok, 'T9', e9 < 1e-5, 'D_psi(1 + ir), principal psi mod 1 and mod 5, own double-precision second difference against mpmath derivatives (r222) at 3 lags: %.1e' % e9)
    th = {o['name']: o for o in json.load(open(os.path.join(DATA, 'r222_theory.json')))['objects']}
    y, cf, cc, cd = cgrid((13, 1), (13, 7), 0.0, nt=80); U, V = shortUV(y, cc); U0 = th['chi13_1 x chi13_7']['U_pred_reps'][0]; V0 = complex(*th['chi13_1 x chi13_7']['V_pred_reps'][0])
    line(ok, 'T10', abs(U - U0) < 3e-4 and abs(V - V0) < 3e-4, 'r222 prediction rebuilt as coded (chi13_1 x chi13_7, replica 1): U %+.5f against %+.5f, V %+.5f%+.5fi against %+.5f%+.5fi; with the full swap term: U %+.5f' % (
        U, U0, V.real, V.imag, V0.real, V0.imag, shortUV(y, cf)[0]))
    print('SELFTEST', 'PASS' if ok[0] else 'FAIL')
    if not ok[0]: sys.exit(1)

def pc(scratch, half):
    """zeta against itself, lags 0.25 .. 20.25 in 40 bins of 0.5 (the statistic V6 of round 222), on one half of the list"""
    import r222 as Q
    z = Q.load_zeros(scratch)[ZETA]; zz = z[:20000] if half == 1 else z[20000:]
    lo = 1000.0 if half == 1 else float(zz[0]) + 1.0; hi = float(zz[-1]) - 20.3
    edges = np.arange(0.25, 20.3, 0.5); st = 0.005; nt = 200
    tq = np.arange(lo, hi, 0.5) + 0.25; db = Q.ell(ZETA, tq)/PI
    E0 = np.array([np.sum(db*(Q.theta(ZETA, tq + e1) - Q.theta(ZETA, tq + e0))/PI)*0.5 for e0, e1 in zip(edges[:-1], edges[1:])])
    r = edges[0] + st*(np.arange(int(round((edges[-1] - edges[0])/st))) + 0.5); Dv = Q.Dpsi(r, ZETA, ZETA); G = Q.Gpsi(r, ZETA, ZETA)
    t = lo + (hi - lo)*(np.arange(nt) + 0.5)/nt; ph = np.zeros(len(r), dtype=complex)
    for ti in t: ph += np.exp(-2j*(Q.theta(ZETA, ti + r) - Q.theta(ZETA, ti)))
    ph /= nt; tm = 0.5*(lo + hi); phm = np.exp(-2j*(Q.theta(ZETA, tm + r) - Q.theta(ZETA, tm)))
    def binned(osc): d = (Dv.real + osc)/(2*PI**2); return np.array([d[(r > e0) & (r < e1)].sum()*st*(hi - lo) for e0, e1 in zip(edges[:-1], edges[1:])])
    preds = dict(full=binned((ph*G).real), as_coded_r222=binned(ph.real*G.real), full_phase_at_mean_height=binned((phm*G).real), no_swap_term=binned(0*r))
    tb = zz[(zz >= lo) & (zz <= hi)]; cnt = np.diff(np.stack([np.searchsorted(zz, tb + e) for e in edges], axis=1), axis=1).astype(float)
    blk = ((tb - lo)//100).astype(int); B = blk.max() + 1; cb = np.zeros((B, cnt.shape[1])); np.add.at(cb, blk, cnt)
    S = np.searchsorted(z, tq, side='right') - Q.theta(ZETA, tq)/PI - 1.0
    out = dict(half=half, zeros=[int(len(zz)), float(zz[0]), float(zz[-1])], window=[lo, hi], N=int(len(tb)), S_mean=float(S.mean()), S_maxabs=float(np.abs(S).max()), fits={})
    print('half %d: zeros %d in [%.3f, %.3f], window [%.1f, %.1f], N = %d; N(t) - theta/pi - 1 on the window: mean %+.5f, max |.| %.3f' % (half, len(zz), zz[0], zz[-1], lo, hi, len(tb), S.mean(), np.abs(S).max()))
    sels = dict(all40=np.ones(40, bool), lag_gt_1p25=edges[:-1] >= 1.25, lag_lt_5p25=edges[1:] <= 5.25, lag_gt_5p25=edges[:-1] >= 5.25)
    for nm, exc in preds.items():
        yp = exc/E0
        for sn, sel in sels.items():
            rng = np.random.default_rng(226)
            def f(c):
                ym = c/E0 - 1; A = np.column_stack([np.ones(sel.sum()), yp[sel]]); co = np.linalg.lstsq(A, ym[sel], rcond=None)[0]; return co[1], co[0], ym
            sl, ic, ym = f(cb.sum(0)); bs = np.array([f(cb[rng.integers(0, B, B)].sum(0))[0] for _ in range(300)])
            out['fits'][nm + '/' + sn] = dict(slope=float(sl), slope_se=float(bs.std()), intercept=float(ic), n_bins=int(sel.sum()), rms_resid=float(np.sqrt(np.mean((ym - yp)[sel]**2))))
            print('  %-26s %-12s bins %2d  slope %.4f +- %.4f  intercept %+.5f  rms residual %.5f' % (nm, sn, sel.sum(), sl, bs.std(), ic, np.sqrt(np.mean((ym - yp)[sel]**2))))
        if nm in ('full', 'as_coded_r222'): out['y_pred_' + nm] = yp.tolist(); out['y_meas'] = ym.tolist()
    out['G_at_0p5_1_2'] = [[float(G[np.argmin(abs(r - x))].real), float(G[np.argmin(abs(r - x))].imag)] for x in (0.5, 1.0, 2.0)]
    json.dump(out, open(os.path.join(DATA, 'r226_pc%d.json' % half), 'w'), indent=1)

def null(scratch):
    """lists with the arithmetic alignment destroyed but the kinematics kept: b = another list, shifted by XNULL = 1200 mean spacings in its
    own unfolded coordinate (the height shift then sweeps over hundreds of units along the window); gaps of a on the covered range"""
    import r222 as Q
    Z = Q.load_zeros(scratch); keys = sorted(Z); rows = []; pairs = []
    for q in (5, 7, 13):
        ks = [k for k in keys if k[0] == q]; pp = [(a, b) for a in ks for b in ks if a != b]; pairs += [(a, b, 'same') for a, b in pp[::max(1, len(pp)//14)][:14]]
    for c in keys[1:]: pairs += [(ZETA, c, 'diff'), (c, ZETA, 'diff')]
    for k7 in (1, 2, 4, 5): pairs += [((5, 1), (7, k7), 'diff'), ((7, k7), (5, 3), 'diff')]
    for a, b, cls in pairs:
        for X in (1200.0, 2100.0):
            lo, hi = 100.0, min(Q.TOP[a[0]], Q.TOP[b[0]]) - 25.0; xa = Q.theta(a, Z[a])/PI; x0, x1 = Q.theta(a, lo)/PI, Q.theta(a, hi)/PI
            zb = Z[b][(Z[b] >= 100.0) & (Z[b] <= Q.TOP[b[0]] - 25.0)]; xm = Q.theta(b, zb)/PI - X; xm = xm[(xm > x0) & (xm < x1)]
            xs_ = xa[(xa >= xm[0] - 1) & (xa <= xm[-1] + 1)]; s = np.diff(xs_); f = Eemp_fun(s)
            j = np.searchsorted(xa, xm); u = np.sort(np.minimum(xm - xa[j - 1], xa[j] - xm)); ks_ = ksdist(u, 1 - f(u))
            rows.append(dict(a=Q.name(a), b=Q.name(b), cls=cls, X=X, N=int(len(u)), ks=ks_, K=math.sqrt(len(u))*ks_, mean_u=float(u.mean()), mean_u_pred=float((s*s).sum()/(4*s.sum()))))
            print('null %-4s %-9s x %-9s shifted %4.0f  N %5d  KS %.4f  sqrt(N) KS %.3f  mean u %.4f (formula %.4f)' % (cls, Q.name(a), Q.name(b), X, len(u), ks_, rows[-1]['K'], u.mean(), rows[-1]['mean_u_pred']), flush=True)
    out = dict(rows=rows)
    for cls in ('same', 'diff', 'all'):
        K = np.sort([r['K'] for r in rows if cls in (r['cls'], 'all')]); q = {p: float(np.quantile(K, p)) for p in (0.25, 0.5, 0.75, 0.9, 0.95)}
        print('sqrt(N) KS, null class %-4s (%d replicas): quantiles %s  max %.3f  mean %.3f   (Kolmogorov: median 0.828, 95 %% 1.358)' % (cls, len(K), {k: round(v, 3) for k, v in q.items()}, K.max(), K.mean()))
        out[cls] = dict(n=len(K), K_sorted=K.tolist(), quantiles={str(k): v for k, v in q.items()}, max=float(K.max()), scale_vs_kolmogorov=q[0.5]/0.8276)
    json.dump(out, open(os.path.join(DATA, 'r226_null.json'), 'w'), indent=1)

def theory(scratch):
    import r222 as Q
    t0 = time.time(); Z = Q.load_zeros(scratch); out = {}; xs, yw, W = wmatrix(); print('response matrix built (%.0f s)' % (time.time() - t0), flush=True)
    # fresh shifts: largest and smallest Re D_psi(1 - iD) on D = 25.0 .. 300.0 (step 0.1), at least 3 away from every shift of round 222
    reps = old_replicas(); fresh = []
    for a, b in FRESH_BASES:
        Ds = np.round(np.arange(25.0, 300.05, 0.1), 1); v = Dfun(-Ds, a, b).real
        used = OLD_SHIFTS.get(a, []) if a == b else []; okm = np.ones(len(Ds), bool)
        for d in used: okm &= np.abs(Ds - d) >= 3
        for pick in (np.argmax(np.where(okm, v, -1e9)), np.argmin(np.where(okm, v, 1e9))):
            D = float(Ds[pick])
            for i, rep in enumerate(mirror_reps(a, b, D)):
                fresh.append(dict(name='%s x %s D=%.1f' % (Q.name(a), Q.name(b), D), cls='fresh', rep=i, a=rep[0], b=rep[1], D=rep[2], ReD_centre=float(v[pick])))
    print('fresh shifts:', sorted(set(f['name'] for f in fresh)), flush=True)
    rows = []
    for rp in reps + fresh:
        a, b, D = tuple(rp['a']), tuple(rp['b']), rp['D']
        y, cf, cc, cd = cgrid(a, b, D); dl = delta_of(cf); dd = delta_of(cd); N, s = gaps_only(Z, a, b, D); E = Eemp_fun(s)(xs)
        nin = int(round(6.0/DY)); mid = len(y)//2; d6 = DY*(W[:, mid - nin:mid + nin] @ cf[mid - nin:mid + nin])
        U, V = shortUV(y, cf); Uc, Vc = shortUV(y, cc)
        row = dict(rp, a=list(a), b=list(b), N=N, delta=dl.tolist(), delta_diag=dd.tolist(), E_emp=E.tolist(), dF_sup=float(np.abs(E*dl).max()), K_pred=float(math.sqrt(N)*np.abs(E*dl).max()),
                   x_at_sup=float(xs[np.argmax(np.abs(E*dl))]), dF_sup_ycut6=float(np.abs(E*d6).max()), osc_rms=float(np.sqrt(np.mean((cf - cd)[np.abs(y) < 1]**2))),
                   U_full=U, V_full=[V.real, V.imag], U_coded=Uc, V_coded=[Vc.real, Vc.imag])
        rows.append(row)
        print('%-5s %-28s rep %d N %5d  sup|dF| %.4f at x = %.2f (|y| < 6: %.4f)  sqrt(N) sup|dF| %.2f  rms swap %.4f  U %+.4f (as coded %+.4f)' % (
            rp['cls'], rp['name'], rp['rep'], N, row['dF_sup'], row['x_at_sup'], row['dF_sup_ycut6'], row['K_pred'], row['osc_rms'], U, Uc), flush=True)
    # reversed roles for the 10 same-modulus replicas with the largest swap term: nearest zero of b seen from the zeros of a
    top = sorted([r for r in rows if r['cls'] == 'old' and r['osc_rms'] > 0], key=lambda r: -r['osc_rms'])[:10]
    for r0 in top:
        a, b = tuple(r0['b']), tuple(r0['a']); y, cf, cc, cd = cgrid(a, b, 0.0); dl = delta_of(cf); N, s = gaps_only(Z, a, b, 0.0); E = Eemp_fun(s)(xs)
        rows.append(dict(name=Q.name(a) + ' x ' + Q.name(b) + ' (reversed)', cls='reversed', rep=0, a=list(a), b=list(b), D=0.0, N=N, delta=dl.tolist(), delta_diag=delta_of(cd).tolist(), E_emp=E.tolist(),
                         dF_sup=float(np.abs(E*dl).max()), K_pred=float(math.sqrt(N)*np.abs(E*dl).max()), x_at_sup=float(xs[np.argmax(np.abs(E*dl))]), osc_rms=float(np.sqrt(np.mean((cf - cd)[np.abs(y) < 1]**2)))))
        print('rev   %-34s N %5d  sup|dF| %.4f at x = %.2f  sqrt(N) sup|dF| %.2f  rms swap %.4f' % (rows[-1]['name'], N, rows[-1]['dF_sup'], rows[-1]['x_at_sup'], rows[-1]['K_pred'], rows[-1]['osc_rms']), flush=True)
    out['x'] = xs.tolist(); out['replicas'] = rows
    # corrected predictions of round 222: U, V per object (same-modulus objects change), lag-resolved pairs
    th = json.load(open(os.path.join(DATA, 'r222_theory.json'))); objs = {}
    for r in rows:
        if r['cls'] == 'old': objs.setdefault(r['name'], []).append(r)
    out['U_objects'] = {nm: dict(U_full=float(np.mean([r['U_full'] for r in rs])), U_coded=float(np.mean([r['U_coded'] for r in rs]))) for nm, rs in objs.items()}
    lag = []
    for (a, b), pl in zip(Q.LAGPAIRS, th['lag']):
        yp = np.array(pl['y_pred'])
        if a[0] == b[0]:
            E0 = np.array(pl['E0']); lo, hi = pl['window']; r, Dv, Gv = Q.terms(a, b, (-20.0, 20.0, 0.02)); nt = 200; t = lo + (hi - lo)*(np.arange(nt) + 0.5)/nt
            E = Q.Eab(a, b, t); ph = np.zeros(len(r), dtype=complex)
            for i in range(nt): ph += E[i]*np.exp(-2j*(Q.theta(a, t[i] + r) - Q.theta(a, t[i])))
            ph /= nt; edges = Q.LAGEDGES
            def binned(osc): d = (Dv.real + osc)/(2*PI**2); return np.array([d[(r > e0) & (r < e1)].sum()*0.02*(hi - lo) for e0, e1 in zip(edges[:-1], edges[1:])])/E0
            yc = binned(ph.real*Gv.real); yf = binned((ph*Gv).real); assert np.abs(yc - yp).max() < 1e-9, 'lag prediction of r222 not reproduced'
            yp = yf
        lag.append(dict(pair=pl['pair'], y_pred_full=yp.tolist(), changed=bool(a[0] == b[0]), max_change=float(np.abs(yp - np.array(pl['y_pred'])).max())))
        print('lag %s x %s: largest change of the predicted bin value %.5f' % (Q.name(a), Q.name(b), lag[-1]['max_change']), flush=True)
    out['lag'] = lag; out['seconds'] = time.time() - t0
    json.dump(out, open(os.path.join(DATA, 'r226_theory.json'), 'w'), indent=1); print('theory done in %.0f s' % out['seconds'])

def thresholds():
    """rule thresholds from the null calibration and the predictions (no statistic of a test replica)"""
    nl = json.load(open(os.path.join(DATA, 'r226_null.json'))); th = json.load(open(os.path.join(DATA, 'r226_theory.json')))
    G = np.array(nl['all']['K_sorted']); rng = np.random.default_rng(2260); med = float(np.median(G)); q95 = float(np.quantile(G, 0.95))
    n = {c: sum(r['cls'] == c for r in th['replicas']) for c in ('old', 'fresh')}
    # median of n draws from the null law, the null law itself resampled (136 values): 97.5 % quantile
    mm = {c: float(np.quantile([np.median(rng.choice(rng.choice(G, len(G)), n[c])) for _ in range(20000)], 0.975)) for c in n}
    # maximum of n draws: tail of the null law = Kolmogorov law scaled to the null 95 % point; quantile 0.95^(1/n): x = sqrt(ln(2/(1 - p))/2)
    sc = q95/1.3581; mx = {c: float(sc*math.sqrt(math.log(2/(1 - 0.95**(1/n[c])))/2)) for c in n}
    sg = [r for r in th['replicas'] if r['cls'] in ('old', 'fresh') and r['K_pred'] >= med]
    out = dict(null_median=med, null_q95=q95, null_max=float(G.max()), n=n, median_max=mm, max_max=mx, tail_scale=sc, sign_threshold=med, sign_n=len(sg), sign_needed=int(math.ceil(0.7*len(sg))))
    json.dump(out, open(os.path.join(DATA, 'r226_thresholds.json'), 'w'), indent=1); print(out)

def ols(x, y):
    A = np.column_stack([np.ones(len(y)), x]); co = np.linalg.lstsq(A, y, rcond=None)[0]
    res = y - A @ co; s2 = float(res @ res)/max(len(y) - 2, 1); se = np.sqrt(np.diag(s2*np.linalg.inv(A.T @ A)))
    return float(co[1]), float(se[1]), float(co[0]), float(se[0])

def run(scratch):
    import r222 as Q
    from scipy.stats import binom
    t0 = time.time(); Z = Q.load_zeros(scratch); th = json.load(open(os.path.join(DATA, 'r226_theory.json'))); xs = np.array(th['x'])
    reg = json.load(open(os.path.join(DATA, 'r226_thresholds.json'))); rows = []
    for rp in th['replicas']:
        a, b, D = tuple(rp['a']), tuple(rp['b']), rp['D']; u, s = nn_data(Z, a, b, D); assert len(u) == rp['N']
        E = Eemp_fun(s)(u); dl = np.interp(u, xs, np.array(rp['delta'])); dd = np.interp(u, xs, np.array(rp['delta_diag']))
        F0 = 1 - E; F1 = 1 - E*(1 + dl); Fd = 1 - E*(1 + dd); Fg = 1 - np.array([gapprob(2*x) for x in xs]); sn = math.sqrt(len(u))
        emp = (np.arange(len(u)) + 0.5)/len(u); res0 = emp - F0; pr = F1 - F0
        row = dict(name=rp['name'], cls=rp['cls'], rep=rp['rep'], N=len(u), ks0=ksdist(u, F0), ks1=ksdist(u, F1), ks_diag_only=ksdist(u, Fd), ks_gue_leading=ksdist(u, np.interp(u, xs, Fg)),
                   K_pred=rp['K_pred'], proj=float(np.sum(res0*pr)/np.sum(pr*pr)), mean_u=float(u.mean()), ks222=rp.get('ks222'))
        row['K0'] = sn*row['ks0']; row['K1'] = sn*row['ks1']; rows.append(row)
        print('%-8s %-34s rep %d N %5d  KS before %.4f after %.4f (diag only %.4f)  sqrt(N) KS %.2f -> %.2f  predicted %.2f  projection %.2f' % (
            rp['cls'], rp['name'], rp['rep'], len(u), row['ks0'], row['ks1'], row['ks_diag_only'], row['K0'], row['K1'], row['K_pred'], row['proj']), flush=True)
    res = dict(rows=rows, rules={}, stats={}); Rr = res['rules']
    def grp(c): return [r for r in rows if r['cls'] == c]
    for c in ('old', 'fresh', 'reversed'):
        g = grp(c); K0 = np.array([r['K0'] for r in g]); K1 = np.array([r['K1'] for r in g])
        res['stats'][c] = dict(n=len(g), K0_median=float(np.median(K0)), K0_max=float(K0.max()), K1_median=float(np.median(K1)), K1_max=float(K1.max()),
                               ks0_median=float(np.median([r['ks0'] for r in g])), ks0_max=float(max(r['ks0'] for r in g)), ks1_median=float(np.median([r['ks1'] for r in g])), ks1_max=float(max(r['ks1'] for r in g)),
                               n_above_null95_before=int(np.sum(K0 > reg['null_q95'])), n_above_null95_after=int(np.sum(K1 > reg['null_q95'])))
        print(c, res['stats'][c])
    for c, tag in (('old', 'A'), ('fresh', 'B')):
        st = res['stats'][c]; Rr['N1' + tag] = bool(st['K1_median'] <= reg['median_max'][c]); Rr['N2' + tag] = bool(st['K1_max'] <= reg['max_max'][c])
    sg = [r for r in rows if r['cls'] in ('old', 'fresh') and r['K_pred'] >= reg['sign_threshold']]; better = sum(r['ks1'] < r['ks0'] for r in sg)
    res['stats']['sign'] = dict(n=len(sg), improved=int(better), needed=reg['sign_needed'], p_coin=float(binom.sf(better - 1, len(sg), 0.5)),
                                mean_projection=float(np.mean([r['proj'] for r in sg])), se_projection=float(np.std([r['proj'] for r in sg])/math.sqrt(len(sg))))
    Rr['N3'] = bool(len(sg) == reg['sign_n'] and better >= reg['sign_needed']); print('sign', res['stats']['sign'])
    # pair correlation of zeta on the second half
    pc2 = json.load(open(os.path.join(DATA, 'r226_pc2.json'))); f = pc2['fits']['full/all40']; f0 = pc2['fits']['as_coded_r222/all40']
    res['stats']['pc'] = dict(slope=f['slope'], se=f['slope_se'], slope_as_coded=f0['slope'], se_as_coded=f0['slope_se'])
    Rr['P1'] = bool(abs(f['slope'] - 1) <= 3*f['slope_se'] and 0.005 <= f['slope_se'] <= 0.02); Rr['P2'] = bool(f['slope'] - f0['slope'] >= 0.01)
    # round 222 slopes with the corrected predictions
    r222 = json.load(open(os.path.join(DATA, 'r222_run.json'))); P2 = [r for r in r222['rows'] if r['kind'] in ('zetaL', 'same', 'cross') and 'D=' not in r['name']]
    y = np.array([r['U'] for r in P2]); xo = np.array([r['U_pred'] for r in P2]); xn = np.array([th['U_objects'][r['name']]['U_full'] for r in P2]); se = np.array([r['U_se'] for r in P2])
    so = ols(xo, y); sN = ols(xn, y)
    res['r222_U'] = dict(slope_registered=so[0], se_registered=so[1], slope_corrected=sN[0], se_corrected=sN[1], intercept_corrected=sN[2], z_rms_registered=float(np.sqrt(np.mean(((y - xo)/se)**2))),
                         z_rms_corrected=float(np.sqrt(np.mean(((y - xn)/se)**2))), max_change_U_pred=float(np.abs(xn - xo).max()))
    lr = []
    for l222, ln in zip(r222['lags'], th['lag']):
        ym = np.array(l222['y_meas']); s_old = ols(np.array(l222['y_pred']), ym)[0]; s_new = ols(np.array(ln['y_pred_full']), ym)[0]
        lr.append(dict(pair=l222['pair'], slope_registered=s_old, slope_corrected=s_new, slope_se=l222['slope_se'], changed=ln['changed'],
                       rms_resid_registered=float(np.sqrt(np.mean((ym - np.array(l222['y_pred']))**2))), rms_resid_corrected=float(np.sqrt(np.mean((ym - np.array(ln['y_pred_full']))**2)))))
    so_ = np.array([l['slope_registered'] for l in lr]); sn_ = np.array([l['slope_corrected'] for l in lr])
    res['r222_lag'] = dict(pairs=lr, mean_registered=float(so_.mean()), sem_registered=float(so_.std(ddof=1)/4), mean_corrected=float(sn_.mean()), sem_corrected=float(sn_.std(ddof=1)/4))
    # projection of V (rule R2d of round 222) with the corrected V of every replica
    vm, vo, vn, vs = [], [], [], []
    old = {(r['name'], r['rep']): r for r in th['replicas'] if r['cls'] == 'old'}
    for r in [r for r in P2 if r['kind'] == 'same']:
        for i, sh in enumerate(r['short']):
            o = old[(r['name'], i)]; vm.append(complex(*sh['V'])); vn.append(complex(*o['V_full'])); vo.append(complex(*o['V_coded'])); vs.append(math.hypot(*sh['V_se']))
    vm, vo, vn, vs = map(np.array, (vm, vo, vn, vs))
    def proj(vp): return float(np.sum((vm*np.conj(vp)).real)/np.sum(np.abs(vp)**2)), float(np.sum((vm*np.conj(vp)).imag)/np.sum(np.abs(vp)**2)), float(np.sqrt(np.sum(np.abs(vp)**2*vs**2/2))/np.sum(np.abs(vp)**2))
    res['r222_V'] = dict(n=len(vm), as_coded=proj(vo), corrected=proj(vn), rms_resid_as_coded=float(np.sqrt(np.mean(np.abs(vm - vo)**2))), rms_resid_corrected=float(np.sqrt(np.mean(np.abs(vm - vn)**2))))
    for k in ('r222_U', 'r222_V'): print(k, res[k])
    print('r222 lag slopes: mean %.4f +- %.4f registered, %.4f +- %.4f corrected' % (res['r222_lag']['mean_registered'], res['r222_lag']['sem_registered'], res['r222_lag']['mean_corrected'], res['r222_lag']['sem_corrected']))
    for l in lr:
        if l['changed']: print('   %-22s slope %.3f -> %.3f (+- %.3f)  rms residual %.4f -> %.4f' % (l['pair'], l['slope_registered'], l['slope_corrected'], l['slope_se'], l['rms_resid_registered'], l['rms_resid_corrected']))
    print('pc', res['stats']['pc']); res['seconds'] = time.time() - t0
    json.dump(res, open(os.path.join(DATA, 'r226_run.json'), 'w'), indent=1)
    for k in sorted(Rr): print('%s %s' % (k, 'PASS' if Rr[k] else 'FAIL'))
    print('run done in %.0f s' % res['seconds'])

if __name__ == '__main__':
    if len(sys.argv) < 2: usage('missing mode')
    m = sys.argv[1]
    if m == 'selftest': selftest()
    elif m == 'thresholds': thresholds()
    elif m in ('null', 'theory', 'run'):
        if len(sys.argv) < 3: usage(m + ' needs <scratch>')
        if not os.path.exists(os.path.join(sys.argv[2], 'zeros222.npz')): usage('missing zeros222.npz in ' + sys.argv[2])
        dict(null=null, theory=theory, run=run)[m](sys.argv[2])
    elif m == 'pc':
        if len(sys.argv) < 4 or sys.argv[3] not in ('1', '2'): usage('pc needs <scratch> <1|2>')
        pc(sys.argv[2], int(sys.argv[3]))
    else: usage('unknown mode %r' % m)
