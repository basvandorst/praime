#!/usr/bin/env python3
"""Round 224: the prefactor of the eps^(3/2) law for lost pairs of zeros, from first principles.

Z_b + eps Z_p loses c_+- eps^(3/2) N pairs of zeros (first order; c per sign of eps; N = extrema of the base).
Law (derivation in notes/PREFACTOR_23DEC.md; no fitted constant):

    c_+- = c0 * F * G_+-

  c0  independent prefactor.  Two versions:
      A (random-matrix): c0 = (2/(3 pi)) * < K(N_eff) (2 l sqrt(M0)/|Z_b'(gamma)|)^(3/2) >_zeros * E|Z_p/sqrt(M0)|^(3/2),
        K(N) = E_{N-2}|Lam|^(5/2) / (N^(3/2) E_{N-1}|Lam|^(1/2))  (exact CUE moments, Keating-Snaith product),
        N_eff = (1 - a)^(-1/2), a = small-gap coefficient of the pair correlation relative to GUE (prime sums);
      B (measured single-function ingredients): c0 = the count that the base's own extremum heights give against an
        independent draw from the marginal law of the perturbation, same eps and same estimator.
  F   exact Euler factor of E[(|L_p|/|L_b|)^(3/2)] against independence (Gaussian limit: exp(-(9/4) kappa)).
  G   Gaussian linear layer given a close pair (Z_b = Z_b' = 0): conditional variance of Z_p and its correlation r
      with the curvature, weight |curvature|^(5/2) |Z_p|^(3/2); averaged over the phase for shifted copies.

Usage: r224.py rmt                                  exact CUE constants + Monte Carlo (N = 6, seed 224)
       r224.py ingredients <scratch> <r206dir> <r217dir>   single-function ingredients, q = 5, 7, 13 (no joint counts)
       r224.py precheck <scratch> <r206dir> <r217dir>      the laws on the KNOWN objects of rounds 214/217
       r224.py theory <scratch> <r206dir> <r217dir>        fresh objects and their predictions -> r224_theory.json
       r224.py grid <scratch>                               grid of Z for the complex characters mod 11 to 4800
       r224.py run <scratch> <r206dir> <r217dir>           counts on the fresh objects, rules
<scratch> holds this round's grid (q = 11); <r206dir> holds grid_8000_0.025.npz; <r217dir> the q = 7, 13 grids.
Output: writeup/data/study/r224_<mode>.json.  Every mode prints to stdout: redirect to a log file."""
import sys, os, json, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r217 as R
DATA = R.DATA
R.GEN[11] = 2; R.TMAX[11] = 4800
EPS5 = R.EPS5; H = R.H
USED217 = {7: [149.3, 179.6, 217.8, 231.8], 13: [151.8, 177.3, 185.5, 280.7], 11: []}
SCOPE = 0.45                  # the Gaussian layer G is registered for s2_min >= SCOPE only
P0 = 400                      # primes up to P0 by quadrature in F, the rest in the Gaussian limit
NPH = 24                      # phases in the average of G for shifted copies

def usage(msg=''):
    if msg: print('ERROR:', msg)
    print('Usage:' + __doc__.split('Usage:')[1]); sys.exit(2)

# ------------------------------------------------------------------ random-matrix constants (exact)
def EL(N, s):
    """E_{CUE(N)} |Lambda(theta)|^s = G(1+s/2)^2 G(N+1) G(N+1+s) / (G(1+s) G(N+1+s/2)^2)  (Keating-Snaith; Barnes G
    continues the product prod_{j<=N} Gamma(j) Gamma(j+s)/Gamma(j+s/2)^2 to real N)."""
    import mpmath as mp
    G = mp.barnesg
    return float(G(1 + s/2)**2/G(1 + s)*G(N + 1)*G(N + 1 + s)/G(N + 1 + s/2)**2)

def Kn(N):
    return EL(N - 2, 2.5)/(N**1.5*EL(N - 1, 0.5))

_KT = None
def Kinterp(N):
    global _KT
    if _KT is None:
        g = np.linspace(1.2, 4.0, 57); _KT = (g, np.array([Kn(float(x)) for x in g]))
    return np.interp(N, _KT[0], _KT[1])

def cue(N, n, rng):
    """n Haar unitary matrices of size N: eigenangles sorted, shape (n, N)   (QR of Ginibre with the phase fix)"""
    out = np.empty((n, N))
    for i in range(n):
        A = (rng.standard_normal((N, N)) + 1j*rng.standard_normal((N, N)))/math.sqrt(2)
        Q, Rr = np.linalg.qr(A); d = np.diagonal(Rr); Q = Q*(d/np.abs(d))
        out[i] = np.sort(np.angle(np.linalg.eigvals(Q)))
    return out

def cue_stats(N, n, seed, xs=(0.02, 0.05), g0=0.2):
    """Monte Carlo of the three statistics used in the derivation:
    J = mean over eigenvalues of |Lam'|^(-3/2)          exact E_{N-1}|Lam|^(1/2)/N
    B(x) = P(height of the extremum between neighbours < x)/x^(3/2)   limit (4/(3 pi N)) E_{N-2}|Lam|^(5/2)
    Palm = mean of |R|^(-3/2) over pairs of gap < g0 (R = product over the other eigenvalues at the midpoint)
           limit E_{N-2}|Lam|^(5/2)/E_{N-2}|Lam|^4"""
    rng = np.random.default_rng(seed); th = cue(N, n, rng)
    d = th[:, :, None] - th[:, None, :]
    a = np.abs(2*np.sin(d/2)); idx = np.arange(N); a[:, idx, idx] = 1.0
    J = float(np.mean(np.prod(a, axis=2)**-1.5))
    nxt = np.roll(th, -1, axis=1); nxt[:, -1] += 2*np.pi
    lo = th.copy(); hi = nxt.copy()
    for _ in range(50):                       # zero of sum_j cot((x - th_j)/2) between neighbours (decreasing)
        mid = 0.5*(lo + hi)
        f = np.sum(1/np.tan((mid[:, :, None] - th[:, None, :])/2), axis=2)
        lo = np.where(f > 0, mid, lo); hi = np.where(f > 0, hi, mid)
    xm = 0.5*(lo + hi)
    hgt = np.prod(np.abs(2*np.sin((xm[:, :, None] - th[:, None, :])/2)), axis=2).ravel()
    B = {x: float(np.mean(hgt < x)/x**1.5) for x in xs}
    Bse = {x: float(1/math.sqrt(max(np.sum(hgt < x), 1))) for x in xs}
    gap = (nxt - th); mid = 0.5*(nxt + th)
    am = np.abs(2*np.sin((mid[:, :, None] - th[:, None, :])/2))
    j = np.arange(N); am[:, j, j] = 1.0; am[:, j, (j + 1) % N] = 1.0
    Rm = np.prod(am, axis=2); sel = gap < g0
    return dict(N=N, n=n, seed=seed, J=J, J_exact=EL(N - 1, 0.5)/N, B=B, B_rel_se=Bse,
                B_limit=4/(3*math.pi*N)*EL(N - 2, 2.5), palm=float(np.mean(Rm[sel]**-1.5)), palm_n=int(sel.sum()),
                palm_limit=EL(N - 2, 2.5)/EL(N - 2, 4.0),
                gap_frac=float(np.mean(gap < g0)), gap_frac_limit=N**2*(N**2 - 1)/(48*np.pi**2)*g0**3/3*(2*np.pi/N))

def rmt():
    t0 = time.time()
    res = {'K': {str(N): Kn(N) for N in (1.5, 1.75, 2, 3, 4, 6, 8, 16, 100, 10000)},
           'E4_check': [EL(4, 4.0), 5*36*7/12], 'E2_check': [EL(5, 2.0), 6.0]}
    assert abs(res['E4_check'][0] - res['E4_check'][1]) < 1e-9 and abs(res['E2_check'][0] - 6) < 1e-9
    import mpmath as mp
    G = mp.barnesg
    res['K_inf'] = float(G(2.25)**2/G(3.5)/(G(1.25)**2/G(1.5)))
    res['P_inf'] = 12*2**-1.5*res['K_inf']
    print('K(N):', {k: round(v, 4) for k, v in res['K'].items()}, ' K_inf %.5f  P_inf %.4f' % (res['K_inf'], res['P_inf']))
    mc = cue_stats(6, 60000, 224); res['mc'] = mc
    print('Monte Carlo CUE(6), %d matrices: J %.4f (exact %.4f)  B(x) %s rel. se %s (limit x -> 0: %.4f)  Palm %.4f on %d pairs of gap < 0.2 (limit %.4f)  P(gap < 0.2) %.5f (leading term %.5f)' % (
        mc['n'], mc['J'], mc['J_exact'], {k: round(v, 4) for k, v in mc['B'].items()}, {k: round(v, 3) for k, v in mc['B_rel_se'].items()}, mc['B_limit'], mc['palm'], mc['palm_n'], mc['palm_limit'], mc['gap_frac'], mc['gap_frac_limit']))
    res['seconds'] = time.time() - t0
    json.dump(res, open(os.path.join(DATA, 'r224_rmt.json'), 'w'), indent=1)

# ------------------------------------------------------------------ grids and single-function data
class Grids:
    def __init__(self, scratch, r206dir, r217dir):
        self.dirs = {5: r206dir, 7: r217dir, 13: r217dir, 11: scratch}
        self.t = {}; self.Z = {}; self.sf = {}
    def need(self, q):
        if q in self.t: return
        if q == 5:
            fn = os.path.join(self.dirs[5], 'grid_8000_0.025.npz')
            if not os.path.exists(fn): usage('missing ' + fn)
            d = np.load(fn); self.t[5] = d['t']; self.Z[(5, 1)] = d['z1']; self.Z[(5, 3)] = d['z2']
        else:
            fn = os.path.join(self.dirs[q], 'grid217_q%d_%d.npz' % (q, R.TMAX[q]))
            if not os.path.exists(fn): usage('missing ' + fn + (' (run mode grid)' if q == 11 else ''))
            d = np.load(fn); self.t[q] = d['t']
            for j, k in enumerate(d['ks']): self.Z[(q, int(k))] = d['z'][:, j]
    def replica(self, rep):
        qb, kb, qp, kp, D = rep
        assert qb == qp
        self.need(qb); t = self.t[qb]; n = len(t); nsh = int(round(abs(D)/H))
        assert abs(nsh*H - abs(D)) < 1e-9, 'shift is not a multiple of the grid step'
        Zb, Zp = self.Z[(qb, kb)], self.Z[(qp, kp)]
        if D >= 0: return t[:n - nsh], Zb[:n - nsh], Zp[nsh:n], R.parity(qb, kb)
        return t[nsh:n], Zb[nsh:n], Zp[:n - nsh], R.parity(qb, kb)
    def single(self, q, k):
        """single-function data of Z_k mod q on [14, T]: extremum heights vn = |v|/sqrt(M0), sorted |Z|/sqrt(M0) on
        every 4th grid point, zeros and Z' there."""
        if (q, k) in self.sf: return self.sf[(q, k)]
        self.need(q); t = self.t[q]; Z = self.Z[(q, k)]; a = R.parity(q, k)
        tc, v, _, nbad = R.extrema(t, Z, Z, a)
        vn = np.abs(v)/np.sqrt(R.M0_exact(q, tc, a))
        m = t >= 14.0
        zn = np.sort(np.abs(Z[m][::4])/np.sqrt(R.M0_exact(q, t[m][::4], a)))
        D1 = R.deriv(Z)
        i = np.nonzero(Z[:-1]*Z[1:] < 0)[0]; i = i[(i > 3) & (i < len(t) - 5)]
        f = Z[i]/(Z[i] - Z[i+1])
        for _ in range(4): f = f - R.lag(Z, i, f)/(R.lag(D1, i, f)*H)
        zs = t[i] + f*H; dz = R.lag(D1, i, f); ok = (zs >= 14.0) & (zs < t[-1] - 1); zs, dz = zs[ok], dz[ok]
        D2 = R.deriv(D1)
        g = R.gfun(t, a); Dc = D1 + g*Z
        j = np.nonzero(Dc[:-1]*Dc[1:] < 0)[0]; j = j[(j > 3) & (j < len(t) - 5)]
        fr = Dc[j]/(Dc[j] - Dc[j+1]); tcx = t[j] + fr*H; C = R.lag(D2, j, fr)
        self.sf[(q, k)] = dict(tc=tc, vn=vn, zn=zn, zeros=zs, dz=dz, a=a, nbad=nbad, tcx=tcx, C=C)
        return self.sf[(q, k)]

def c0_B(G, rep):
    """independent reference: sum over the base's extrema of P(|zn| > vn/e) / (2 N e^1.5), median over the five eps"""
    qb, kb, qp, kp, D = rep
    b = G.single(qb, kb); p = G.single(qp, kp)
    out = []
    for e in EPS5:
        surv = 1.0 - np.searchsorted(p['zn'], b['vn']/e)/len(p['zn'])
        out.append(float(surv.sum()/(2*len(b['vn'])*e**1.5)))
    return float(np.median(out)), out

_AT = {}
def a_table(q):
    """small-gap coefficient a(l) = R2(r)/((pi^2/3)(l r/pi)^2) at r = 0.03 from the pair-correlation formula
    R2 = 1 + Re[D(1+ir) + e^{-2 i l r} |zeta_q(1+ir)|^2 A(ir)]/(2 l^2)  (D, A: prime sums, code of round 222)."""
    if q not in _AT:
        import r222 as S
        c = (q, 1); r = np.array([0.03])
        Dv = float(S.Dpsi(r, c, c)[0].real); Gv = float(S.Gpsi(r, c, c)[0].real)
        l = np.linspace(1.0, 5.5, 91)
        R2 = 1 + (Dv + np.cos(2*l*r[0])*Gv)/(2*l*l)
        _AT[q] = (l, 3*R2/(l*r[0])**2)
    return _AT[q]

def a_of_l(q, l):
    g, a = a_table(q); return np.interp(l, g, a)

def c0_A(G, rep):
    qb, kb, qp, kp, D = rep
    b = G.single(qb, kb); p = G.single(qp, kp)
    l = R.ell(b['zeros'], qb, b['a']); M0 = R.M0_exact(qb, b['zeros'], b['a'])
    a = np.clip(a_of_l(qb, l), 0.05, 0.95); Ne = (1 - a)**-0.5
    Jw = float(np.mean(Kinterp(Ne)*(2*l*np.sqrt(M0)/np.abs(b['dz']))**1.5))
    m = float(np.mean(p['zn']**1.5))
    return 2/(3*math.pi)*Jw*m

def ingredients_of(G, q, k):
    s = G.single(q, k); a = s['a']; zs = s['zeros']
    l = R.ell(zs, q, a); M0 = R.M0_exact(q, zs, a)
    gp = np.diff(zs)*R.ell(0.5*(zs[1:] + zs[:-1]), q, a)/math.pi
    am = {x: float(np.mean(gp < x)/(math.pi**2/9*x**3*(1 - 18*math.pi**2/225*x*x))) for x in (0.2, 0.3)}
    n3 = int(np.sum(gp < 0.3))
    Jn = float(np.mean((2*l/np.abs(s['dz']))**1.5)); Jnn = float(np.mean((2*l*np.sqrt(M0)/np.abs(s['dz']))**1.5))
    j = np.searchsorted(zs, s['tcx']); ok = (j > 0) & (j < len(zs))
    gg = np.full(len(s['tcx']), 9.0); gg[ok] = zs[j[ok]] - zs[j[ok] - 1]
    lc = R.ell(np.maximum(s['tcx'], 1.0), q, a); sel = ok & (gg*lc/math.pi < 0.35) & (s['tcx'] >= 14)
    palm = float(np.mean((4*lc[sel]**2/np.abs(s['C'][sel]))**1.5))
    palm_se = float(np.std((4*lc[sel]**2/np.abs(s['C'][sel]))**1.5)/math.sqrt(sel.sum()))
    abk = float(np.mean(a_of_l(q, l))); Ne = float(np.mean((1 - np.clip(a_of_l(q, l), .05, .95))**-0.5))
    Bn = {x: float(np.mean(s['vn'] < x)/x**1.5) for x in (0.035, 0.07, 0.14)}
    return dict(q=q, k=k, zeros=len(zs), extrema=len(s['vn']), bad=s['nbad'], l_mean=float(l.mean()),
                a_measured=am, pairs_below_0p3=n3, a_formula=abk, N_eff=Ne, K_Neff=float(Kinterp(Ne)),
                J_n=Jn, J_nn=Jnn, m15=float(np.mean(s['zn']**1.5)), m15_gauss=R.absmom(1.5),
                palm=palm, palm_se=palm_se, palm_pairs=int(sel.sum()), P_measured=palm/Jn,
                P_model=4.2441*float(Kinterp(Ne))/abk, P_inf=2.9584,
                Bn=Bn, Bn_model_A=4/(3*math.pi)*float(np.mean(Kinterp((1 - np.clip(a_of_l(q, l), .05, .95))**-0.5)*(2*l*np.sqrt(M0)/np.abs(s['dz']))**1.5)),
                c0_B=c0_B(G, (q, k, q, k, 0.0))[0], c0_A=c0_A(G, (q, k, q, k, 0.0)))

def ingredients(scratch, d206, d217, qs=(5, 7, 13), tag='ingredients'):
    t0 = time.time(); G = Grids(scratch, d206, d217); rows = []
    for q in qs:
        ks = [1, 3] if q == 5 else R.complex_ks(q)
        for k in ks:
            r = ingredients_of(G, q, k); rows.append(r)
            print('q %2d k %2d zeros %5d l %.3f | a meas %.3f (x<0.3, %d pairs) formula %.3f N_eff %.3f | J_nn %.3f m15 %.4f | Palm %.2f+-%.2f P meas %.3f model %.3f | Bn %s model A %.3f | c0: B %.4f A %.4f' % (
                q, k, r['zeros'], r['l_mean'], r['a_measured'][0.3], r['pairs_below_0p3'], r['a_formula'], r['N_eff'], r['J_nn'], r['m15'], r['palm'], r['palm_se'], r['P_measured'], r['P_model'],
                {x: round(v, 3) for x, v in r['Bn'].items()}, r['Bn_model_A'], r['c0_B'], r['c0_A']), flush=True)
    for q in qs:
        rs = [r for r in rows if r['q'] == q]
        print('q %2d mean: a meas %.3f formula %.3f | P meas %.3f model %.3f | c0 B %.4f A %.4f ratio B/A %.3f | c_gen(217) %.4f' % (
            q, np.mean([r['a_measured'][0.3] for r in rs]), np.mean([r['a_formula'] for r in rs]), np.mean([r['P_measured'] for r in rs]), np.mean([r['P_model'] for r in rs]),
            np.mean([r['c0_B'] for r in rs]), np.mean([r['c0_A'] for r in rs]), np.mean([r['c0_B'] for r in rs])/np.mean([r['c0_A'] for r in rs]), R.c_generic(q, 1, 14.0, R.TMAX[q])))
    json.dump({'rows': rows, 'seconds': time.time() - t0}, open(os.path.join(DATA, 'r224_%s.json' % tag), 'w'), indent=1)
    return rows

# ------------------------------------------------------------------ F: exact Euler factor
_TH = np.exp(1j*np.linspace(0, 2*np.pi, 4096, endpoint=False))
def Ip(p, w):
    r = p**-0.5
    return float(np.mean(np.abs(1 - w*r*_TH)**-1.5*np.abs(1 - r*_TH)**1.5))

def Iind(p):
    r = p**-0.5
    return float(np.mean(np.abs(1 - r*_TH)**-1.5)*np.mean(np.abs(1 - r*_TH)**1.5))

def Ffac(rep):
    """F = prod_p I_p(w_p)/(I_p^+ I_p^-), I_p(w) = mean over theta of |1 - w e^{i theta}/sqrt p|^(-3/2) |1 - e^{i theta}/sqrt p|^(3/2),
    w_p = conj(psi(p) p^{iD}), psi = chi_b conj(chi_p); primes above P0 in the Gaussian limit exp(-(9/4) kappa_p).
    Returns kappa, F, exp(-(9/4) kappa)."""
    qb, kb, qp, kp, D = rep
    kap = R.kappa(qb, kb, qp, kp, D)
    ta = R.chi_table(qb, kb); tb = R.chi_table(qp, kp); lnF = 0.0; ksmall = 0.0
    for pp in R.primes(100000):
        pp = int(pp)
        if pp > P0: break
        psi = ta[pp % qb]*np.conj(tb[pp % qp])
        if abs(psi) < 1e-9: continue
        z = psi*np.exp(1j*D*math.log(pp))
        ksmall += 0.5*sum((z**k).real/(k*k*pp**k) for k in range(1, 60))
        lnF += math.log(Ip(pp, np.conj(z))/Iind(pp))
    return kap, math.exp(lnF - 2.25*(kap - ksmall)), math.exp(-2.25*kap)

# ------------------------------------------------------------------ G: Gaussian linear layer at a close pair
def dcoef(rep, K=6):
    """Taylor coefficients d_j of L(1 - iD + z, psi) at z = 0, psi = chi_b conj(chi_p)"""
    qb, kb, qp, kp, D = rep
    if kb == kp:
        import mpmath as mp
        mp.mp.dps = 20
        f = lambda z: mp.zeta(1 - 1j*D + z)*(1 - mp.mpf(qb)**(-(1 - 1j*D + z)))
        return [complex(x) for x in R.taylor_circle(f, K)]
    assert D == 0
    return R.series(qb, (kb - kp) % (qb - 1))[1]

def efac(rep, lo, hi):
    """constant phase of E[Z_b Z_p] = 2 Re[e m_0]: e = (omega_p/omega_b) <exp(i(vartheta_b - vartheta_p))> (D = 0)"""
    qb, kb, qp, kp, D = rep
    if kb == kp: return 1.0 + 0j
    ob = np.sqrt(R.root_number(qb, kb)); op = np.sqrt(R.root_number(qp, kp))
    t = np.linspace(lo, hi, 2001)
    ph = np.mean(np.exp(1j*(R.vartheta(t, qb, R.parity(qb, kb)) - R.vartheta(t, qp, R.parity(qp, kp)))))
    return complex(op/ob*ph/abs(ph))

def Gfac(rep, lm):
    """G_+, G_- = <(s2^2/M0)^(3/4) J_+-(r)>/J_+(0): s2^2 = Var(Z_p | Z_b = Z_b' = 0), r = corr(Z_b'', Z_p | same),
    J_+-(r) = E[|x|^(5/2) |y|^(3/2); xy >< 0] for a standard pair of correlation r.  Cross moments
    E[Z_b^(i)(t) Z_p^(j)(t + D)] = 2 Re[i^i (-i)^j e e^{-i Phi} m_{i+j}], m_k = k! sum_j d_j l^(k-j)/(k-j)!;
    shifted copy: Phi = vartheta(t + D) - vartheta(t) uniform (NPH phases); D = 0: Phi = 0.  + : lost for eps > 0."""
    qb, kb, qp, kp, D = rep
    d = dcoef(rep); e = efac(rep, 14.0, R.TMAX[qb])
    M = [R.Mk(qb, j, lm) for j in range(5)]
    m = [math.factorial(k)*sum(d[j]*lm**(k - j)/math.factorial(k - j) for j in range(k + 1)) for k in range(5)]
    j0 = R.absmom(2.5)*R.absmom(1.5)/2
    phases = np.linspace(0, 2*np.pi, NPH, endpoint=False) if kb == kp else [0.0]
    gp = gm = 0.0; rr = []; ss = []
    for ph in phases:
        S = np.zeros((6, 6))
        for i in range(3):
            for j in range(3):
                w = (1j)**i*(-1j)**j
                S[i, j] = S[3 + i, 3 + j] = w.real*M[i + j]
                S[i, 3 + j] = 2*(w*e*np.exp(-1j*ph)*m[i + j]).real; S[3 + j, i] = S[i, 3 + j]
        A = S[:2, :2]; B = S[:2, 2:]; C = S[2:, 2:] - B.T @ np.linalg.solve(A, B)
        sc, s2 = math.sqrt(C[0, 0]), math.sqrt(C[1, 1]); r = C[0, 1]/(sc*s2)
        jp, jm = R.Jint(2.5, 1.5, r, n=801)
        f = (s2*s2/M[0])**0.75/j0
        gp += f*jp; gm += f*jm; rr.append(float(r)); ss.append(float(s2*s2/M[0]))
    n = len(phases)
    return dict(G_plus=gp/n, G_minus=gm/n, r_max=float(np.max(np.abs(rr))), r0=rr[0], s2_min=float(np.min(ss)),
                EZZ=float(2*(e*m[0]).real), e=[e.real, e.imag])

# ------------------------------------------------------------------ predictions and measurement
def predict(G, ob):
    """all laws for an object; c0 averaged over the replicas (weights: extrema of the base)"""
    rep = ob['reps'][0]; qb = rep[0]
    kap, F, Fg = Ffac(rep)
    w = np.array([len(G.single(r[0], r[1])['vn']) for r in ob['reps']], dtype=float); w /= w.sum()
    cB = float(sum(wi*c0_B(G, r)[0] for wi, r in zip(w, ob['reps'])))
    cA = float(sum(wi*c0_A(G, r) for wi, r in zip(w, ob['reps'])))
    lm = float(sum(wi*np.mean(R.ell(G.single(r[0], r[1])['tc'], qb, G.single(r[0], r[1])['a'])) for wi, r in zip(w, ob['reps'])))
    return finish(ob, kap, F, Fg, cB, cA, lm)

def finish(ob, kap, F, Fg, cB, cA, lm):
    rep = ob['reps'][0]; qb = rep[0]
    g = Gfac(rep, lm)
    T = R.TMAX[qb] - abs(rep[4]); cgen = R.c_generic(qb, R.parity(qb, rep[1]), 14.0, T)
    out = dict(kappa=kap, F=F, F_gauss=Fg, c0_B=cB, c0_A=cA, l_mean=lm, **g, c_gen=cgen, c217=cgen*Fg)
    for nm, c0 in (('B', cB), ('A', cA)):
        out['c_plus_' + nm] = c0*F*g['G_plus']; out['c_minus_' + nm] = c0*F*g['G_minus']
        out['c_' + nm] = c0*F*(g['G_plus'] + g['G_minus'])/2
    out['share_minus'] = g['G_minus']/(g['G_plus'] + g['G_minus']); out['in_scope'] = bool(g['s2_min'] >= SCOPE)
    return out

def measure(G, ob, rng, nboot=400):
    """round 217's estimator (median over the eps with >= 30 pairs, else pooled; Poisson bootstrap) + the share"""
    vs, zs, nbad = [], [], 0
    for rep in ob['reps']:
        t, b, pz, a = G.replica(rep)
        tc, v, z, nb = R.extrema(t, b, pz, a)
        vs.append(v); zs.append(z); nbad += nb
    v = np.concatenate(vs); z = np.concatenate(zs); n = len(v)
    ec = np.abs(v/z); plus = (z*v < 0)
    lost = ec < EPS5[-1]; el = ec[lost]; pl = plus[lost]
    ind = np.array([(el < e) for e in EPS5], dtype=float)
    out = {'n_extrema': n, 'n_bad_base_extrema': nbad, 'counts': [int(x) for x in ind.sum(axis=1)],
           'counts_plus': [int(x) for x in (ind*pl).sum(axis=1)], 'counts_minus': [int(x) for x in (ind*~pl).sum(axis=1)]}
    w = rng.poisson(1.0, size=(nboot, len(el))).astype(float)
    for key, msk, ps in (('c', np.ones(len(el), dtype=bool), False), ('c_plus', pl, True), ('c_minus', ~pl, True)):
        kc = (ind*msk).sum(axis=1)
        c, sel = R.estimate(kc, n, ps)
        out[key] = c; out[key + '_how'] = sel[0]
        if c is None: out[key + '_se_ln'] = None; continue
        bs = np.array([R.estimate(k, n, ps, sel)[0] for k in (w*msk) @ ind.T])
        out[key + '_se_ln'] = float(np.std(np.log(np.maximum(bs, 1e-12))))
    km, kp_ = out['counts_minus'][-1], out['counts_plus'][-1]
    out['share_minus_meas'] = km/(km + kp_) if km + kp_ > 0 else None
    out['share_se'] = math.sqrt(km*kp_/(km + kp_)**3) if km*kp_ > 0 else None
    return out

def fam(q, k): return dict(name='family q=%d k=%d' % (q, k), kind='family', reps=[(q, k, q, q - 1 - k, 0.0), (q, q - 1 - k, q, k, 0.0)])
def shift(q, D): return dict(name='shift q=%d D=%.1f' % (q, D), kind='shift', reps=[(q, 1, q, 1, D), (q, 1, q, 1, -D), (q, q - 2, q, q - 2, D), (q, q - 2, q, q - 2, -D)])
def pair(q, k, j):
    """base Z_k, perturbation Z_j, same modulus, D = 0.  t -> -t maps (Z_k, Z_j) to (Z_{q-1-k}, Z_{q-1-j}); the cross
    moments are invariant only if the parities are equal (vartheta_b - vartheta_p changes sign otherwise): two
    replicas for equal parity, one for mixed parity."""
    reps = [(q, k, q, j, 0.0)]
    if R.parity(q, k) == R.parity(q, j): reps.append((q, q - 1 - k, q, q - 1 - j, 0.0))
    return dict(name='pair q=%d base %d pert %d' % (q, k, j), kind='pair', reps=reps)

def known_objects():
    obs = [dict(name='family q=5', kind='family', reps=[(5, 1, 5, 3, 0.0), (5, 3, 5, 1, 0.0)])]
    obs += [dict(name='shift q=5 D=%.1f' % D, kind='shift', reps=[(5, 1, 5, 1, D), (5, 1, 5, 1, -D), (5, 3, 5, 3, D), (5, 3, 5, 3, -D)]) for D in R.SHIFTS5 + R.USED214]
    obs += [fam(13, k) for k in (1, 5, 2, 3, 4)] + [fam(7, 1), fam(7, 2)]
    obs += [shift(7, D) for D in R.SHIFTS7] + [shift(13, D) for D in R.SHIFTS13]
    return obs

def table(rows, laws=('B', 'A', '217')):
    """pooled statistics of y = ln(measured/predicted) for the sign-blind constant"""
    out = {}
    for law in laws:
        key = 'c217' if law == '217' else 'c_' + law
        y = np.array([math.log(r['c']/r[key]) for r in rows if r['c']])
        out[law] = dict(n=len(y), mean=float(y.mean()), se=float(y.std(ddof=1)/math.sqrt(len(y))), sd=float(y.std(ddof=1)), rms=float(np.sqrt(np.mean(y*y))))
    return out

def evaluate(G, obs, seed, preds=None):
    rng = np.random.default_rng(seed); rows = []
    for ob in obs:
        p = preds[ob['name']] if preds else predict(G, ob)
        m = measure(G, ob, rng)
        row = dict(name=ob['name'], kind=ob['kind'], q=ob['reps'][0][0], **p, **m); rows.append(row)
        f = lambda x: '%.3f' % x if x else 'n/a'
        print('%-28s kap %+.3f F %.3f G+ %.3f G- %.3f | c meas %s x/ %.2f pred B %.3f A %.3f 217 %.3f | ratio B %.2f A %.2f 217 %.2f | c+ %s (%.3f) c- %s (%.3f) share %s (%.3f)' % (
            ob['name'], p['kappa'], p['F'], p['G_plus'], p['G_minus'], f(m['c']), math.exp(m['c_se_ln']), p['c_B'], p['c_A'], p['c217'],
            m['c']/p['c_B'], m['c']/p['c_A'], m['c']/p['c217'], f(m['c_plus']), p['c_plus_B'], f(m['c_minus']), p['c_minus_B'], f(m['share_minus_meas']), p['share_minus']), flush=True)
    return rows

def precheck(scratch, d206, d217):
    t0 = time.time(); G = Grids(scratch, d206, d217)
    # code checks against known constants (rounds 214, 217)
    g5 = Gfac((5, 1, 5, 3, 0.0), 3.9446); k5 = R.kappa(5, 1, 5, 3, 0.0); k137 = R.kappa(5, 1, 5, 1, 137.5)
    print('checks: E[Z1 Z2] mod 5 = %.6f (0.732255); kappa family %.6f (-0.459798); kappa shift 137.5 %.6f (+0.220761)' % (g5['EZZ'], k5, k137))
    assert abs(g5['EZZ'] - 0.732255) < 2e-6 and abs(k5 + 0.459798) < 2e-6 and abs(k137 - 0.220761) < 2e-6
    rows = evaluate(G, known_objects(), 2240)
    old = {r['name']: r for r in json.load(open(os.path.join(DATA, 'r217_run.json')))['rows']}
    chk = [('family q=13 k=1', 'family q=13 k=1 (order 12)'), ('shift q=7 D=231.8', 'shift q=7 k=1 D=231.8'), ('shift q=5 D=105.2', 'shift q=5 D=105.2')]
    for a, b in chk:
        ra = [r for r in rows if r['name'] == a][0]
        print('check: %s  c %.6f, c+ %.6f, c- %.6f; round 217: %.6f, %.6f, %.6f' % (a, ra['c'], ra['c_plus'], ra['c_minus'], old[b]['c'], old[b]['c_plus'], old[b]['c_minus']))
        assert abs(ra['c'] - old[b]['c']) < 1e-9 and abs(ra['c_plus'] - old[b]['c_plus']) < 1e-9 and abs(ra['c_minus'] - old[b]['c_minus']) < 1e-9
    res = {'rows': rows}
    for nm, sel in (('all', lambda r: True), ('q=5 shifts', lambda r: r['q'] == 5 and r['kind'] == 'shift'), ('q=7,13', lambda r: r['q'] != 5),
                    ('families', lambda r: r['kind'] == 'family'), ('in scope', lambda r: r['in_scope']), ('in scope, shifts', lambda r: r['in_scope'] and r['kind'] == 'shift'), ('out of scope', lambda r: not r['in_scope']), ('217 primary set (31)', lambda r: not (r['q'] == 5 and (r['kind'] == 'family' or float(r['name'].split('=')[-1]) in R.USED214)))):
        tb = table([r for r in rows if sel(r)]); res[nm] = tb
        print('%-22s' % nm, ' | '.join('%s: n %d mean %+.3f +- %.3f sd %.3f rms %.3f' % (k, v['n'], v['mean'], v['se'], v['sd'], v['rms']) for k, v in tb.items()))
    fr = [r for r in rows if r['kind'] == 'family']
    x = np.array([r['share_minus'] for r in fr]); y = np.array([r['share_minus_meas'] for r in fr])
    co, se, sd = R.ols([x], y); res['share_fit'] = dict(slope=float(co[1]), se=float(se[1]), intercept=float(co[0]), sd=sd)
    print('families: measured share of the minus sign on predicted: slope %.3f +- %.3f, intercept %+.3f, sd %.3f' % (co[1], se[1], co[0], sd))
    for sg in ('plus', 'minus'):
        yy = np.array([math.log(r['c_' + sg]/r['c_%s_B' % sg]) for r in fr if r['c_' + sg]])
        y0 = np.array([math.log(r['c_' + sg]/r['c217']) for r in fr if r['c_' + sg]])
        print('families c_%s: ln(meas/pred B) mean %+.3f rms %.3f; against the sign-blind law of 217: rms %.3f' % (sg, yy.mean(), np.sqrt(np.mean(yy*yy)), np.sqrt(np.mean(y0*y0))))
    sh = [r for r in rows if r['kind'] == 'shift']
    km = sum(r['counts_minus'][-1] for r in sh); kp_ = sum(r['counts_plus'][-1] for r in sh)
    print('shifts: pooled share of the minus sign %.4f +- %.4f (%d pairs)' % (km/(km + kp_), 0.5/math.sqrt(km + kp_), km + kp_))
    res['seconds'] = time.time() - t0
    json.dump(res, open(os.path.join(DATA, 'r224_precheck.json'), 'w'), indent=1)

# ------------------------------------------------------------------ fresh objects
SH7 = [117.5, 122.9, 132.0, 161.6, 203.1, 243.7, 308.6, 318.9]; SH13 = [58.3, 86.7, 145.8, 199.7, 295.1, 310.8, 324.1, 344.3]; SH11 = [113.1, 171.6, 185.5, 205.7, 275.0]   # frozen (theory reproduces the selection)
PAIRS13 = [(1, 5), (5, 1), (1, 3), (3, 1), (3, 5), (5, 3), (4, 5), (5, 4), (1, 2), (2, 1)]   # frozen (theory reproduces the selection)

def select_pairs13(lm):
    """q = 13, ordered pairs (base k, perturbation j), both complex, j not in {k, 12 - k}, ranked by the predicted share
    of the minus sign.  Equal parity (two replicas; canonical k <= 5): the 2 largest, the 2 smallest, the 2 nearest
    to 1/2.  Mixed parity (one replica): the 2 largest and the 2 smallest."""
    same, mixed = [], []
    for k in R.complex_ks(13):
        for j in R.complex_ks(13):
            if j in (k, 12 - k): continue
            eq = R.parity(13, k) == R.parity(13, j)
            if eq and k > 5: continue
            g = Gfac((13, k, 13, j, 0.0), lm); (same if eq else mixed).append((round(g['G_minus']/(g['G_plus'] + g['G_minus']), 9), k, j))
    same.sort(); mixed.sort(); mid = sorted(same[2:-2], key=lambda x: (abs(x[0] - 0.5), x[1], x[2]))[:2]
    return [(k, j) for _, k, j in same[:2] + same[-2:] + mid + mixed[:2] + mixed[-2:]]

PAIRS7 = [(1, 2), (2, 1), (1, 4), (4, 1), (5, 4), (4, 5), (5, 2), (2, 5)]      # every non-conjugate ordered pair mod 7 (all of mixed parity)

def fresh_objects(pairs13, sh=None):
    sh = sh or {7: SH7, 13: SH13, 11: SH11}
    obs = [shift(7, D) for D in sh[7]] + [shift(13, D) for D in sh[13]] + [shift(11, D) for D in sh[11]]
    obs += [fam(11, k) for k in (1, 2, 3, 4)]
    obs += [pair(7, k, j) for k, j in PAIRS7]
    obs += [pair(13, k, j) for k, j in pairs13]
    return obs

def theory(scratch, d206, d217):
    """Predictions for the fresh objects.  Uses single-function data of q = 7, 13 (allowed) and nothing of q = 11:
    c0 for q = 11 is the mean of the q = 7 and q = 13 values (stated in the registration)."""
    t0 = time.time(); G = Grids(scratch, d206, d217)
    sel = {}
    for q, nt, na in ((7, 5, 3), (13, 5, 3), (11, 3, 2)):
        s, rng_ = R.select_shifts(q, 40.0, 350.0, nt, na, USED217[q]); sel[q] = s
        print('q = %d: selected shifts %s (kappa range of the scan %+.3f .. %+.3f)' % (q, s, rng_[0], rng_[1]))
    assert (not SH7) or (sel[7] == SH7 and sel[13] == SH13 and sel[11] == SH11), 'frozen shift lists differ from the selection: %s' % sel
    SHL = sel
    lm13 = float(np.mean([np.mean(R.ell(G.single(13, k)['tc'], 13, G.single(13, k)['a'])) for k in (1, 2, 3, 4, 5)]))
    p13 = select_pairs13(lm13); print('q = 13 pairs (base, perturbation):', p13)
    assert not PAIRS13 or [tuple(x) for x in PAIRS13] == p13, 'frozen pair list differs'
    ref = {}
    for q in (7, 13):
        ks = R.complex_ks(q)
        ref[q] = dict(cB=float(np.mean([c0_B(G, (q, k, q, k, 0.0))[0] for k in ks])), cA=float(np.mean([c0_A(G, (q, k, q, k, 0.0)) for k in ks])),
                      lm=float(np.mean([np.mean(R.ell(G.single(q, k)['tc'], q, G.single(q, k)['a'])) for k in ks])))
    tt = np.linspace(14, 4800, 4001); w = R.ell(tt, 11, 1); lm11 = float(np.sum(w*w)/np.sum(w))     # mean of l over the zeros
    tr = {q: Iind(q)/Iind(11)*(lm11/ref[q]['lm'])**1.125 for q in (7, 13)}                          # transfer: missing Euler factor and N^(9/8)
    cB11 = 0.5*(ref[7]['cB']*tr[7] + ref[13]['cB']*tr[13]); cA11 = 0.5*(ref[7]['cA']*tr[7] + ref[13]['cA']*tr[13])
    print('transfer factors to q = 11: from 7: %.4f, from 13: %.4f; c0_B %.4f and %.4f' % (tr[7], tr[13], ref[7]['cB']*tr[7], ref[13]['cB']*tr[13]))
    print('reference c0: q=7 B %.4f A %.4f; q=13 B %.4f A %.4f; q=11 (mean): B %.4f A %.4f, l_mean %.4f' % (ref[7]['cB'], ref[7]['cA'], ref[13]['cB'], ref[13]['cA'], cB11, cA11, lm11))
    rows = []
    for ob in fresh_objects(p13, SHL):
        q = ob['reps'][0][0]
        if q == 11:
            kap, F, Fg = Ffac(ob['reps'][0]); p = finish(ob, kap, F, Fg, cB11, cA11, lm11)
        else: p = predict(G, ob)
        if q != 11 and ob['kind'] == 'pair':        # covariance check of the formula for E[Z_b Z_p] (no count)
            mm = []
            for r_ in ob['reps']:
                t_, b_, pz_, a_ = G.replica(r_); mk_ = t_ >= 14; mm.append(float(np.mean(b_[mk_]*pz_[mk_])))
            p['EZZ_measured'] = mm
            assert max(abs(x - p['EZZ']) for x in mm) < 0.05, 'covariance formula fails for %s: %s against %s' % (ob['name'], mm, p['EZZ'])
        rows.append(dict(name=ob['name'], kind=ob['kind'], q=q, reps=ob['reps'], **p))
        print('%-28s kappa %+.4f F %.4f (Gauss %.4f) G+ %.4f G- %.4f r0 %+.3f s2min %.3f | c0 B %.4f A %.4f | c+ %.4f c- %.4f c %.4f (A: %.4f) | 217: %.4f | share- %.4f' % (
            ob['name'], p['kappa'], p['F'], p['F_gauss'], p['G_plus'], p['G_minus'], p['r0'], p['s2_min'], p['c0_B'], p['c0_A'], p['c_plus_B'], p['c_minus_B'], p['c_B'], p['c_A'], p['c217'], p['share_minus']) + ('  out of scope' if not p['in_scope'] else '') + ('  E[Zb Zp] formula %+.4f measured %s' % (p['EZZ'], np.round(p['EZZ_measured'], 4)) if 'EZZ_measured' in p else ''), flush=True)
    json.dump({'objects': rows, 'pairs13': p13, 'shifts': {str(k): v for k, v in sel.items()}, 'reference': ref, 'c0_q11': [cB11, cA11, lm11]},
              open(os.path.join(DATA, 'r224_theory.json'), 'w'), indent=1)
    print('seconds %.1f' % (time.time() - t0))

def run(scratch, d206, d217):
    t0 = time.time(); G = Grids(scratch, d206, d217)
    th = json.load(open(os.path.join(DATA, 'r224_theory.json')))
    preds = {r['name']: {k: v for k, v in r.items() if k not in ('name', 'kind', 'q', 'reps')} for r in th['objects']}
    obs = fresh_objects([tuple(x) for x in th['pairs13']], {int(k): v for k, v in th['shifts'].items()})
    rows = evaluate(G, obs, 224, preds)
    res = {'rows': rows, 'rules': {}}; RU = res['rules']
    for r in rows:                                    # secondary, not registered as numbers: c0 of q = 11 by the procedure of law B
        if r['q'] == 11:
            ob = [o for o in obs if o['name'] == r['name']][0]
            w = np.array([len(G.single(x[0], x[1])['vn']) for x in ob['reps']], dtype=float); w /= w.sum()
            r['c0_B_procedure'] = float(sum(wi*c0_B(G, x)[0] for wi, x in zip(w, ob['reps'])))
            r['c0_A_procedure'] = float(sum(wi*c0_A(G, x) for wi, x in zip(w, ob['reps'])))
    q11 = [r for r in rows if r['q'] == 11]
    if q11:
        res['q11_c0'] = dict(registered_B=q11[0]['c0_B'], procedure_B=float(np.mean([r['c0_B_procedure'] for r in q11])), registered_A=q11[0]['c0_A'], procedure_A=float(np.mean([r['c0_A_procedure'] for r in q11])))
        print('q = 11: c0 registered (transfer) B %.4f A %.4f; by the procedure on the q = 11 grid: B %.4f A %.4f' % (res['q11_c0']['registered_B'], res['q11_c0']['registered_A'], res['q11_c0']['procedure_B'], res['q11_c0']['procedure_A']))
    res['excluded_insufficient'] = [r['name'] for r in rows if not r['c']]
    out = [r for r in rows if r['c'] and not r['in_scope']]
    res['out_of_scope'] = [[r['name'], r['c']/r['c_B'], r['c']/r['c217']] for r in out]
    RU['R9_out_of_scope_pattern'] = bool(len(out) > 0 and all(r['c']/r['c_B'] > 1.15 for r in out))
    ok = [r for r in rows if r['c'] and r['in_scope']]
    tb = table(ok); res['pooled'] = tb
    print('pooled ln(measured/predicted):', ' | '.join('%s: n %d mean %+.3f +- %.3f sd %.3f rms %.3f' % (k, v['n'], v['mean'], v['se'], v['sd'], v['rms']) for k, v in tb.items()))
    B, A, O = tb['B'], tb['A'], tb['217']
    RU['R1_pooled_ratio_B'] = bool(abs(B['mean']) <= max(3*B['se'], 0.10))
    RU['R2_B_better_than_217'] = bool(B['rms'] < O['rms'])
    dev = [abs(math.log(r['c']/r['c_B'])) for r in ok]; n13 = int(np.sum(np.array(dev) <= math.log(1.3)))
    res['R3_within_1.3'] = [n13, len(ok)]; RU['R3_within_1.3'] = bool(n13 >= 0.8*len(ok))
    RU['R4_stable_factor_A'] = bool(abs(A['mean'] - A_REF) <= max(3*A['se'], 0.10))
    RU['R4b_A_no_constant'] = bool(abs(A['mean']) <= max(3*A['se'], 0.10))
    d0 = [r for r in rows if r['kind'] in ('family', 'pair') and r['share_minus_meas'] is not None and r['c']]
    t0_ = table(d0, laws=('B',))['B']; res['D0_pooled_B'] = t0_; RU['R10_D0_pooled_ratio_B'] = bool(abs(t0_['mean']) <= max(3*t0_['se'], 0.10))
    x = np.array([r['share_minus'] for r in d0]); y = np.array([r['share_minus_meas'] for r in d0])
    co, se, sd = R.ols([x], y); res['share_fit'] = dict(n=len(d0), slope=float(co[1]), se=float(se[1]), intercept=float(co[0]), sd=sd)
    RU['R5_share_slope'] = bool(len(d0) >= 8 and abs(co[1] - 1) <= max(3*se[1], 0.35))
    side = [(r['share_minus'] - 0.5)*(r['share_minus_meas'] - 0.5) > 0 for r in d0 if abs(r['share_minus'] - 0.5) >= 0.10]
    res['R6_side'] = [int(np.sum(side)), len(side)]; RU['R6_share_side'] = bool(len(side) >= 4 and np.sum(side) >= 0.8*len(side))
    sh = [r for r in rows if r['kind'] == 'shift']
    km = sum(r['counts_minus'][-1] for r in sh); kp_ = sum(r['counts_plus'][-1] for r in sh); s = km/(km + kp_); sse = 0.5/math.sqrt(km + kp_)
    res['shift_share'] = [s, sse, km + kp_]; RU['R7_shift_share'] = bool(abs(s - 0.5) <= max(3*sse, 0.03))
    ys = []; y0 = []
    for r in d0:
        for sg in ('plus', 'minus'):
            if r['c_' + sg]: ys.append(math.log(r['c_' + sg]/r['c_%s_B' % sg])); y0.append(math.log(r['c_' + sg]/r['c217']))
    res['per_sign'] = dict(n=len(ys), rms_B=float(np.sqrt(np.mean(np.square(ys)))), rms_217=float(np.sqrt(np.mean(np.square(y0)))), mean_B=float(np.mean(ys)))
    RU['R8_per_sign_better'] = bool(res['per_sign']['rms_B'] < res['per_sign']['rms_217'])
    for kind in ('shift', 'family', 'pair'):
        res['by_kind_' + kind] = table([r for r in ok if r['kind'] == kind])
        print('%-7s' % kind, ' | '.join('%s: n %d mean %+.3f +- %.3f rms %.3f' % (k, v['n'], v['mean'], v['se'], v['rms']) for k, v in res['by_kind_' + kind].items()))
    print('share fit (D = 0 objects): n %d slope %.3f +- %.3f intercept %+.3f sd %.3f; side %s; shifts pooled share %.4f +- %.4f' % (len(d0), co[1], se[1], co[0], sd, res['R6_side'], s, sse))
    print('per sign (D = 0 objects): n %d rms about law B %.3f, about the sign-blind law of 217 %.3f, mean %+.3f' % (res['per_sign']['n'], res['per_sign']['rms_B'], res['per_sign']['rms_217'], res['per_sign']['mean_B']))
    for k, v in RU.items(): print('%-24s %s' % (k, 'pass' if v else 'FAIL'))
    res['bad_base_extrema'] = int(sum(r['n_bad_base_extrema'] for r in rows)); res['seconds'] = time.time() - t0
    json.dump(res, open(os.path.join(DATA, 'r224_run.json'), 'w'), indent=1)

A_REF = 0.106    # registered: mean ln(measured/predicted A) on the 43 known objects in scope (precheck, before the registration)

if __name__ == '__main__':
    if len(sys.argv) < 2: usage('missing mode')
    mode = sys.argv[1]
    if mode == 'rmt': rmt()
    elif mode == 'grid':
        if len(sys.argv) < 3: usage('grid needs <scratch>')
        t0 = time.time(); t, Z, im = R.grid(sys.argv[2], 11, R.TMAX[11], build=True)
        print('grid q = 11 to %d: %d points, characters %s, max imaginary part %.3g, %.0f s' % (R.TMAX[11], len(t), sorted(Z), im, time.time() - t0))
    elif mode in ('ingredients', 'precheck', 'theory', 'run'):
        if len(sys.argv) < 5: usage(mode + ' needs <scratch> <r206dir> <r217dir>')
        {'ingredients': ingredients, 'precheck': precheck, 'theory': theory, 'run': run}[mode](*sys.argv[2:5])
    else: usage('unknown mode ' + mode)
