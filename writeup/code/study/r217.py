#!/usr/bin/env python3
"""Round 217: registered test of the amplitude law of round 214 on fresh objects.

Law (heuristic): a base function Z_b perturbed by eps * Z_p loses c eps^(3/2) N pairs of zeros (per sign of
eps), c = c_gen * exp(-(9/4) kappa), kappa = cov(ln|L_b|, ln|L_p|) from the primes, c_gen the constant of an
independent perturbation (round 214's Gaussian model with the fourth power of the curvature).
Registered in writeup/data/study/preregister/round217.txt.  Note: notes/AMPLITUDE_23DEC.md.

Usage: r217.py theory [--select]            no data: kappa formula and its checks, the objects, predictions
       r217.py validate <scratch> <r206dir> code checks on known objects only (mod 5 grid, mpmath, constants)
       r217.py grid <scratch> <q> <T>       grid of Z for every complex character mod q (q = 7, 13), step 0.025
       r217.py run <scratch> <r206dir>      first-order counts on the registered objects, fit, rules
<scratch> holds the grids of this round; <r206dir> holds grid_8000_0.025.npz (r206.py builds it).
Output: writeup/data/study/r217_<mode>.json."""
import sys, os, json, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', '..', 'data', 'study')
H = 0.025
EPS5 = [0.0132, 0.0181, 0.0247, 0.0339, 0.0464]
GEN = {5: 2, 7: 3, 13: 2}
USED214 = [37.5, 61.3, 88.8, 100.0, 117.3, 137.5, 151.9, 169.2, 186.5, 203.8, 221.1, 238.4, 255.7, 290.3]
B2K = [1/6, -1/30, 1/42, -1/30, 5/66, -691/2730, 7/6, -3617/510, 43867/798, -174611/330,
       854513/138, -236364091/2730]
TMAX = {5: 8000, 7: 5000, 13: 4700}

def usage(msg=''):
    if msg: print('ERROR:', msg)
    print('Usage:' + __doc__.split('Usage:')[1])
    sys.exit(2)

# ------------------------------------------------------------------ characters
def chi_table(q, k):
    """chi_k mod q (q prime): chi(g^j) = exp(2 pi i j k/(q-1)), g = GEN[q]; table indexed by n mod q."""
    tab = np.zeros(q, dtype=complex); x = 1
    for j in range(q - 1):
        tab[x] = np.exp(2j*np.pi*((j*k) % (q - 1))/(q - 1)); x = x*GEN[q] % q
    return tab

def parity(q, k):
    return 0 if abs(chi_table(q, k)[q - 1] - 1) < 1e-9 else 1

def root_number(q, k):
    """W(chi) = tau(chi)/(i^a sqrt q); omega = sqrt(W) (principal branch)."""
    tab = chi_table(q, k); a = parity(q, k)
    tau = sum(tab[n]*np.exp(2j*np.pi*n/q) for n in range(q))
    return tau/((1j)**a*math.sqrt(q))

def order(q, k):
    return (q - 1)//math.gcd(q - 1, k)

# ------------------------------------------------------------------ L on the line (Euler-Maclaurin per class)
def class_sums(s, q, c=2.5):
    """S_a(s) = sum_{n = a mod q} n^-s, a = 1 .. q-1 (analytic continuation): direct sum over n < qM plus the
    Euler-Maclaurin tail of each class qm + a, m >= M.  Returns array (len(s), q) with column 0 unused."""
    s = np.asarray(s, dtype=complex)
    tmax = np.max(np.abs(s.imag))
    M = int(max(12, np.ceil(c*tmax/(2*np.pi))))
    n = np.arange(1, q*M)
    E = np.exp(-np.outer(s, np.log(n)))
    out = np.zeros((len(s), q), dtype=complex)
    for a in range(1, q):
        out[:, a] = E[:, (n % q) == a].sum(axis=1)
    del E
    for a in range(1, q):
        x = float(q)*M + a
        xs = np.exp(-s*np.log(x))
        tail = x*xs/(q*(s - 1)) + xs/2
        poch = s.copy(); fact = 2.0; xp = xs/x
        for k in range(1, len(B2K) + 1):
            tail += B2K[k-1]/fact*float(q)**(2*k-1)*poch*xp
            poch = poch*(s + 2*k - 1)*(s + 2*k)
            fact *= (2*k + 1)*(2*k + 2)
            xp = xp/x**2
        out[:, a] += tail
    return out

def vartheta(t, q, a):
    from scipy.special import loggamma
    return 0.5*t*np.log(q/np.pi) + loggamma(0.25 + 0.5*a + 0.5j*t).imag

def gfun(t, a):
    """d/dt ln|(q/pi)^((s+a)/2) Gamma((s+a)/2)| at s = 1/2 + it = -(1/2) Im psi(1/4 + a/2 + it/2)."""
    from scipy.special import digamma
    return -0.5*digamma(0.25 + 0.5*a + 0.5j*np.asarray(t, dtype=float)).imag

def ell(t, q, a):
    from scipy.special import digamma
    return 0.5*math.log(q/math.pi) + 0.5*np.real(digamma(0.25 + 0.5*a + 0.5j*np.asarray(t, dtype=float)))

def Zvalues(t, q, ks):
    """Z_k(t) = omega_k^-1 e^{i vartheta} L(1/2 + it, chi_k) for k in ks: complex array (len(t), len(ks));
    the imaginary part is the error."""
    S = class_sums(0.5 + 1j*np.asarray(t, dtype=float), q)
    out = np.empty((len(t), len(ks)), dtype=complex)
    for j, k in enumerate(ks):
        om = np.sqrt(root_number(q, k))
        out[:, j] = np.exp(1j*vartheta(t, q, parity(q, k)))*(S @ chi_table(q, k))/om
    return out

def complex_ks(q):
    return [k for k in range(1, q - 1) if order(q, k) > 2]

def grid(scratch, q, T, build=False):
    """Z_k on t = H, 2H, ..., T for every complex character mod q (cached)."""
    fn = os.path.join(scratch, 'grid217_q%d_%d.npz' % (q, T))
    if os.path.exists(fn):
        d = np.load(fn); return d['t'], {int(k): d['z'][:, j] for j, k in enumerate(d['ks'])}, float(d['imag'])
    if not build: usage('grid file %s missing: run mode grid first' % fn)
    ks = complex_ks(q)
    t = H*np.arange(1, int(round(T/H)) + 1)
    z = np.empty((len(t), len(ks))); im = 0.0; i = 0
    while i < len(t):
        terms = q*max(12, 2.5*t[min(i + 2000, len(t) - 1)]/(2*np.pi))
        nb = int(max(50, min(2000, 2.5e6/terms)))
        zz = Zvalues(t[i:i+nb], q, ks)
        im = max(im, float(np.abs(zz.imag).max()))
        z[i:i+nb] = zz.real; i += nb
    np.savez(fn, t=t, z=z, ks=np.array(ks), imag=im)
    return t, {k: z[:, j] for j, k in enumerate(ks)}, im

# ------------------------------------------------------------------ kappa
_PR = None
def primes(P=100000):
    global _PR
    if _PR is None or _PR[-1] < P - 200:
        s = np.ones(P + 1, dtype=bool); s[:2] = False
        for i in range(2, int(P**0.5) + 1):
            if s[i]: s[i*i::i] = False
        _PR = np.nonzero(s)[0]
    return _PR[_PR <= P]

def psi_values(qa, ka, qb, kb, n):
    """psi(n) = chi_a(n) conj(chi_b(n))"""
    return chi_table(qa, ka)[n % qa]*np.conj(chi_table(qb, kb)[n % qb])

def kappa_primesum(qa, ka, qb, kb, D, P=100000, K=4):
    """kappa = (1/2) Re sum_{p <= P} sum_{k <= K} (psi(p) p^{iD})^k/(k^2 p^k)   (round 214's truncation: P = 1e5, K = 4)"""
    p = primes(P); z = psi_values(qa, ka, qb, kb, p)*np.exp(1j*D*np.log(p))/p
    return 0.5*float(sum(np.sum(z**k).real/(k*k) for k in range(1, K + 1)))

def kappa(qa, ka, qb, kb, D, P=100000):
    """kappa = cov(ln|L(1/2 + it, chi_a)|, ln|L(1/2 + i(t + D), chi_b)|) over random t (independent phases p^-it):
    (1/2) Re [ ln L(1 - iD, psi) - sum_p sum_{k >= 2} (1/k - 1/k^2) (psi(p) p^{iD})^k / p^k ],  psi = chi_a conj(chi_b).
    ln L(1 - iD, psi) by mpmath; the correction over p <= P (absolutely convergent, tail < 1/(4 P ln P))."""
    import mpmath as mp
    mp.mp.dps = 20
    s = mp.mpc(1, -D)
    same = (qa == qb and ka == kb)
    if same:
        if D == 0: raise ValueError('kappa of a function with itself at D = 0 is infinite')
        lnL = mp.log(mp.zeta(s)) + mp.log(1 - mp.mpf(qa)**(-s))
    else:
        Q = qa*qb//math.gcd(qa, qb)
        tab = [mp_chi(qa, ka)[n % qa]*mp.conj(mp_chi(qb, kb)[n % qb]) for n in range(Q)]
        lnL = mp.log(L_mp(s, tab))
    # only Re ln L is used: the branch of the logarithm does not matter
    p = primes(P); z = psi_values(qa, ka, qb, kb, p)*np.exp(1j*D*np.log(p))/p
    corr = 0.0; zk = z.copy()
    for k in range(2, 60):
        zk = zk*z; corr += (1/k - 1/(k*k))*float(np.sum(zk).real)
    return 0.5*(float(mp.re(lnL)) - corr)

def mp_chi(q, k):
    """chi_k mod q to working precision"""
    import mpmath as mp
    tab = [mp.mpc(0)]*q; x = 1
    for j in range(q - 1):
        tab[x] = mp.expjpi(mp.mpf(2*((j*k) % (q - 1)))/(q - 1)); x = x*GEN[q] % q
    return tab

def L_mp(s, tab):
    """sum_n tab[n mod Q] n^-s for a table of sum zero: Hurwitz form; at s = 1 the digamma form (no pole)."""
    import mpmath as mp
    Q = len(tab)
    if s == 1: return -sum(tab[a]*mp.digamma(mp.mpf(a)/Q) for a in range(1, Q))/Q
    return mp.mpf(Q)**(-s)*sum(tab[a]*mp.zeta(s, mp.mpf(a)/Q) for a in range(1, Q))

def taylor_circle(f, K, rad=0.5, n=64):
    """Taylor coefficients at 0 of an analytic f by the trapezoid rule on a circle (exponentially convergent)."""
    import mpmath as mp
    vals = [f(rad*mp.expjpi(mp.mpf(2*j)/n)) for j in range(n)]
    return [sum(v*mp.expjpi(-mp.mpf(2*j*i)/n) for j, v in enumerate(vals))/n/mp.mpf(rad)**i for i in range(K + 1)]

def kappa_scan(qa, ka, qb, kb, Ds, P=100000, K=4):
    """kappa(D) on an array of shifts by the truncated prime sum (p <= P, k <= K; error about 1e-3: used for the
    selection only, the registered values come from kappa())."""
    p = primes(P); w = psi_values(qa, ka, qb, kb, p)/p; lp = np.log(p)
    out = np.empty(len(Ds))
    for i, D in enumerate(Ds):
        z = w*np.exp(1j*D*lp)
        out[i] = 0.5*sum(np.sum(z**k).real/(k*k) for k in range(1, K + 1))
    return out

def kappa1(qa, ka, qb, kb, D, P=100000):
    """kappa_1 = (1/2) Re sum_{p,k} ln p (psi(p) p^{iD})^k/(k p^k) = -pi cov(zero density of the base, ln|perturbation|)
    = (1/2) Re [ -(L'/L)(1 - iD, psi) - sum_p sum_{k >= 2} (1 - 1/k) ln p (psi(p) p^{iD})^k / p^k ]."""
    import mpmath as mp
    mp.mp.dps = 20
    s = mp.mpc(1, -D)
    if qa == qb and ka == kb:
        if D == 0: raise ValueError('infinite')
        q = mp.mpf(qa)
        mlog = -mp.diff(mp.zeta, s)/mp.zeta(s) - mp.log(q)*q**(-s)/(1 - q**(-s))
    else:
        Q = qa*qb//math.gcd(qa, qb)
        tab = [mp_chi(qa, ka)[n % qa]*mp.conj(mp_chi(qb, kb)[n % qb]) for n in range(Q)]
        c = taylor_circle(lambda u: L_mp(s + u, tab), 1, rad=0.25, n=32)
        mlog = -c[1]/c[0]
    p = primes(P); z = psi_values(qa, ka, qb, kb, p)*np.exp(1j*D*np.log(p))/p; lp = np.log(p)
    corr = 0.0; zk = z.copy()
    for k in range(2, 60):
        zk = zk*z; corr += (1 - 1/k)*float(np.sum(lp*zk).real)
    return 0.5*(float(mp.re(mlog)) - corr)

# ------------------------------------------------------------------ Gaussian model (round 214, generalised to q)
def absmom(p):
    return 2**(p/2)*math.gamma((p + 1)/2)/math.sqrt(math.pi)

def Jint(a, b, r, n=1601, L=8.0):
    x = np.linspace(-L, L, n); dx = x[1] - x[0]
    w = np.exp(-x*x/2)/math.sqrt(2*math.pi)*dx
    X, Zz = np.meshgrid(x, x, indexing='ij')
    Y = r*X + math.sqrt(1 - r*r)*Zz
    f = np.abs(X)**a*np.abs(Y)**b*w[:, None]*w[None, :]
    return float(f[X*Y > 0].sum()), float(f[X*Y < 0].sum())

_SER = {}
def series(q, k2=None, K=6):
    """Laurent coefficients c_j (j = -1 ..) of zeta(1+s)(1 - q^(-1-s)); Taylor coefficients d_j of
    L(1+s, chi_k2 mod q) (complex) when k2 is given."""
    key = (q, k2)
    if key in _SER: return _SER[key]
    import mpmath as mp
    mp.mp.dps = 30
    zl = [mp.mpf(1)] + [(-1)**n*mp.stieltjes(n)/mp.factorial(n) for n in range(K + 2)]
    el = [1 - mp.mpf(1)/q] + [-(mp.mpf(1)/q)*(-mp.log(q))**n/mp.factorial(n) for n in range(1, K + 3)]
    c = [float(sum(zl[i]*el[n - i] for i in range(n + 1))) for n in range(K + 2)]
    d = None
    if k2 is not None:
        tab = mp_chi(q, k2)
        d = [complex(x) for x in taylor_circle(lambda s: L_mp(1 + s, tab), K)]
    _SER[key] = (c, d); return c, d

def Mk(q, k, l):
    c, _ = series(q)
    return 2*math.factorial(k)*sum(c[j + 1]*l**(k - j)/math.factorial(k - j) for j in range(-1, k + 1))

def mk(q, k2, k, l):
    _, d = series(q, k2)
    return math.factorial(k)*sum(d[j]*l**(k - j)/math.factorial(k - j) for j in range(0, k + 1))

def band_l(q, a, lo, hi):
    return ell(np.linspace(lo, hi, 4001), q, a)

def c_generic(q, a, lo, hi, k=4):
    """Palm-k constant per sign for an independent perturbation of the same variance, band [lo, hi]."""
    l = band_l(q, a, lo, hi); lm = float(l.mean())
    M = [float(np.mean([Mk(q, j, x) for x in l[::8]])) for j in range(5)]
    sc = math.sqrt(M[4] - M[2]**2/M[0]); s2 = math.sqrt(M[0])
    pref = (math.pi**2/9)*(lm/math.pi)**3*8**1.5*(s2/sc)**1.5/absmom(k)
    return pref*absmom(k - 1.5)*absmom(1.5)/2

def family_model(q, kch, lo, hi, k=4):
    """Palm-k model for the conjugate family of chi_kch mod q: r = corr(Z1'', Z2 | Z1 = Z1' = 0), c_+, c_-.
    E[Z1^(a) Z2^(b)] = 2 Re[i^a (-i)^b W^-1 m_{a+b}], m_j from L(1+s, chi^2)."""
    a = parity(q, kch); l = band_l(q, a, lo, hi)[::8]; lm = float(l.mean())
    k2 = (2*kch) % (q - 1)
    M = [float(np.mean([Mk(q, j, x) for x in l])) for j in range(5)]
    m = [complex(np.mean([mk(q, k2, j, x) for x in l])) for j in range(5)]
    e = 1/root_number(q, kch)
    S = np.zeros((6, 6))
    for i in range(3):
        for j in range(3):
            w = (1j)**i*(-1j)**j
            S[i, j] = S[3 + i, 3 + j] = w.real*M[i + j]
            S[i, 3 + j] = 2*(w*e*m[i + j]).real; S[3 + j, i] = S[i, 3 + j]
    A = S[:2, :2]; B = S[:2, 2:]; C = S[2:, 2:] - B.T @ np.linalg.solve(A, B)
    sc, s2 = math.sqrt(C[0, 0]), math.sqrt(C[1, 1]); r = C[0, 1]/(sc*s2)
    jp, jm = Jint(k - 1.5, 1.5, r)
    pref = (math.pi**2/9)*(lm/math.pi)**3*8**1.5*(s2/sc)**1.5/absmom(k)
    return dict(r=float(r), c_plus=pref*jp, c_minus=pref*jm, share_minus=jm/(jp + jm), E_Z1Z2=float(S[0, 3]), l_mean=lm, M0=M[0])

def M0_exact(q, t, a):
    """E Z^2 = (1 - 1/q)(2 l + 2 gamma + 2 ln q/(q-1)), l = vartheta'(t)   (= 2 c_-1 l + 2 c_0)"""
    return 2*series(q)[0][0]*ell(t, q, a) + 2*series(q)[0][1]

# ------------------------------------------------------------------ objects
def objects():
    """The registered objects.  Each: name, kind, base (q, k), pert (q, k), D, replicas.
    A replica is (q_b, k_b, q_p, k_p, D): base Z_{k_b}(t), perturbation Z_{k_p}(t + D)."""
    obs = []
    fams = [(13, 1), (13, 5), (13, 2), (13, 3), (13, 4), (7, 1), (7, 2)]
    for q, k in fams:
        kb = q - 1 - k
        obs.append(dict(name='family q=%d k=%d (order %d)' % (q, k, order(q, k)), kind='family', q=q, k=k, kp=kb, D=0.0,
                        reps=[(q, k, q, kb, 0.0), (q, kb, q, k, 0.0)]))
    for D in SHIFTS5:
        obs.append(dict(name='shift q=5 D=%.1f' % D, kind='shift', q=5, k=1, kp=1, D=D,
                        reps=[(5, 1, 5, 1, D), (5, 1, 5, 1, -D), (5, 3, 5, 3, D), (5, 3, 5, 3, -D)]))
    for q, Ds in ((7, SHIFTS7), (13, SHIFTS13)):
        for D in Ds:
            obs.append(dict(name='shift q=%d k=1 D=%.1f' % (q, D), kind='shift', q=q, k=1, kp=1, D=D,
                            reps=[(q, 1, q, 1, D), (q, 1, q, 1, -D), (q, q - 2, q, q - 2, D), (q, q - 2, q, q - 2, -D)]))
    for k7 in (1, 5, 2, 4):
        obs.append(dict(name='cross q=5 k=1 x q=7 k=%d' % k7, kind='cross', q=5, k=1, qp=7, kp=k7, D=0.0,
                        reps=[(5, 1, 7, k7, 0.0), (5, 3, 7, 6 - k7, 0.0)]))
    for D in CONTROLS:
        obs.append(dict(name='control q=5 k=1 x q=7 k=1 D=%.1f' % D, kind='control', q=5, k=1, qp=7, kp=1, D=D,
                        reps=[(5, 1, 7, 1, D), (5, 3, 7, 5, -D)]))
    return obs

# chosen by `r217.py theory` (the selection rule is in the registration) and frozen here before the run
SELECT = '--select' in sys.argv      # theory --select reruns the selection; otherwise the frozen lists are used
SHIFTS5 = [53.2, 55.7, 65.0, 105.2, 112.1, 120.0, 158.2, 231.4, 233.9, 245.4, 267.8, 273.4, 292.7, 326.1, 337.9, 343.7]
SHIFTS7 = [149.3, 179.6, 217.8, 231.8]
SHIFTS13 = [151.8, 177.3, 185.5, 280.7]
CONTROLS = [29.9, 120.0, 284.0]

def predict(ob):
    qb, kb, qp, kp, D = ob['reps'][0]
    kap = kappa(qb, kb, qp, kp, D)
    T = min(TMAX[qb], TMAX[qp]) - abs(D)
    cg = c_generic(qb, parity(qb, kb), 14.0, T)
    return kap, cg, cg*math.exp(-2.25*kap)

def select_shifts(q, Dlo, Dhi, ntar, nanch, used):
    """Selection rule: scan D = Dlo, Dlo + 0.1, ..., Dhi; drop D within 2.0 of a used shift; targets = ntar equally
    spaced values from min kappa to max kappa: for each target the D nearest in kappa, at least 2.0 from every D
    already chosen; anchors: in each of nanch equal parts of [Dlo, Dhi] the D with the smallest |kappa|, same spacing rule."""
    Ds = np.round(np.arange(Dlo, Dhi + 0.05, 0.1), 1)
    kap = kappa_scan(q, 1, q, 1, Ds)
    ok = np.array([all(abs(D - u) >= 2.0 for u in used) for D in Ds])
    chosen = []
    def free(i): return ok[i] and all(abs(Ds[i] - c) >= 2.0 for c in chosen)
    edges = np.linspace(Dlo, Dhi, nanch + 1)
    for a, b in zip(edges[:-1], edges[1:]):
        idx = [i for i in range(len(Ds)) if a <= Ds[i] <= b and free(i)]
        chosen.append(float(Ds[min(idx, key=lambda i: abs(kap[i]))]))
    lo, hi = kap[ok].min(), kap[ok].max()
    for tg in np.linspace(lo, hi, ntar):
        idx = [i for i in range(len(Ds)) if free(i)]
        chosen.append(float(Ds[min(idx, key=lambda i: abs(kap[i] - tg))]))
    return sorted(chosen), (float(lo), float(hi))

def theory():
    out = {}
    # 1. kappa formula against round 214
    ph = json.load(open(os.path.join(DATA, 'r214_posthoc.json')))
    old = {r['name']: r['kappa'] for r in ph['rows']}
    chk = []
    for name, v in old.items():
        if name == 'family': a = (5, 1, 5, 3, 0.0)
        else: a = (5, 1, 5, 1, float(name.split()[1]))
        ps = kappa_primesum(*a); cf = kappa(*a)
        chk.append({'name': name, 'r214': v, 'prime_sum_1e5_k4': ps, 'closed_form': cf})
        print('%-12s r214 %+.6f  prime sum (p <= 1e5, k <= 4) %+.6f  closed form %+.6f  diff %+.1e' % (name, v, ps, cf, cf - v))
    out['kappa_check'] = chk
    out['max_abs_primesum_minus_r214'] = max(abs(c['prime_sum_1e5_k4'] - c['r214']) for c in chk)
    out['max_abs_closed_minus_r214'] = max(abs(c['closed_form'] - c['r214']) for c in chk)
    print('max |prime sum - r214| = %.2e   max |closed form - r214| = %.2e' % (out['max_abs_primesum_minus_r214'], out['max_abs_closed_minus_r214']))
    # truncation: closed form with P = 1e5 against P = 1e6
    d = abs(kappa(5, 1, 5, 3, 0.0, P=1000000) - kappa(5, 1, 5, 3, 0.0)); out['closed_form_P_1e5_vs_1e6'] = d
    print('closed form, correction over p <= 1e5 against p <= 1e6: %.1e' % d)
    # 1b. round 214's boost (old data) against kappa and kappa_1: H2 predicts ln boost = -(6/l) kappa_1
    sh = [r for r in ph['rows'] if r['name'] != 'family']
    k0 = np.array([kappa(5, 1, 5, 1, float(r['name'].split()[1])) for r in sh]); k1 = np.array([kappa1(5, 1, 5, 1, float(r['name'].split()[1])) for r in sh])
    lb = np.log([r['boost'] for r in sh]); lc = np.log([r['c_sum_per_sign'] for r in sh])
    def ols(X, y):
        A = np.column_stack([np.ones(len(y))] + list(X)); co, res, *_ = np.linalg.lstsq(A, y, rcond=None)
        r = y - A @ co; s2 = float(r @ r)/(len(y) - A.shape[1]); se = np.sqrt(np.diag(s2*np.linalg.inv(A.T @ A)))
        return co, se, math.sqrt(s2)
    out['old214'] = {'kappa': k0.tolist(), 'kappa1': k1.tolist(), 'corr_kappa_kappa1': float(np.corrcoef(k0, k1)[0, 1])}
    for nm, X, y in (('ln c on kappa', [k0], lc), ('ln c on kappa, kappa1', [k0, k1], lc), ('ln boost on kappa', [k0], lb),
                     ('ln boost on kappa1', [k1], lb), ('ln boost on kappa, kappa1', [k0, k1], lb)):
        co, se, sd = ols(X, y)
        out['old214'][nm] = {'coef': co.tolist(), 'se': se.tolist(), 'resid_sd': sd}
        print('round 214 data (14 shifts): %-28s coef %s  se %s  resid sd %.3f' % (nm, np.round(co, 3), np.round(se, 3), sd), flush=True)
    print('corr(kappa, kappa1) over the 14 old shifts: %.3f' % out['old214']['corr_kappa_kappa1'], flush=True)
    # 2. c_gen check: 0.538 for mod 5 on [14, 8000]
    cg5 = c_generic(5, 1, 14.0, 8000.0); fm5 = family_model(5, 1, 14.0, 8000.0)
    print('mod 5 [14, 8000]: c_gen %.4f (round 214: 0.5383)  family r %.4f c+ %.3f c- %.3f E Z1Z2 %.6f (0.732255)' % (
        cg5, fm5['r'], fm5['c_plus'], fm5['c_minus'], fm5['E_Z1Z2']))
    out['mod5'] = {'c_gen': cg5, **fm5}
    # 3. selection of shifts (only kappa is computed)
    global SHIFTS5, SHIFTS7, SHIFTS13, CONTROLS
    if SELECT:
        s5, rg5 = select_shifts(5, 25.0, 400.0, 13, 3, USED214)
        s7, rg7 = select_shifts(7, 25.0, 300.0, 2, 2, [])
        s13, rg13 = select_shifts(13, 25.0, 300.0, 2, 2, [])
        # controls: base mod 5 (k=1), perturbation mod 7 (k=1) shifted by D: the three D in [25, 300], one per third, with smallest |kappa|
        Ds = np.round(np.arange(25.0, 300.05, 0.1), 1)
        kc = kappa_scan(5, 1, 7, 1, Ds)
        ctl = []
        for a, b in zip(np.linspace(25, 300, 4)[:-1], np.linspace(25, 300, 4)[1:]):
            idx = [i for i in range(len(Ds)) if a <= Ds[i] <= b]
            ctl.append(float(Ds[min(idx, key=lambda i: abs(kc[i]))]))
        print('SHIFTS5 =', s5, ' kappa range of the scan', rg5)
        print('SHIFTS7 =', s7, rg7); print('SHIFTS13 =', s13, rg13); print('CONTROLS =', ctl)
        print('cross-modulus kappa over D in [25, 300]: min %+.4f max %+.4f' % (kc.min(), kc.max()))
        out['selection'] = {'SHIFTS5': s5, 'SHIFTS7': s7, 'SHIFTS13': s13, 'CONTROLS': ctl, 'scan_range': {'5': rg5, '7': rg7, '13': rg13}}
        assert (s5, s7, s13, ctl) == (SHIFTS5, SHIFTS7, SHIFTS13, CONTROLS), 'selection differs from the frozen lists'
        print('selection reproduces the frozen lists')
    rows = []
    for ob in objects():
        kap, cg, cp = predict(ob)
        qb_, kb_ = ob['reps'][0][:2]
        lm = float(band_l(qb_, parity(qb_, kb_), 14.0, min(TMAX[qb_], TMAX[ob['reps'][0][2]]) - abs(ob['D'])).mean())
        row = {'name': ob['name'], 'kind': ob['kind'], 'kappa': kap, 'kappa_primesum_1e5_k4': kappa_primesum(*ob['reps'][0]), 'c_gen': cg, 'c_pred': cp,
               'kappa1': kappa1(*ob['reps'][0]), 'l_mean': lm}
        row['c_pred_H2'] = cp*math.exp(-1.5*row['kappa1']/lm)
        # the mirror replica must have the same kappa (symmetry t -> -t, checked here)
        row['kappa_all_reps'] = [kappa(*r) for r in ob['reps']]
        if ob['kind'] == 'family':
            fm = family_model(ob['q'], ob['k'], 14.0, TMAX[ob['q']])
            row.update(r=fm['r'], palm_c_plus=fm['c_plus'], palm_c_minus=fm['c_minus'], share_minus=fm['share_minus'], E_Z1Z2=fm['E_Z1Z2'],
                       W_arg=float(np.angle(root_number(ob['q'], ob['k']))), parity=parity(ob['q'], ob['k']))
        rows.append(row)
        print('%-36s kappa %+.4f (prime sum %+.4f; reps spread %.1e)  c_gen %.4f  c_pred %.4f | kappa1 %+.4f l %.3f H2 %.4f' % (
            ob['name'], kap, row['kappa_primesum_1e5_k4'], max(row['kappa_all_reps']) - min(row['kappa_all_reps']), cg, cp, row['kappa1'], lm, row['c_pred_H2'])
            + ('  r %+.4f share_minus %.3f E[Z1Z2] %+.4f' % (row['r'], row['share_minus'], row['E_Z1Z2']) if ob['kind'] == 'family' else ''), flush=True)
    out['objects'] = rows
    # heights and spacings
    from scipy.special import loggamma
    for q in (5, 7, 13):
        T = TMAX[q]; a = 1
        out['N_q%d' % q] = float(vartheta(np.array([float(T)]), q, a)[0]/math.pi)
        print('q = %d: T = %d, vartheta(T)/pi = %.0f zeros, mean spacing at T %.3f (grid step %.3f, stencil 3 steps = %.3f)' % (
            q, T, out['N_q%d' % q], math.pi/float(ell(T, q, a)), H, 3*H))
    json.dump(out, open(os.path.join(DATA, 'r217_theory.json'), 'w'), indent=1)

# ------------------------------------------------------------------ data: extrema and first-order counts
def deriv(z, h=H):
    """6th-order central difference (stencil of 3 steps on each side); the 3 points at each end are copied."""
    d = np.zeros_like(z); c = [3/4, -3/20, 1/60]
    for k in (1, 2, 3):
        d[3:-3] += c[k-1]*(z[3+k:len(z)-3+k] - z[3-k:len(z)-3-k])
    d /= h; d[:3] = d[3]; d[-3:] = d[-4]
    return d

def lag(Z, i, x):
    return (-x*(x-1)*(x-2)/6*Z[i-1] + (x+1)*(x-1)*(x-2)/2*Z[i] - (x+1)*x*(x-2)/2*Z[i+1] + (x+1)*x*(x-1)/6*Z[i+2])

def extrema(t, base, pert, a, tmin=14.0):
    """Extrema of the completed base function (zeros of Z' + g Z): position tc, value v of the base, value z of the
    perturbation there; n_bad = extrema on the wrong side of the axis (v and the curvature of equal sign)."""
    g = gfun(t, a); Dc = deriv(base) + g*base
    i = np.nonzero(Dc[:-1]*Dc[1:] < 0)[0]
    i = i[(i > 3) & (i < len(t) - 5)]
    fr = Dc[i]/(Dc[i] - Dc[i+1]); tc = t[i] + fr*H
    v = lag(base, i, fr); z = lag(pert, i, fr); sg = np.sign(Dc[i+1] - Dc[i])
    ok = (tc >= tmin) & (tc < t[-1] - 1)
    return tc[ok], v[ok], z[ok], int(np.sum((v*sg > 0)[ok]))

class Grids:
    def __init__(self, scratch, r206dir):
        fn = os.path.join(r206dir, 'grid_8000_0.025.npz')
        if not os.path.exists(fn): usage('missing ' + fn)
        d = np.load(fn)
        self.t = {5: d['t']}; self.Z = {(5, 1): d['z1'], (5, 3): d['z2']}
        self.scratch = scratch
    def need(self, q):
        if q not in self.t:
            t, Z, im = grid(self.scratch, q, TMAX[q])
            self.t[q] = t
            for k, z in Z.items(): self.Z[(q, k)] = z
    def replica(self, rep):
        """base Z_{kb}(t) and perturbation Z_{kp}(t + D) on the common grid; a perturbation of another modulus is
        multiplied by sqrt(E Z_b^2(t)/E Z_p^2(t + D)) (formula M0_exact)."""
        qb, kb, qp, kp, D = rep
        self.need(qb); self.need(qp)
        n = min(len(self.t[qb]), len(self.t[qp])); nsh = int(round(abs(D)/H))
        assert abs(nsh*H - abs(D)) < 1e-9, 'shift is not a multiple of the grid step'
        Zb, Zp, t = self.Z[(qb, kb)], self.Z[(qp, kp)], self.t[qb]
        if D >= 0: tb, b, pz = t[:n - nsh], Zb[:n - nsh], Zp[nsh:n]
        else: tb, b, pz = t[nsh:n], Zb[nsh:n], Zp[:n - nsh]
        if qb != qp:
            pz = pz*np.sqrt(M0_exact(qb, tb, parity(qb, kb))/M0_exact(qp, np.maximum(tb + D, 1.0), parity(qp, kp)))
        return tb, b, pz, parity(qb, kb)

def estimate(kc, n, per_sign=False, sel=None):
    """c from counts kc[e] of lost pairs at the five eps among n extrema.  Sign-blind mean per sign: k/(2 n e^1.5);
    per sign: k/(n e^1.5).  Rule: median over the eps with at least 30 pairs if there are at least three of them,
    else the pooled value sum k / (f n sum e^1.5) over all five eps (needs sum k >= 30, else None)."""
    f = 1.0 if per_sign else 2.0
    kc = np.asarray(kc, dtype=float)
    e15 = np.array(EPS5)**1.5
    if sel is None:
        q = kc >= 30
        if q.sum() >= 3: sel = ('median', q)
        elif kc.sum() >= 30: sel = ('pooled', np.ones(5, dtype=bool))
        else: return None, ('insufficient', q)
    how, q = sel
    if how == 'median': return float(np.median(kc[q]/(f*n*e15[q]))), sel
    return float(kc.sum()/(f*n*e15.sum())), sel

def measure(G, ob, rng, nboot=400):
    tcs, vs, zs, nbad = [], [], [], 0
    for rep in ob['reps']:
        t, b, pz, a = G.replica(rep)
        tc, v, z, nb = extrema(t, b, pz, a)
        tcs.append(tc); vs.append(v); zs.append(z); nbad += nb
    v = np.concatenate(vs); z = np.concatenate(zs); n = len(v)
    ec = np.abs(v/z); plus = (z*v < 0)                    # curvature c has the sign of -v: z c > 0 iff z v < 0
    lost = ec < EPS5[-1]; el = ec[lost]; pl = plus[lost]
    ind = np.array([(el < e) for e in EPS5], dtype=float)  # (5, n_lost)
    out = {'n_extrema': n, 'n_extrema_per_replica': [len(x) for x in vs], 'n_bad_base_extrema': nbad,
           'counts': [int(x) for x in ind.sum(axis=1)], 'counts_plus': [int(x) for x in (ind*pl).sum(axis=1)],
           'counts_minus': [int(x) for x in (ind*~pl).sum(axis=1)], 't_top': float(max(x.max() for x in tcs))}
    w = rng.poisson(1.0, size=(nboot, len(el))).astype(float)
    for key, msk, ps in (('c', np.ones(len(el), dtype=bool), False), ('c_plus', pl, True), ('c_minus', ~pl, True)):
        kc = (ind*msk).sum(axis=1)
        c, sel = estimate(kc, n, ps)
        out[key] = c; out[key + '_how'] = sel[0]; out[key + '_eps_used'] = [e for e, q in zip(EPS5, sel[1]) if q]
        if c is None: out[key + '_se_ln'] = None; continue
        bs = np.array([estimate(k, n, ps, sel)[0] for k in (w*msk) @ ind.T])
        out[key + '_se_ln'] = float(np.std(np.log(np.maximum(bs, 1e-12))))
    out['c_per_eps'] = [float(k/(2*n*e**1.5)) for k, e in zip(out['counts'], EPS5)]
    return out

def ols(X, y):
    A = np.column_stack([np.ones(len(y))] + list(X)); co = np.linalg.lstsq(A, y, rcond=None)[0]
    r = y - A @ co; s2 = float(r @ r)/max(len(y) - A.shape[1], 1); se = np.sqrt(np.diag(s2*np.linalg.inv(A.T @ A)))
    return co, se, math.sqrt(s2)

def run(scratch, r206dir):
    t0 = time.time()
    th = json.load(open(os.path.join(DATA, 'r217_theory.json')))
    pred = {r['name']: r for r in th['objects']}
    G = Grids(scratch, r206dir); rng = np.random.default_rng(217)
    rows = []
    for ob in objects():
        m = measure(G, ob, rng); p = pred[ob['name']]
        row = {'name': ob['name'], 'kind': ob['kind'], 'q': ob['q'], 'k': ob['k'], 'D': ob['D'], **{x: p[x] for x in ('kappa', 'kappa1', 'l_mean', 'c_gen', 'c_pred', 'c_pred_H2')}, **m}
        if ob['kind'] == 'family': row.update({x: p[x] for x in ('r', 'share_minus', 'palm_c_plus', 'palm_c_minus')})
        rows.append(row)
        print('%-36s kappa %+.4f  pred %.3f  meas %s x/ %s  (%s; counts %s of %d; bad base extrema %d)%s' % (
            ob['name'], p['kappa'], p['c_pred'], '%.3f' % m['c'] if m['c'] else 'n/a', '%.3f' % math.exp(m['c_se_ln']) if m['c'] else 'n/a', m['c_how'], m['counts'], m['n_extrema'], m['n_bad_base_extrema'],
            '  c+ %s c- %s' % (m['c_plus'], m['c_minus']) if ob['kind'] == 'family' else ''), flush=True)
    res = {'rows': rows, 'rules': {}}
    R = res['rules']
    def sub(f): return [r for r in rows if f(r) and r['c'] is not None]
    def fit(rs, name):
        x = np.array([r['kappa'] for r in rs]); y = np.log([r['c']/r['c_gen'] for r in rs])
        co, se, sd = ols([x], y)
        d = {'n': len(rs), 'kappa_min': float(x.min()), 'kappa_max': float(x.max()), 'slope': float(co[1]), 'slope_se': float(se[1]), 'intercept': float(co[0]),
             'intercept_se': float(se[0]), 'resid_sd': sd, 'corr': float(np.corrcoef(x, y)[0, 1]), 'rms_law': float(np.sqrt(np.mean((y + 2.25*x)**2))),
             'rms_null': float(np.sqrt(np.mean((y - y.mean())**2)))}
        print('fit %-10s n %d kappa in [%+.3f, %+.3f]: slope %.3f +- %.3f  intercept %+.3f +- %.3f  resid sd %.3f  corr %.3f  rms about the law %.3f, about a constant %.3f' % (
            name, d['n'], d['kappa_min'], d['kappa_max'], d['slope'], d['slope_se'], d['intercept'], d['intercept_se'], sd, d['corr'], d['rms_law'], d['rms_null']))
        return d
    P = sub(lambda r: r['kind'] in ('family', 'shift'))
    res['excluded_insufficient'] = [r['name'] for r in rows if r['c'] is None]
    fP = fit(P, 'primary'); res['fit_primary'] = fP
    R['R1'] = bool(fP['n'] >= 8 and abs(fP['slope'] + 2.25) <= max(3*fP['slope_se'], 0.45))
    R['R2'] = bool(abs(fP['intercept']) <= max(3*fP['intercept_se'], 0.15))
    dev = np.array([abs(math.log(r['c']/r['c_pred'])) for r in P]); n15 = int(np.sum(dev <= math.log(1.5)))
    res['R3_within_1.5'] = [n15, len(P)]; R['R3'] = bool(n15 >= 0.75*len(P))
    R['R4'] = bool(fP['corr'] <= -0.8 and fP['rms_law'] < 0.6*fP['rms_null'])
    Pn = sub(lambda r: r['kind'] in ('family', 'shift') and r['q'] in (7, 13))
    fN = fit(Pn, 'q=7,13'); res['fit_new_moduli'] = fN
    R['R5'] = bool(fN['n'] >= 8 and abs(fN['slope'] + 2.25) <= max(3*fN['slope_se'], 0.5625) and abs(fN['intercept']) <= max(3*fN['intercept_se'], 0.2))
    res['fit_shifts_q5'] = fit(sub(lambda r: r['kind'] == 'shift' and r['q'] == 5), 'q=5 shifts')
    F = sub(lambda r: r['kind'] == 'family')
    lf = np.array([math.log(r['c']/r['c_pred']) for r in F]); sef = float(lf.std(ddof=1)/math.sqrt(len(lf))) if len(lf) > 1 else float('inf')
    res['R6'] = {'within_1.5': int(np.sum(np.abs(lf) <= math.log(1.5))), 'n': len(F), 'mean_ln': float(lf.mean()), 'se': sef}
    R['R6'] = bool(res['R6']['within_1.5'] >= 5 and abs(lf.mean()) <= max(3*sef, math.log(1.3)))
    byname = {(r['q'], r['k']): r for r in F}
    tw = []
    for a, b in (((13, 1), (13, 5)), ((13, 2), (13, 4)), ((7, 1), (7, 2))):
        if a in byname and b in byname:
            ra, rb = byname[a], byname[b]; d = math.log(ra['c']/rb['c']); se = math.hypot(ra['c_se_ln'], rb['c_se_ln'])
            tw.append({'pair': [a, b], 'ln_ratio': d, 'se': se, 'pass': bool(abs(d) <= max(3*se, math.log(1.25)))})
    res['R7'] = tw; R['R7'] = bool(len(tw) == 3 and all(x['pass'] for x in tw))
    A = sub(lambda r: r['kind'] == 'shift' and abs(r['kappa']) < 0.02)
    la = np.array([math.log(r['c']/r['c_gen']) for r in A]); sea = float(la.std(ddof=1)/math.sqrt(len(la)))
    res['R8'] = {'n': len(A), 'mean_ln': float(la.mean()), 'se': sea, 'values': [[r['name'], r['c']] for r in A]}
    R['R8'] = bool(abs(la.mean()) <= max(3*sea, 0.15))
    C = sub(lambda r: r['kind'] == 'control')
    lc = np.array([math.log(r['c']/r['c_gen']) for r in C]); sec = float(lc.std(ddof=1)/math.sqrt(len(lc))) if len(lc) > 1 else float('inf')
    res['R9'] = {'n': len(C), 'ln_ratios': lc.tolist(), 'mean_ln': float(lc.mean()), 'se': sec}
    R['R9'] = bool(len(C) == 3 and np.all(np.abs(lc) <= math.log(1.5)) and abs(lc.mean()) <= max(3*sec, 0.2))
    big = [r for r in F if r['r'] <= -0.2 and r['c_plus'] and r['c_minus']]; small = [r for r in F if abs(r['r']) < 0.1 and r['c_plus'] and r['c_minus']]
    sh = lambda r: r['c_minus']/(r['c_minus'] + r['c_plus'])
    res['R10'] = {'big': [[r['name'], r['r'], r['share_minus'], sh(r)] for r in big], 'small': [[r['name'], r['r'], r['share_minus'], sh(r)] for r in small]}
    R['R10'] = bool(len(big) == 3 and len(small) == 4 and all(r['c_minus'] > r['c_plus'] for r in big) and np.mean([sh(r) for r in big]) - np.mean([sh(r) for r in small]) >= 0.08)
    X = sub(lambda r: r['kind'] == 'cross')
    res['S1'] = [[r['name'], r['kappa'], r['c_pred'], r['c']] for r in X]
    R['S1'] = bool(sum(abs(math.log(r['c']/r['c_pred'])) <= math.log(1.5) for r in X) >= 3)
    x = np.array([r['kappa'] for r in P]); x1 = np.array([r['kappa1']/r['l_mean'] for r in P]); y = np.log([r['c']/r['c_gen'] for r in P])
    co, se, sd = ols([x, x1], y)
    res['S2'] = {'a': float(co[0]), 'b': float(co[1]), 'd': float(co[2]), 'se': se.tolist(), 'resid_sd': sd, 'corr_kappa_kappa1': float(np.corrcoef(x, x1)[0, 1]),
                 'rms_H1': float(np.sqrt(np.mean((y + 2.25*x)**2))), 'rms_H2': float(np.sqrt(np.mean((y + 2.25*x + 1.5*x1)**2)))}
    d, sed = co[2], se[2]
    res['S2']['verdict'] = 'H2 supported' if (abs(d + 1.5) <= max(2*sed, 0.5) and abs(d) > 2*sed) else ('H1 sufficient' if abs(d) <= 2*sed else 'neither')
    print('S2: ln(c/c_gen) = %.3f + %.3f kappa + %.3f kappa1/l  (se %.3f %.3f %.3f), resid sd %.3f; rms H1 %.3f H2 %.3f: %s' % (co[0], co[1], co[2], se[0], se[1], se[2], sd, res['S2']['rms_H1'], res['S2']['rms_H2'], res['S2']['verdict']))
    res['law_fails'] = bool(abs(fP['slope'] + 2.25) > max(3*fP['slope_se'], 0.5625) or not R['R3'])
    res['seconds'] = time.time() - t0
    json.dump(res, open(os.path.join(DATA, 'r217_run.json'), 'w'), indent=1)
    for k in ('R1', 'R2', 'R3', 'R4', 'R5', 'R6', 'R7', 'R8', 'R9', 'R10', 'S1'):
        print('%s %s' % (k, 'PASS' if R[k] else 'FAIL'))
    print('LAW', 'FAILS' if res['law_fails'] else 'STANDS (fail criterion not met)')
    for k in ('R3_within_1.5', 'R6', 'R7', 'R8', 'R9', 'R10', 'S1'): print(k, res[k])

# ------------------------------------------------------------------ validation on known objects (before the run)
def validate(scratch, r206dir):
    import mpmath as mp
    ok = True; out = {}
    def line(name, cond, txt):
        nonlocal ok
        ok = ok and bool(cond); print('%s %s  %s' % (name, 'PASS' if cond else 'FAIL', txt), flush=True)
    d = np.load(os.path.join(r206dir, 'grid_8000_0.025.npz')); t, z1, z2 = d['t'], d['z1'], d['z2']
    # V1: generalised code on mod 5 against the stored grid (1500 points over the whole range)
    idx = np.linspace(40, len(t) - 1, 1500).astype(int)
    zz = np.concatenate([Zvalues(t[idx[j:j+100]], 5, [1, 3]) for j in range(0, len(idx), 100)])
    s1 = np.sign(np.sum(zz[:, 0].real*z1[idx])); s2 = np.sign(np.sum(zz[:, 1].real*z2[idx]))
    e = max(np.abs(s1*zz[:, 0].real - z1[idx]).max(), np.abs(s2*zz[:, 1].real - z2[idx]).max()); im = np.abs(zz.imag).max()
    out['V1'] = {'max_diff': float(e), 'max_imag': float(im), 'signs': [float(s1), float(s2)]}
    line('V1', e < 1e-9 and im < 1e-9 and s1 == s2, 'mod 5 against the stored grid: max diff %.1e, max imaginary part %.1e, common sign %+d' % (e, im, s1))
    # V2: a dozen mpmath values for q = 7, 13
    mp.mp.dps = 25; worst = 0.0; nv = 0
    for q, ks, ts in ((7, [1, 2, 5], [3.7, 211.3]), (13, [1, 2, 3, 4, 5, 11], [5.1, 97.3, 1503.9][:2])):
        S = class_sums(0.5 + 1j*np.array(ts), q)
        for j, tt in enumerate(ts):
            for k in ks:
                ref = complex(L_mp(mp.mpc(0.5, tt), mp_chi(q, k))); mine = complex(S[j] @ chi_table(q, k))
                worst = max(worst, abs(ref - mine)); nv += 1
    zz = Zvalues(np.array([3.7, 211.3, 1503.9]), 13, complex_ks(13)); im13 = np.abs(zz.imag).max()
    zz = Zvalues(np.array([3.7, 211.3, 1503.9]), 7, complex_ks(7)); im7 = np.abs(zz.imag).max()
    out['V2'] = {'n': nv, 'max_diff': worst, 'max_imag_Z_q7': float(im7), 'max_imag_Z_q13': float(im13)}
    line('V2', worst < 1e-9 and im7 < 1e-9 and im13 < 1e-9 and nv >= 12, '%d values of L(1/2 + it, chi) mod 7, 13 against mpmath: max diff %.1e; Im Z: %.1e (q=7), %.1e (q=13)' % (nv, worst, im7, im13))
    # V3: Z_k(-t) = Z_{conj k}(t) for q = 13 (the family convention)
    a = Zvalues(np.array([-33.3]), 13, [1, 2])[0].real; b = Zvalues(np.array([33.3]), 13, [11, 10])[0].real
    line('V3', np.abs(a - b).max() < 1e-10, 'Z_k(-t) = Z_conj(t), q = 13, k = 1, 2: diff %.1e' % np.abs(a - b).max())
    # K1
    fm = family_model(5, 1, 14.0, 8000.0); gm = float(np.mean((z1*z2)[t >= 14]))
    out['K1'] = {'formula': fm['E_Z1Z2'], 'grid': gm}
    line('K1', abs(fm['E_Z1Z2'] - 0.732255) < 1e-6 and abs(gm - 0.732255) < 0.01, 'E[Z1 Z2]: formula %.6f, grid mean %.4f (0.732255)' % (fm['E_Z1Z2'], gm))
    # K2: Davenport-Heilbronn zero by Newton with the generalised code
    om = np.sqrt(root_number(5, 1)); c1, c3 = chi_table(5, 1), chi_table(5, 3)
    def F(sv):
        S = class_sums(np.array([sv]), 5)[0]; return (S @ c1)/om + (S @ c3)*om
    sv = 0.8 + 85.7j
    for _ in range(30):
        f = F(sv); sv = sv - f/((F(sv + 1e-6) - f)/1e-6)
    out['K2'] = [sv.real, sv.imag]
    line('K2', abs(sv - (0.8085171825 + 85.6993484854j)) < 1e-8, 'Davenport-Heilbronn zero %.10f + %.10f i (0.8085171825 + 85.6993484854 i)' % (sv.real, sv.imag))
    # K5: round 214's constants on the mod-5 family and the control shift 137.5 (old objects)
    G = Grids(scratch, r206dir); rng = np.random.default_rng(1)
    fam = measure(G, {'reps': [(5, 1, 5, 3, 0.0), (5, 3, 5, 1, 0.0)]}, rng)
    cp = float(np.median([k/(fam['n_extrema']*e**1.5) for k, e in zip(fam['counts_plus'], EPS5)])); cm = float(np.median([k/(fam['n_extrema']*e**1.5) for k, e in zip(fam['counts_minus'], EPS5)]))
    ctl = measure(G, {'reps': [(5, 1, 5, 1, 137.5)]}, rng)
    cc = float(np.median(ctl['c_per_eps']))
    out['K5'] = {'c_plus': cp, 'c_minus': cm, 'control': cc, 'n_extrema': fam['n_extrema'], 'family_c_rule': fam['c'], 'family_se_ln': fam['c_se_ln'], 'control_c_rule': ctl['c'], 'control_se_ln': ctl['c_se_ln']}
    line('K5', abs(cp/0.46746 - 1) < 0.02 and abs(cm/2.27482 - 1) < 0.02 and abs(cc/0.33928 - 1) < 0.02,
         'round 214: c+ %.4f (0.4675), c- %.4f (2.2748), control 137.5 %.4f (0.3393); %d extrema; with this round\'s rule: family mean %.3f x/ %.3f, control %.3f x/ %.3f' % (
             cp, cm, cc, fam['n_extrema'], fam['c'], math.exp(fam['c_se_ln']), ctl['c'], math.exp(ctl['c_se_ln'])))
    # K6: kappa
    th = json.load(open(os.path.join(DATA, 'r217_theory.json')))
    line('K6', th['max_abs_primesum_minus_r214'] < 1e-12 and th['max_abs_closed_minus_r214'] < 2e-3, 'kappa: prime sum against round 214 %.1e, closed form against round 214 %.1e' % (
        th['max_abs_primesum_minus_r214'], th['max_abs_closed_minus_r214']))
    json.dump(out, open(os.path.join(DATA, 'r217_validate.json'), 'w'), indent=1)
    print('VALIDATION', 'PASS' if ok else 'FAIL')
    if not ok: sys.exit(1)

if __name__ == '__main__':
    if len(sys.argv) < 2: usage('missing mode')
    mode = sys.argv[1]
    if mode == 'theory': theory()
    elif mode == 'validate':
        if len(sys.argv) < 4: usage('validate needs <scratch> <r206dir>')
        validate(sys.argv[2], sys.argv[3])
    elif mode == 'grid':
        if len(sys.argv) < 5: usage('grid needs <scratch> <q> <T>')
        q, T = int(sys.argv[3]), int(sys.argv[4])
        if q not in (7, 13) or T != TMAX[q]: usage('registered grids: q = 7 with T = %d, q = 13 with T = %d' % (TMAX[7], TMAX[13]))
        t0 = time.time(); t, Z, im = grid(sys.argv[2], q, T, build=True)
        print('grid q = %d to %d: %d points, characters %s, max imaginary part %.2e, %.0f s' % (q, T, len(t), sorted(Z), im, time.time() - t0))
    elif mode == 'run':
        if len(sys.argv) < 4: usage('run needs <scratch> <r206dir>')
        run(sys.argv[2], sys.argv[3])
    else: usage('unknown mode %r' % mode)
