"""Round 200 (preregister/round200.txt): Lemke Oliver-Soundararajan's second-order constant c_2(q;(a,b))
for consecutive primes from the Lambert/Hurwitz machinery of rounds 194-195 (consec/LAMBERT_22DEC.md).

Two independent expressions of the constant term S_0^c(q, v) of S_0(q, v; H) = sum_{h = v (q)} S_{q,0}({0,h}) e^{-h/H}:
  ours:  S_0^c(q, v) = (phi(q)/q) K^{(q)}(q, v) - B_q(v), K^{(q)} = the G = 1 (q odd) / G = 2 (q even) piece of the
         round-195 theorem divided by kappa_q  (section 6 of LAMBERT_22DEC.md / LOS_CONSTANTS_22DEC.md);
  LOS:   their Proposition (arXiv 1603.03720), with L(0, chi) L(1, chi) A_{q, chi}.
c_2(q; (a, b)) from either through LOS (2.20), and LOS's closed form (2.23) = eqn c2_final, coded separately.
Also the finite-x evaluation of the pair-truncated heuristic (LOS (2.9)-(2.15), 'model ii'), its Gaussian
completion ('model ii-prime') and the unconditioned control ('model iii').  Characters as in r195.py."""
import math, cmath
import numpy as np
import mpmath as mp
from sympy import factorint, totient, primerange, primitive_root

mp.mp.dps = 30
C2 = mp.mpf('0.6601618158468695739278121100145557784326233602847334133194484233354056423')
GAMMA = mp.euler
PMAX = 200_000
PLIST = np.array(list(primerange(3, PMAX)), dtype=np.int64)

# ---------------------------------------------------------------- characters mod m (CRT), from r195.py
def chars_mod(q):
    if q == 1:
        return [np.ones(1, complex)]
    f = factorint(q); comps = []
    for p, k in f.items():
        pk = p ** k
        if p == 2 and k >= 3:
            ind = {}
            for s in (0, 1):
                x = (-1) ** s % pk
                for t in range(2 ** (k - 2)):
                    ind[x] = (s, t); x = x * 5 % pk
            comps.append((pk, [lambda a, s=s, t=t, pk=pk, k=k, ind=ind: (lambda st: cmath.exp(2j * math.pi * (s * st[0] / 2 + t * st[1] / 2 ** (k - 2))))(ind[a % pk])
                               for s in range(2) for t in range(2 ** (k - 2))]))
        else:
            g = primitive_root(pk) if pk > 2 else 1
            phi = int(totient(pk)); ind = {}; x = 1
            for j in range(phi):
                ind[x] = j; x = x * g % pk
            comps.append((pk, [lambda a, j=j, phi=phi, pk=pk, ind=ind: cmath.exp(2j * math.pi * j * ind[a % pk] / phi) for j in range(phi)]))
    chis = [lambda a: 1.0]
    for pk, lst in comps:
        chis = [lambda a, c=c, l=l: c(a) * l(a) for c in chis for l in lst]
    out = []
    for chi in chis:
        arr = np.array([chi(a) if math.gcd(a, q) == 1 else 0.0 for a in range(q)], complex)
        out.append(arr)
    return out

def is_principal(chi, m):
    return all(abs(chi[a] - 1) < 1e-9 for a in range(m) if math.gcd(a, m) == 1)

def is_odd(chi, m):
    return abs(chi[(m - 1) % m] + 1) < 1e-9

def mpc_of(z):
    return mp.mpc(z.real, z.imag)

def chi_sq(chi, m):
    return np.array([chi[a] ** 2 for a in range(m)], complex)

# ---------------------------------------------------------------- L-values (mpmath, Hurwitz), any character mod m
def Lval(s, chi, m):
    """L(s, chi) = m^{-s} sum_a chi(a) zeta(s, a/m); valid for every chi mod m (imprimitive, principal) at s != 1."""
    if m == 1:
        return mp.zeta(s)
    return mp.mpf(m) ** (-s) * mp.fsum(mpc_of(chi[a]) * mp.zeta(s, mp.mpf(a) / m) for a in range(1, m + 1) if chi[a % m] != 0)

def L1(chi, m):
    """L(1, chi) = -(1/m) sum_a chi(a) digamma(a/m) for non-principal chi mod m."""
    return -mp.fsum(mpc_of(chi[a]) * mp.digamma(mp.mpf(a) / m) for a in range(1, m) if chi[a] != 0) / m

def L0(chi, m):
    """L(0, chi) = -(1/m) sum_{a=1}^m chi(a) a for non-principal chi mod m."""
    return -mp.fsum(mpc_of(chi[a % m]) * a for a in range(1, m + 1) if chi[a % m] != 0) / m

def euler_prod_f(chi, m, N):
    """prod_{p not | N} f_chi(p), f = 1 + (2 chi(p) - chi(p)^2)/(p (p-2)) = (1 + chi/(p-2)) (1 - chi/p), chi mod m, m | N,
    2 | N.  Accelerated with L(2,.), L(3,.) of chi and chi^2 (Euler factors at p | N removed); tail O(p^-4)."""
    chi2 = chi_sq(chi, m)
    def Lrem(s, ch):
        v = Lval(s, ch, m)
        for p in factorint(N):
            if m % p != 0:
                v *= (1 - mpc_of(ch[p % m]) * mp.mpf(p) ** (-s))
        return v
    pref = Lrem(2, chi) ** 2 / Lrem(2, chi2) * Lrem(3, chi) ** 4 / Lrem(3, chi2) ** 2
    mask = np.ones(len(PLIST), bool)
    for p in factorint(N):
        mask &= (PLIST % p != 0)
    ps = PLIST[mask].astype(float); c = chi[PLIST[mask] % m]; c2 = c * c
    terms = (1 + (2 * c - c2) / (ps * (ps - 2))) * (1 - c / ps ** 2) ** 2 / (1 - c2 / ps ** 2) * (1 - c / ps ** 3) ** 4 / (1 - c2 / ps ** 3) ** 2
    lp = np.sum(np.log(terms))
    return pref * mp.exp(mpc_of(complex(lp)))

# ---------------------------------------------------------------- our side: restricted Lambert constant K^{(q)}(q, r)
def units(m):
    return [u for u in range(m) if math.gcd(u, m) == 1] if m > 1 else [0]

def I_theta(theta):
    return mp.loggamma(theta) - mp.log(2 * mp.pi) / 2 - GAMMA * (mp.mpf(1) / 2 - theta)

def B_chi(chi, qp, q):
    """B_chi = sum_{e2 odd squarefree, (e2, q) = 1} 2 C2 g(e2) chi(e2), chi non-principal mod q' (q' | q):
    2 C2 L(1, chi) prod_{p | 2q, p not | q'} (1 - chi(p)/p) prod_{p not | 2q} f_chi(p)."""
    extra = mp.mpf(1)
    for p in factorint(2 * q):
        if qp % p != 0:
            extra *= (1 - mpc_of(chi[p % qp]) / p)
    return 2 * C2 * L1(chi, qp) * extra * euler_prod_f(chi, qp, 2 * q)

def K_restricted(q, r, lam):
    """K^{(q)}(q, r): constant of sum_{h = r (q)} S^{(q)}(h) e^{-h/lam}, S^{(q)} = singular series with the primes of q
    removed (= S(h) prod_{p | q, p > 2, p not | h} (p-1)/(p-2)).  Round-195 theorem restricted to G = 1 (q odd) or
    G = 2 (q even), divided by kappa_q.  The main term is lam/phi(q) for every r.  Returns an mpmath number
    (lam enters only through the r = 0 class: -(1/2) ln lam)."""
    f = factorint(q)
    kappa = mp.fprod((mp.mpf(p) - 2) / (p - 1) for p in f if p > 2)
    Cq = kappa * (GAMMA + mp.log(2) + mp.fsum(mp.log(p) / (p - 1) for p in f if p > 2))
    G = 1 if q % 2 else 2
    qp = q // G
    if r % G: return mp.mpf(0)
    rho = (r // G) % qp
    M = G * qp * (2 if G == 1 else 1)
    chis = chars_mod(qp); phi = len(chis)
    Bs = [None if is_principal(chi, qp) else B_chi(chi, qp, q) for chi in chis]
    K = mp.mpf(0)
    for u in units(qp):
        if qp == 1:
            theta = mp.mpf(1); uu = 0
        else:
            m0 = (rho * pow(u, -1, qp)) % qp
            theta = mp.mpf(m0 if m0 else qp) / qp; uu = u
        Cu = Cq
        for chi, B in zip(chis, Bs):
            if B is None: continue
            Cu += mp.re(mp.conj(mpc_of(chi[uu])) * (mpc_of(chi[2 % qp]) if G == 1 else 1) * B)
        Cu /= phi
        K += (mp.mpf(1) / 2 - theta) * ((kappa / phi) * mp.log(mp.mpf(lam) / M) + Cu) + (kappa / phi) * I_theta(theta)
    return K / kappa

def Bq(q, v):
    v = v % q
    if v == 0: v = q
    return mp.mpf(1) / 2 - mp.mpf(v) / q

def S0c_ours(q, v, lam=mp.e):
    """S_0^c(q, v) from the Lambert side: (phi/q) K^{(q)}(q, v) - B_q(v); for v = 0 the -(phi/2q) ln H is removed
    (evaluate K at lam = H and add (phi/2q) ln H: the result is independent of H)."""
    phi = int(totient(q))
    val = mp.mpf(phi) / q * K_restricted(q, v, lam) - Bq(q, v)
    if v % q == 0:
        val += mp.mpf(phi) / (2 * q) * mp.log(lam)
    return val

# ---------------------------------------------------------------- LOS side (their Proposition and (2.23))
def A_q_chi(chi, m, q):
    """A_{q,chi} = prod_{p | q} (1 - chi(p)/p) prod_{p not | q} (1 - (1 - chi(p))^2/(p-1)^2), chi mod m, m | q.
    For p not | 2q: 1 - (1-chi)^2/(p-1)^2 = (1 - 1/(p-1)^2) f_chi(p); the p = 2 factor (q odd) is 1 - (1 - chi(2))^2."""
    val = mp.mpf(1)
    for p in factorint(q):
        val *= (1 - mpc_of(chi[p % m]) / p)
    if q % 2:
        val *= (1 - (1 - mpc_of(chi[2 % m])) ** 2)
    C2q = C2 / mp.fprod(1 - mp.mpf(1) / (p - 1) ** 2 for p in factorint(q) if p > 2)
    return val * C2q * euler_prod_f(chi, m, 2 * q)

def C_q_chi(chi, m, q):
    return L0(chi, m) * L1(chi, m) * A_q_chi(chi, m, q)

def S0c_los(q, v):
    phi = int(totient(q)); v %= q
    if v == 0:
        return mp.mpf(phi) / (2 * q) * mp.log(mp.mpf(q) / (2 * mp.pi)) - mp.mpf(phi) / (2 * q) * mp.fsum(mp.log(p) / (p - 1) for p in factorint(q)) + mp.mpf(1) / 2
    d = math.gcd(v, q); m = q // d
    Lam = mp.log(list(factorint(m))[0]) if len(factorint(m)) == 1 else mp.mpf(0)
    val = -mp.mpf(phi) / (2 * q) * Lam / int(totient(m)) - Bq(q, v)
    s = mp.mpf(0)
    for chi in chars_mod(m):
        if is_principal(chi, m): continue
        s += mp.conj(mpc_of(chi[(v // d) % m])) * C_q_chi(chi, m, q)
    return val + mp.re(s) / int(totient(m))

def eps_q(q, a, b):
    """#{0 < t < h : (t + a, q) = 1} - phi(q) h / q for h = b - a mod q (independent of the lift)."""
    h = (b - a) % q + q
    return sum(1 for t in range(1, h) if math.gcd(t + a, q) == 1) - mp.mpf(int(totient(q))) * h / q

def c1_los(q, a, b):
    phi = int(totient(q))
    return mp.mpf(phi) / 2 * (mp.mpf(1) / phi - (1 if (a - b) % q == 0 else 0))

def c2_from_S0c(q, a, b, S0c):
    """LOS (2.20): c_2/q = -eps/phi + S0c(b-a) + B_q(b-a) - 1/(2 phi) - (1/phi) sum_{(v+a,q)=1} S0c(v)
    - (1/phi) sum_{(v-b,q)=1} S0c(v) + (1/phi^2) sum_{v1,v2 units} S0c(v2-v1)."""
    phi = int(totient(q)); U = units(q)
    val = -eps_q(q, a, b) / phi + S0c(q, (b - a) % q) + Bq(q, b - a) - mp.mpf(1) / (2 * phi)
    val -= mp.fsum(S0c(q, v) for v in range(q) if math.gcd(v + a, q) == 1) / phi
    val -= mp.fsum(S0c(q, v) for v in range(q) if math.gcd(v - b, q) == 1) / phi
    val += mp.fsum(S0c(q, (v2 - v1) % q) for v1 in U for v2 in U) / phi ** 2
    return q * val

def c2_los_closed(q, a, b):
    """LOS eqn c2_final: c_2 = (1/2) ln 2pi + q S0c(q, b-a) + q B_q(b-a)
    - (q0/phi(q0)) sum_{d | q0} (mu(d)/phi(d)) sum_{chi mod d} C_{q0,chi} (chibar(b) - chibar(a)), q0 the odd part of q."""
    q0 = q
    while q0 % 2 == 0: q0 //= 2
    val = mp.log(2 * mp.pi) / 2 + q * S0c_los(q, b - a) + q * Bq(q, b - a)
    s = mp.mpf(0)
    for d in range(1, q0 + 1):
        if q0 % d: continue
        fd = factorint(d)
        if any(k > 1 for k in fd.values()): continue
        mu = (-1) ** len(fd)
        for chi in chars_mod(d):
            if is_principal(chi, d): continue          # C_{q0,chi} = 0 for principal chi (L(0,chi0) = 0 for d > 1)
            s += mp.mpf(mu) / int(totient(d)) * C_q_chi(chi, d, q0) * (mp.conj(mpc_of(chi[b % d])) - mp.conj(mpc_of(chi[a % d])))
    return val - mp.mpf(q0) / int(totient(q0)) * mp.re(s)

# ---------------------------------------------------------------- singular series S_q({0,h}) on h <= HMAX (plain sieve)
def Sq_table(q, HMAX):
    """S_q({0,h}) = prod_{p not | q} (1 - nu_p(h)/p)(1 - 1/p)^{-2}, h = 1..HMAX (index h); nu_p = 1 if p | h else 2."""
    f = factorint(q)
    base = float(C2 / mp.fprod(1 - mp.mpf(1) / (p - 1) ** 2 for p in f if p > 2))
    S = np.full(HMAX + 1, base); S[0] = 0.0
    if q % 2:                           # p = 2 not dividing q: factor 2 for even h, 0 for odd h
        S[1::2] = 0.0; S[2::2] *= 2.0
    sieve = np.ones(HMAX + 1, bool); sieve[:2] = False
    for i in range(2, int(HMAX ** 0.5) + 1):
        if sieve[i]: sieve[i * i::i] = False
    for p in np.nonzero(sieve)[0]:
        if p == 2 or q % int(p) == 0: continue
        S[p::p] *= (p - 1) / (p - 2)
    return S

def S_table(HMAX):
    """plain S(h) = 2 C2 prod_{p | h, p > 2} (p-1)/(p-2) for even h, 0 for odd h."""
    return Sq_table(1, HMAX)

def S0_direct(q, v, H, HMAX=None):
    """S_0(q, v; H) = sum_{h = v (q)} (S_q({0,h}) - 1) e^{-h/H} by direct summation (h <= HMAX)."""
    HMAX = HMAX or int(60 * H) + q
    S = Sq_table(q, HMAX); h = np.arange(HMAX + 1)
    sel = (h % q == v % q) & (h > 0)
    return float(np.sum((S[sel] - 1.0) * np.exp(-h[sel] / H)))

# ---------------------------------------------------------------- finite-x models
class PairModel:
    """LOS's pair-truncated heuristic (2.9)-(2.15) evaluated exactly at finite y, for (a, b) units mod q.
    density(h; y) = rho^2 alpha^{n_h} [1 + L(h)] (model ii) or rho^2 alpha^{n_h} [1 + S_{q,0}(h) + z P1] exp(z^2 P2) (model ii'),
    L(h) = S_{q,0}(h) + z P1(h) + z^2 P2(h), z = -rho/alpha, rho = q/(phi ln y), alpha = 1 - rho,
    n_h = #{0<t<h: (t+a,q)=1}, P1 = sum_t U_a(t)[S_{q,0}(t) + S_{q,0}(h-t)], P2 = sum_{t1<t2} U_a U_a S_{q,0}(t2-t1)."""
    def __init__(self, q, HMAX):
        self.q = q; self.HMAX = HMAX; self.phi = int(totient(q)); self.U = units(q)
        S = Sq_table(q, HMAX); self.S0 = S - 1.0; self.S0[0] = 0.0
        self.h = np.arange(HMAX + 1)
        self.pre = {}
        for a in self.U:
            Ua = np.array([1.0 if (t > 0 and math.gcd(t + a, q) == 1) else 0.0 for t in range(HMAX + 1)])
            n = np.cumsum(Ua); n_h = np.concatenate(([0.0], n[:-1]))             # #{0 < t < h}
            cs = np.cumsum(Ua * self.S0); cum1 = np.concatenate(([0.0], cs[:-1]))  # sum_{t<h} U S0(t)
            conv = np.convolve(Ua, self.S0)[:HMAX + 1]                             # sum_{t<h} U(t) S0(h-t)  (t <= h, S0(0)=0)
            P1 = cum1 + conv
            inner = Ua * conv                                                      # U(t2) sum_{t1<t2} U(t1) S0(t2-t1)
            P2 = np.concatenate(([0.0], np.cumsum(inner)[:-1]))                    # sum_{t2<h}
            self.pre[a] = (n_h, P1, P2)
    def densities(self, lny, exponentiate):
        """returns dict (a,b) -> sum_h density(h; y) (without the 1/q), vectorised over an array lny."""
        lny = np.atleast_1d(np.asarray(lny, float))
        rho = self.q / (self.phi * lny); alpha = 1 - rho; z = -rho / alpha
        out = {}
        for a in self.U:
            n_h, P1, P2 = self.pre[a]
            for b in self.U:
                sel = (self.h % self.q == (b - a) % self.q) & (self.h > 0)
                L = self.S0[sel][None, :] + z[:, None] * P1[sel][None, :] + (z ** 2)[:, None] * P2[sel][None, :]
                w = np.exp(n_h[sel][None, :] * np.log(alpha)[:, None])
                if exponentiate:   # Gaussian completion of the interior pair term only; endpoint terms stay linear
                    L = (1 + self.S0[sel][None, :] + z[:, None] * P1[sel][None, :]) * np.exp((z ** 2)[:, None] * P2[sel][None, :])
                else:
                    L = 1 + L
                dens = rho[:, None] ** 2 * w * L
                out[(a, b)] = dens.sum(1)
        return out

def control_densities(q, lny, HMAX):
    """model iii: Z_{b-a}(q; ln y) = sum_{h = b-a (q)} S(h) e^{-h/ln y}, plain S (unconditioned), weight 1/ln^2 y."""
    S = S_table(HMAX); h = np.arange(HMAX + 1); lny = np.atleast_1d(np.asarray(lny, float)); out = {}
    for a in units(q):
        for b in units(q):
            sel = (h % q == (b - a) % q) & (h > 0)
            out[(a, b)] = (S[sel][None, :] * np.exp(-h[sel][None, :] / lny[:, None])).sum(1) / lny ** 2
    return out
