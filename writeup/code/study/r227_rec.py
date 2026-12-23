#!/usr/bin/env python3
"""Round 227: reconstruction of an L-function of degree 1 or 2 from its zeros alone.

Usage:
  python3 r227_rec.py rec <zero file> <out.json> [Tcut]

The zero file: one ordinate per line; a line "# T <height>" gives the height of the list.
A list with only gamma >= 0 is read as symmetric (zeros at +-gamma); gamma = 0 is repeated
once per order of the central zero.  A list with negative ordinates is read as complete.
This file imports numpy and scipy only.  It never opens a key file and never calls PARI.

Conventions (analytic normalisation, critical line Re s = 1/2):
  -L'/L(s) = sum Lambda_f(n) n^-s,  x_n = Lambda_f(n)/sqrt(n).
  F(u) = sum over zeros of exp(-gamma^2/(2 sigma^2)) exp(i gamma u),  sigma = T/c.
  Explicit formula (Gaussian test function, exact for the full list of zeros):
     F(u) = P(u) + Sm(u) - sum_n [x_n kappa(u - ln n) + conj(x_n) kappa(u + ln n)],
     kappa(t) = sigma/sqrt(2 pi) exp(-sigma^2 t^2/2),
     Sm(u) = (1/pi) int_0^inf exp(-r^2/(2 sigma^2)) cos(ru) [ln Q + PhiG(r)] dr,
     degree 1, parity a:  ln Q = ln q, PhiG = -ln pi + Re psi((1/2 + a + ir)/2),
     degree 2, weight k:  ln Q = ln N, PhiG = -2 ln 2pi + 2 Re psi(k/2 + ir),
     P(u) = 2 exp(1/(8 sigma^2)) cosh(u/2) for zeta (pole), else 0.
"""
import sys, json, math
import numpy as np
from scipy.special import digamma, sici
from scipy.linalg import solve_triangular

PI = math.pi
C_STRUCT = 6.0      # Gaussian cut for the structure step
C_DEC = 6.0         # Gaussian cut for the deconvolution
ETA_SCALE = 1.0     # noise sd = ETA_SCALE x (rms truncation residual in the prime-free window)
Z_CLAIM = 5.0       # a coefficient is claimed when its rounding is unique within Z_CLAIM sd
CLASSES = [('zeta', 0)] + [('d1', 0), ('d1', 1)] + [('d2', k) for k in (2, 4, 6, 8, 10, 12, 14, 16)]


def load_list(path, Tcut=None):
    T = None; g = []
    for line in open(path):
        s = line.strip()
        if not s:
            continue
        if s.startswith('#'):
            w = s[1:].split()
            if len(w) == 2 and w[0] == 'T':
                T = float(w[1])
            continue
        g.append(float(s))
    if T is None:
        raise SystemExit('zero file without "# T <height>" line')
    g = np.array(g)
    if Tcut is not None:
        T = float(Tcut)
    g = g[np.abs(g) <= T]
    signed = bool(np.any(g < 0))
    r0 = int(np.sum(g == 0))
    return dict(T=T, signed=signed, r0=r0, g=np.sort(g[g != 0]))


def F_of_u(L, u, sigma):
    """sum over all zeros of k(gamma) exp(i gamma u); real for a symmetric list."""
    g = L['g']; w = np.exp(-g * g / (2 * sigma * sigma))
    out = np.zeros(len(u), dtype=complex if L['signed'] else float)
    for i in range(0, len(u), 500):
        ph = np.outer(u[i:i + 500], g)
        if L['signed']:
            out[i:i + 500] = np.exp(1j * ph) @ w
        else:
            out[i:i + 500] = 2 * (np.cos(ph) @ w)
    return out + L['r0']


def PhiG(r, cls):
    kind, par = cls
    if kind == 'd2':
        return -2 * math.log(2 * PI) + 2 * digamma(par / 2 + 1j * r).real
    return -math.log(PI) + digamma((0.5 + par + 1j * r) / 2).real


def kappa(t, sigma):
    return sigma / math.sqrt(2 * PI) * np.exp(-0.5 * (sigma * t) ** 2)


def gamma_part(u, sigma, cls, dr=0.05):
    """(1/pi) int_0^inf k(r) cos(ru) PhiG(r) dr by the trapezoid rule (integrand analytic, Gaussian decay)."""
    r = np.arange(0, 8.5 * sigma, dr)
    w = np.exp(-r * r / (2 * sigma * sigma)) * PhiG(r, cls) * dr / PI
    w[0] *= 0.5
    out = np.empty(len(u))
    for i in range(0, len(u), 100):
        out[i:i + 100] = np.cos(np.outer(u[i:i + 100], r)) @ w
    return out


def pole_part(u, sigma, cls):
    if cls[0] == 'zeta':
        return 2 * math.exp(1 / (8 * sigma * sigma)) * np.cosh(u / 2)
    return np.zeros(len(u))


def structure(L):
    """Class (pole, degree, gamma factor) and conductor from the prime-free window 0 <= u <= ln 2 - 6/sigma."""
    sigma = L['T'] / C_STRUCT
    u1 = math.log(2) - 6 / sigma
    if u1 < 3 / sigma:
        raise SystemExit('T too small for the structure step')
    u = np.arange(0, u1, 0.25 / sigma)
    F = F_of_u(L, u, sigma).real
    kap = kappa(u, sigma)
    res = []
    for cls in CLASSES:
        y = F - pole_part(u, sigma, cls) - gamma_part(u, sigma, cls)
        lnQ = float(kap @ y / (kap @ kap))
        rms = float(np.sqrt(np.mean((y - lnQ * kap) ** 2)) / kap[0])
        res.append(dict(cls=list(cls), lnQ=lnQ, Q=math.exp(lnQ), rms=rms))
    res.sort(key=lambda d: d['rms'])
    return res


def counting_fit(L):
    """Second route: N(t) = d (t/2pi) ln(t/2pi e) + (t/2pi) ln Q + c0, least squares on a grid in t."""
    g = np.sort(np.abs(L['g'])); T = L['T']
    t = np.linspace(T * 0.02, T, 6000)
    Nt = np.searchsorted(g, t, side='right').astype(float)
    if L['signed']:
        Nt /= 2                      # mean of the two sides
    B = np.stack([t / (2 * PI) * np.log(t / (2 * PI * math.e)), t / (2 * PI), np.ones_like(t)], axis=1)
    co = np.linalg.lstsq(B, Nt, rcond=None)[0]
    # with the degree fixed to the nearest integer
    d = max(1, round(co[0]))
    co2 = np.linalg.lstsq(B[:, 1:], Nt - d * B[:, 0], rcond=None)[0]
    return dict(d_free=float(co[0]), lnQ_free=float(co[1]), c0_free=float(co[2]),
                d_round=int(d), lnQ=float(co2[0]), c0=float(co2[1]))


def prime_powers(M):
    sieve = np.ones(M + 1, dtype=bool); sieve[:2] = False
    for i in range(2, int(M ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = False
    out = []
    for p in np.nonzero(sieve)[0]:
        q = int(p); k = 1
        while q <= M:
            out.append((q, int(p), k)); q *= int(p); k += 1
    out.sort()
    return out


def allowed_values(cls, signed, Q, p):
    """Degree 1: the values chi(p) can take."""
    q = int(round(Q))
    if not signed:
        vals = [1.0 + 0j, -1.0 + 0j]
    else:
        n = 1
        # order of chi divides phi(q)
        phi = q
        m = q; f = 2
        while f * f <= m:
            if m % f == 0:
                phi -= phi // f
                while m % f == 0:
                    m //= f
            f += 1
        if m > 1:
            phi -= phi // m
        n = max(phi, 1)
        vals = [complex(math.cos(2 * PI * j / n), math.sin(2 * PI * j / n)) for j in range(n)]
    if q > 1 and q % p == 0:
        vals = vals + [0j]
    return vals


def power_value(cls, Nint, p, k, coef):
    """x_{p^k} = Lambda_f(p^k)/p^(k/2) from the rounded coefficient of p."""
    lp = math.log(p)
    if cls[0] == 'd2':
        w = cls[1]
        a = coef / p ** ((w - 1) / 2)             # analytic a_p
        if Nint % p == 0:
            return a ** k * lp / p ** (k / 2)
        t0, t1 = 2.0, a
        for _ in range(k - 1):
            t0, t1 = t1, a * t1 - t0
        return t1 * lp / p ** (k / 2)
    return coef ** k * lp / p ** (k / 2)


def deconvolve(L, cls, Nint, Mext=None, c=C_DEC, zc=Z_CLAIM, maxround=80, eta_scale=ETA_SCALE):
    """Bayesian linear deconvolution of the prime side, then rounding and peeling."""
    T = L['T']; sigma = T / c
    if Mext is None:
        Mext = int(13 * T)
    pp = prime_powers(Mext)
    lnm = np.array([math.log(m) for m, _, _ in pp])
    u = np.arange(0.40, math.log(Mext) - 5 / sigma, 0.5 / sigma)
    F = F_of_u(L, u, sigma)
    sm = math.log(Nint) * kappa(u, sigma) + gamma_part(u, sigma, cls) + pole_part(u, sigma, cls)
    y = sm - F                                    # = sum_m x_m kappa(u - ln m) + noise
    A = kappa(u[:, None] - lnm[None, :], sigma)
    nm = len(pp)
    # prior standard deviations of x_m
    ps = np.array([math.log(p) / p ** (k / 2) * (1.0 if k == 1 else 1.5) for _, p, k in pp])
    if cls[0] == 'd2':
        ps = ps * 1.0
    known = np.zeros(nm, dtype=bool); xk = np.zeros(nm, dtype=complex)
    idx = {m: i for i, (m, _, _) in enumerate(pp)}
    kap0 = sigma / math.sqrt(2 * PI)
    # noise level: the truncation residual in the prime-free window at this sigma (no fit involved)
    uw = np.arange(6 / sigma, math.log(2) - 6 / sigma, 0.5 / sigma)
    if len(uw) < 8:
        raise SystemExit(f'T = {T} too small: no prime-free window at c = {c} (need T > {12 * c / math.log(2):.0f})')
    rw = F_of_u(L, uw, sigma).real - (math.log(Nint) * kappa(uw, sigma) + gamma_part(uw, sigma, cls)
                                      + pole_part(uw, sigma, cls))
    eta = eta_scale * float(np.sqrt(np.mean(rw ** 2)))

    def solve(eta):
        fr = ~known
        yy = y - A[:, known] @ xk[known]
        B = A[:, fr] * (ps[fr] / eta)[None, :]
        nf = B.shape[1]
        rhs = (yy / eta)
        cols = [rhs.real, rhs.imag] if np.iscomplexobj(rhs) else [rhs]
        Maug = np.zeros((B.shape[0] + nf, nf + len(cols)))
        Maug[:B.shape[0], :nf] = B
        Maug[B.shape[0]:, :nf] = np.eye(nf)
        for j, col in enumerate(cols):
            Maug[:B.shape[0], nf + j] = col
        del B
        Rf = np.linalg.qr(Maug, mode='r')              # ridge least squares by QR of [B; I]
        del Maug
        R11 = Rf[:nf, :nf]
        zz = solve_triangular(R11, Rf[:nf, nf:])
        z = zz[:, 0] + 1j * zz[:, 1] if len(cols) == 2 else zz[:, 0]
        Rinv = solve_triangular(R11, np.eye(nf))
        var = np.sum(Rinv ** 2, axis=1)
        del Rinv, Rf
        xfull = xk.copy(); xfull[fr] = z * ps[fr]
        resid = y - A @ xfull
        sd = np.zeros(nm); sd[fr] = np.sqrt(var) * ps[fr]
        return xfull, sd, float(np.sqrt(np.mean(np.abs(resid) ** 2)))

    x, sd, rr = solve(eta)
    first = dict(x=x.copy(), sd=sd.copy(), eta=eta, res=rr)
    claims = {}; flags = []
    w = cls[1] if cls[0] == 'd2' else None
    for rnd in range(maxround):
        new = 0
        for i, (m, p, k) in enumerate(pp):
            if k != 1 or known[i]:
                continue
            lp = math.log(p)
            if cls[0] == 'd2':
                sc = p ** (w / 2) / lp
                Aest = x[i].real * sc; sA = sd[i] * sc
                rA = round(Aest)
                ok = abs(Aest - rA) + zc * sA < 0.5
                if ok and abs(rA) > 2 * p ** ((w - 1) / 2) + 1e-9:
                    flags.append(f'Hasse bound violated at p={p}: {rA}')
                    ok = False
                val = rA
            else:
                sc = math.sqrt(p) / lp
                est = x[i] * sc; sA = sd[i] * sc
                vals = allowed_values(cls, L['signed'], Nint, p)
                dist = sorted((abs(est - v), j) for j, v in enumerate(vals))
                v = vals[dist[0][1]]
                dmin = min([abs(v - v2) for v2 in vals if v2 != v] + [2.0])
                ok = dist[0][0] + zc * sA < dmin / 2
                val = v
            if ok:
                claims[p] = dict(value=(val if cls[0] == 'd2' else [val.real, val.imag]), round=rnd,
                                 sd=float(sA), est=(float(Aest) if cls[0] == 'd2' else [est.real, est.imag]))
                q = p; kk = 1
                while q <= Mext:
                    j = idx[q]
                    # consistency of an independent estimate of p^k with the value forced by a_p
                    forced = power_value(cls, Nint, p, kk, val)
                    if kk > 1 and not known[j] and sd[j] > 0:
                        zz = abs(x[j] - forced) / sd[j]
                        if zz > 6:
                            flags.append(f'power p^{kk}={q} inconsistent with a_p: z={zz:.1f}')
                    known[j] = True; xk[j] = forced
                    q *= p; kk += 1
                new += 1
        if new == 0:
            break
        x, sd, rr = solve(eta)
    final_res = rr
    # integrality residual of well-determined, unclaimed primes
    nprime = [p for _, p, k in pp if k == 1]
    Prec = 1
    for p in nprime:
        if p in claims:
            Prec = p
        else:
            break
    return dict(pp=pp, first=first, x=x, sd=sd, claims=claims, flags=flags, eta_first=first['eta'] / kap0,
                eta_final=final_res / kap0, res_first=first['res'] / kap0, Prec=Prec, sigma=sigma, Mext=Mext, known=known)


# ---------------------------------------------------------------- the corner (variance) route
def I_tail(theta, T):
    """int_T^inf cos(gamma theta)/gamma^2 d gamma."""
    a = abs(theta)
    if a == 0:
        return 1 / T
    si = sici(a * T)[0]
    return math.cos(a * T) / T - a * (PI / 2 - si)


def K_T(L, y):
    """Truncated variance sum  sum_{|gamma|<=T} (y + 1 - 2 sqrt(y) cos(gamma ln y))/(1/4 + gamma^2), real part."""
    g = L['g']; y = np.atleast_1d(np.asarray(y, float))
    den = 0.25 + g * g
    mult = 1.0 if L['signed'] else 2.0
    out = np.empty(len(y))
    for i, yy in enumerate(y):
        out[i] = mult * np.sum((yy + 1 - 2 * math.sqrt(yy) * np.cos(g * math.log(yy))) / den) \
                 + L['r0'] * 4 * (math.sqrt(yy) - 1) ** 2
    return out


def Kpp_smooth(y, cls):
    """Second derivative of the smooth part of K: -2 sum over trivial zeros y^(s-2) (+ pole term)."""
    kind, par = cls
    if kind == 'd2':
        return -2 * y ** (-(par - 1) / 2 - 2) / (1 - 1 / y)
    v = -2 * y ** (-par - 2.0) / (1 - y ** -2.0)
    if kind == 'zeta':
        v = v + 2 / y + 2 / y ** 2
    return v


_GL = np.polynomial.legendre.leggauss(40)


def sm2(n, cls):
    """Second difference (step 1) of the smooth part: int_{-1}^{1} (1 - |v|) K''_smooth(n + v) dv."""
    xs, ws = _GL
    tot = 0.0
    for a, b in ((-1.0, 0.0), (0.0, 1.0)):
        v = 0.5 * (b - a) * xs + 0.5 * (a + b)
        if n == 2 and a < 0:
            # integrable endpoint at y = 1: (1 - |v|) K'' is bounded there, the rule is open
            pass
        tot += 0.5 * (b - a) * np.sum(ws * (1 - np.abs(v)) * Kpp_smooth(n + v, cls))
    return float(tot)


def rho_tail(T, cls, lnQ):
    """Smooth density of zeros per unit gamma on one side at height T."""
    return (lnQ + float(PhiG(np.array([T]), cls)[0])) / (2 * PI)


def corner_route(L, cls, lnQ, nmax):
    """Raw corner estimator of Lambda_f(n) (real part) from second differences of K with step 1,
    its leakage matrix R (raw = (I + R) Lambda), and the estimate with the matrix inverted."""
    T = L['T']
    pad = 8                                           # the matrix is built on n <= nmax + pad, the output cut at nmax
    ns = np.arange(2, nmax + pad + 1)
    Kv = K_T(L, np.arange(1, nmax + pad + 2))
    rho = rho_tail(T, cls, lnQ)
    dfac = 2.0 if cls[0] == 'd2' else 1.0
    raw = np.empty(len(ns))
    for i, n in enumerate(ns):
        D2 = Kv[n] - 2 * Kv[n - 1] + Kv[n - 2]          # K(n+1) - 2K(n) + K(n-1)
        # tail of the smooth density: sum_{|g|>T} of -2[...]/g^2 with density 2 rho(g), rho = (lnQ + PhiG)/(2 pi)
        ts = 0.0
        for j, cj in ((1, 1.0), (0, -2.0), (-1, 1.0)):
            if n + j > 1:
                ts += cj * math.sqrt(n + j) * rho * I_tail(math.log(n + j), T)
            else:
                ts += cj * (rho + dfac / (2 * PI)) / T   # no oscillation at y = 1: int_T^inf rho(g)/g^2 dg
        tail_sm = 2 * (-2.0) * ts
        raw[i] = -(n / 2) * (D2 + tail_sm - sm2(int(n), cls))
    R = np.zeros((len(ns), len(ns)))
    for i, n in enumerate(ns):
        for jm, m in enumerate(ns):
            s = 0.0
            for j, cj in ((1, 1.0), (0, -2.0), (-1, 1.0)):
                s += cj * math.sqrt(n + j) * (I_tail(math.log((n + j) / m), T) + I_tail(math.log((n + j) * m), T))
            R[i, jm] = n / (PI * math.sqrt(m)) * s
    corr = np.linalg.solve(np.eye(len(ns)) + R, raw)
    k = nmax - 1
    return dict(n=ns[:k], raw=raw[:k], R=R[:k, :k], Rfull=R, corrected=corr[:k])


def linear_route(L, cls, nmax):
    """Raw linear estimator: psi_f(n + 1/2) - psi_f(n - 1/2) from the truncated explicit formula."""
    g = L['g']; T = L['T']
    ns = np.arange(2, nmax + 1); out = np.empty(len(ns))
    rho_ = 0.5 + 1j * g

    def psi(x):
        z = np.exp(rho_ * math.log(x)) / rho_
        s = -np.sum(z) if L['signed'] else -2 * np.sum(z.real)
        s -= L['r0'] * 2 * math.sqrt(x)
        kind, par = cls
        j = np.arange(0, 200)
        if kind == 'd2':
            e = (par - 1) / 2 + j
            s += np.sum(x ** (-e) / e)
        else:
            e = par + 2.0 * j
            if par == 0:
                e = e[1:]                              # s = 0 is treated apart
            s += np.sum(x ** (-e) / e)
            if kind == 'd1' and par == 0:
                s += -math.log(x)                      # trivial zero at s = 0 of an even character
            if kind == 'zeta':
                s += x
        return s
    for i, n in enumerate(ns):
        v = psi(n + 0.5) - psi(n - 0.5)
        out[i] = v.real if isinstance(v, complex) else v
    return dict(n=ns, raw=out)


def K_constant(L, cls, delta=0.5):
    """Conductor from the level of K at one delta < 1 (no prime term). Degree 1 and weight 2 only."""
    kind, par = cls; T = L['T']; y = 1 + delta
    Kt = float(K_T(L, [y])[0])
    EG = 0.5772156649015329
    if kind == 'd2':
        if par != 2:
            return None
        sy = math.sqrt(y)
        base = delta * (4 - 2 * EG - 4 * math.log(2) - math.log(4 * PI * PI)) + 4 * (1 - sy) \
            + 2 * delta * math.log((sy + 1) / (sy - 1))
        dfac = 2.0
    else:
        Om0 = (2 + delta) / delta * math.log(1 + delta / 2)
        Om = Om0 if par == 0 else 2 * (1 + delta) / delta * math.log(1 + delta) - Om0
        base = delta * (-math.log(2 * PI * delta) - EG + Om)
        if kind == 'zeta':
            base += delta * 2 * math.log(1 + delta)
        dfac = 1.0
    # tail: 2 int_T^inf rho(g) (y + 1 - 2 sqrt(y) cos(g ln y))/g^2 dg,  rho = (lnQ + c + dfac ln g)/(2 pi)
    cc = float(PhiG(np.array([T]), cls)[0]) - dfac * math.log(T)
    # int_T^inf (c + d ln g)/g^2 = (c + d ln T + d)/T
    a1 = (y + 1) / (PI * T); osc = -2 * math.sqrt(y) * I_tail(math.log(y), T) / PI
    # K_T + (lnQ)(a1 + osc) + (cc + dfac ln T + dfac) a1 + (cc + dfac ln T) osc = base + delta lnQ
    lhs = Kt + (cc + dfac * math.log(T) + dfac) * a1 + (cc + dfac * math.log(T)) * osc - base
    lnQ = lhs / (delta - a1 - osc)
    return float(lnQ)


def reconstruct(path, Tcut=None, Mext=None, nmax_corner=40):
    L = load_list(path, Tcut)
    st = structure(L)
    best = st[0]; cls = tuple(best['cls'])
    Nint = int(round(best['Q'])) if best['Q'] > 0.5 else 1
    flags = []
    thr = 1e-6
    if best['rms'] > thr:
        flags.append(f'no class of degree 1 or 2 fits the prime-free window: best residual {best["rms"]:.2e} > {thr:.0e}')
    if abs(best['Q'] - Nint) > 0.1:
        flags.append(f'conductor not an integer: {best["Q"]:.4f}')
    if cls[0] == 'zeta' and Nint != 1:
        flags.append('pole with conductor different from 1')
    D = deconvolve(L, cls, max(Nint, 1), Mext=Mext)
    flags += D['flags']
    if D['res_first'] > 10 * D['eta_first']:
        flags.append(f'prime-side fit residual {D["res_first"]:.2e} above 10 x noise {D["eta_first"]:.2e}')
    cf = counting_fit(L)
    nmc = min(nmax_corner, int(L['T'] / 4))
    cr = corner_route(L, cls, math.log(max(Nint, 1)), nmc)
    lr = linear_route(L, cls, nmc)
    try:
        kc = K_constant(L, cls)
    except Exception as e:                                # pragma: no cover
        kc = None
    out = dict(file=path.split('/')[-1], T=L['T'], n_zeros=int(len(L['g'])), signed=L['signed'], central_order=L['r0'],
               structure=st[:4], cls=list(cls), degree=(2 if cls[0] == 'd2' else 1), pole=(cls[0] == 'zeta'),
               weight=(cls[1] if cls[0] == 'd2' else None), parity=(cls[1] if cls[0] != 'd2' else None),
               conductor_est=best['Q'], conductor=Nint, counting_fit=cf, lnQ_from_K=kc,
               flags=flags, failed=bool(flags),
               eta_first=D['eta_first'], eta_final=D['eta_final'], res_first=D['res_first'], Mext=D['Mext'], sigma=D['sigma'],
               P_rec=D['Prec'], n_claimed=len(D['claims']),
               claims={str(p): v for p, v in D['claims'].items()},
               lam=[dict(n=m, p=p, k=k,
                         first=[float(D['first']['x'][i].real * math.sqrt(m)), float(D['first']['x'][i].imag * math.sqrt(m))],
                         first_sd=float(D['first']['sd'][i] * math.sqrt(m)),
                         final=[float(D['x'][i].real * math.sqrt(m)), float(D['x'][i].imag * math.sqrt(m))],
                         final_sd=float(D['sd'][i] * math.sqrt(m)), fixed=bool(D['known'][i]))
                    for i, (m, p, k) in enumerate(D['pp'])],
               corner=dict(n=[int(v) for v in cr['n']], raw=[float(v) for v in cr['raw']],
                           corrected=[float(v) for v in cr['corrected']]),
               linear=dict(n=[int(v) for v in lr['n']], raw=[float(v) for v in lr['raw']]))
    return out


def main():
    if len(sys.argv) < 4 or sys.argv[1] != 'rec':
        sys.stderr.write(__doc__); sys.exit(2)
    Tcut = float(sys.argv[4]) if len(sys.argv) > 4 else None
    out = reconstruct(sys.argv[2], Tcut)
    json.dump(out, open(sys.argv[3], 'w'), indent=0)
    print(f"{out['file']}: T={out['T']:.0f} zeros={out['n_zeros']} class={out['cls']} N_est={out['conductor_est']:.5f} "
          f"r={out['central_order']} claimed={out['n_claimed']} P_rec={out['P_rec']} "
          f"eta={out['eta_first']:.2e} failed={out['failed']} flags={out['flags'][:3]}")


if __name__ == '__main__':
    main()
