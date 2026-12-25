"""gapA2 library: information budget of the next prime gap (loops 190-193).
Model M_z: the z-rough integers after p are each prime with probability
s_z = 1/(ln x * rho_z), rho_z = density of z-rough integers in the cell;
the gap is the first success.  K_z = rank of p_next among the z-rough integers after p.
"""
import math, json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PAD = 4000


def small_primes(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


def rough_mask(a, b, z):
    """mask[i] = True iff a+i has no prime factor <= z (integers themselves <= z excluded too)."""
    m = np.ones(b - a, bool)
    for l in small_primes(z):
        l = int(l)
        m[(-a) % l::l] = False
    return m


def cell_primes(a, b):
    """mask of primes on [a-PAD, b+PAD) by a plain sieve (measurement only)."""
    lo, hi = a - PAD, b + PAD
    return rough_mask(lo, hi, int(math.isqrt(hi)) + 1), lo


def li_count(a, b, n=2000):
    t = np.linspace(a, b, n + 1)
    f = 1 / np.log(t)
    return float((f[:-1] + f[1:]).sum() * (b - a) / (2 * n))


def s_of(a, b, z):
    """data-free success probability at level z: expected primes / z-rough integers of the cell."""
    nr = int(rough_mask(a, b, z).sum())
    return min(li_count(a, b) / nr, 1 - 1e-12), nr


def ranks(pts_mask, lo, a, b, z):
    """pts_mask: mask on [lo, lo+len) of the point set (primes or fakes), all z-rough.
    Returns for every point p in [a,b): p, g_next, g_prev, K_next, K_prev at level z."""
    n = len(pts_mask)
    rm = rough_mask(lo, lo + n, z)
    cum = np.cumsum(rm)
    idx = np.nonzero(pts_mask)[0]
    sel = np.nonzero((idx + lo >= a) & (idx + lo < b))[0]
    sel = sel[(sel > 0) & (sel < len(idx) - 1)]
    i0, ip, im = idx[sel], idx[sel + 1], idx[sel - 1]
    return (i0 + lo, ip - i0, i0 - im, cum[ip] - cum[i0], cum[i0] - cum[im])


def geom_entropy(s):
    """entropy in bits of the geometric law P(K=k) = s(1-s)^(k-1)."""
    if s >= 1 - 1e-11:
        return 0.0
    return (-s * math.log2(s) - (1 - s) * math.log2(1 - s)) / s


def model_logloss(K, s):
    """mean of -log2[s (1-s)^(K-1)] in bits per gap."""
    K = np.asarray(K, float)
    return float(np.mean(-math.log2(s) - (K - 1) * math.log2(1 - s)))


def plug_entropy(x):
    _, c = np.unique(x, return_counts=True)
    p = c / c.sum()
    return float(-(p * np.log2(p)).sum())


def _ll_gain(K, F, tr, te, nK, nF, m=20.0):
    Cm = np.bincount(K[tr], minlength=nK).astype(float)
    Pm = (Cm + 0.5) / (Cm.sum() + 0.5 * nK)
    C = np.zeros((nF, nK))
    np.add.at(C, (F[tr], K[tr]), 1.0)
    Pc = (C + m * Pm[None, :]) / (C.sum(1, keepdims=True) + m)
    return float(np.mean(np.log2(Pc[F[te], K[te]] / Pm[K[te]])))


def gain(K, F, nshuf=40, seed=1, cap_q=0.99):
    """Held-out log-loss gain (bits per gap) of the discrete feature F for the rank K.
    Cross-fitted on a random half split; conditional table shrunk to the marginal (m=20).
    Returns gain, null mean, null sd (feature permuted nshuf times)."""
    K = np.asarray(K).astype(np.int64)
    cap = int(np.quantile(K, cap_q))
    K = np.minimum(K, cap + 1)
    _, F = np.unique(np.asarray(F), return_inverse=True)
    nK, nF = int(K.max()) + 1, int(F.max()) + 1
    rng = np.random.default_rng(seed)
    perm = rng.permutation(len(K))
    h1, h2 = perm[: len(K) // 2], perm[len(K) // 2:]

    def g(Fx):
        return 0.5 * (_ll_gain(K, Fx, h1, h2, nK, nF) + _ll_gain(K, Fx, h2, h1, nK, nF))
    real = g(F)
    nul = np.array([g(F[rng.permutation(len(F))]) for _ in range(nshuf)])
    return real, float(nul.mean()), float(nul.std(ddof=1))


def qbin(x, nb=4):
    x = np.asarray(x, float)
    e = np.quantile(x, np.linspace(0, 1, nb + 1)[1:-1])
    return np.searchsorted(e, x, side='right')


def zeros50():
    f = os.path.join(HERE, 'zeros50.json')
    if os.path.exists(f):
        return np.array(json.load(open(f)))
    import mpmath
    g = [float(mpmath.zetazero(j).imag) for j in range(1, 51)]
    json.dump(g, open(f, 'w'))
    return np.array(g)


def sqfree_moduli(start, n=20):
    """first n odd squarefree integers above start (fixed moduli of a cell, no prime data)."""
    from sympy import factorint
    out, k = [], start | 1
    while len(out) < n:
        k += 2
        if all(e == 1 for e in factorint(k).values()):
            out.append(k)
    return out


def features(p, gprev, Kprev, a, b):
    """dict name -> integer-coded feature array."""
    import gmpy2
    F = {}
    F['gprev_mod30'] = gprev % 30
    F['gprev_size4'] = qbin(gprev + 1e-3 * np.arange(len(gprev)) / len(gprev))
    F['Kprev_4'] = np.minimum(Kprev, 4)
    F['gprev_min20'] = np.minimum(gprev, 20)
    ks = sqfree_moduli(b)
    S = np.zeros((len(ks), len(p)), np.int8)
    for j, k in enumerate(ks):
        kk = gmpy2.mpz(k)
        S[j] = [gmpy2.jacobi(int(x), kk) for x in p]
        F['leg%02d' % j] = S[j]
    F['legsum_4'] = qbin(S.sum(0) + 1e-3 * np.arange(len(p)) / len(p))
    gam = zeros50()
    lp = np.log(p.astype(float))
    D = np.zeros(len(p))
    for gj in gam:
        D -= 2 * np.cos(gj * lp)
    F['zeroD_4'] = qbin(D)
    F['zeroD_8'] = qbin(D, 8)
    F['zero01_quad'] = np.floor((gam[0] * lp) % (2 * np.pi) / (np.pi / 2)).astype(int)
    F['zero50_quad'] = np.floor((gam[49] * lp) % (2 * np.pi) / (np.pi / 2)).astype(int)
    return F


def fake_mask(a, b, Z, rng):
    """sieve-free fakes: the Z-rough integers of [a-PAD, b+PAD) kept independently with
    probability s_Z = 1/(ln x rho_Z); no prime of the cell is used."""
    lo, hi = a - PAD, b + PAD
    rm = rough_mask(lo, hi, Z)
    s, _ = s_of(a, b, Z)
    return rm & (rng.random(hi - lo) < s), lo


_BU = None


def buchstab(u):
    """Buchstab function omega(u): omega = 1/u on [1,2], (u omega)' = omega(u-1); trapezoid, step 1e-3."""
    global _BU
    if u >= 12:
        return math.exp(-0.5772156649015329)
    if _BU is None:
        h = 1e-3
        n = int(11 / h) + 1
        us = 1 + h * np.arange(n)
        w = np.zeros(n)
        k = int(round(1 / h))
        w[:k + 1] = 1 / us[:k + 1]
        for i in range(k + 1, n):
            w[i] = (us[i - 1] * w[i - 1] + h * 0.5 * (w[i - 1 - k] + w[i - k])) / us[i]
        _BU = (us, w)
    return float(np.interp(u, _BU[0], _BU[1]))


def s_model(a, b, z):
    """closed-form success probability, no sieve of the cell:
    s = prod_{l<=z}(1-1/l)^(-1) * e^(-gamma)/omega(u) / ln x,  u = ln x/ln z; 1 for u <= 2."""
    x = (a + b) / 2
    u = math.log(x) / math.log(z)
    if u <= 2:
        return 1 - 1e-12
    pr = 1.0
    for l in small_primes(z):
        pr *= 1 / (1 - 1 / int(l))
    return min(pr * math.exp(-0.5772156649015329) / buchstab(u) * li_count(a, b) / (b - a), 1 - 1e-12)
