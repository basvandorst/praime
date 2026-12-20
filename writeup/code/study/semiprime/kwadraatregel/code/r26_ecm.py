"""Ronde 26: Montgomery-ECM (Suyama-parametrisatie, stage 1 met priemmachten gebundeld, standaard stage 2 baby/giant) en Pollard p-1 / Brent-rho in
Python-ints voor N van 40-60 cijfers. Zuivere Python, geen numpy."""
import math, random
from r14_common import priemen, miller_rabin
_PR = priemen(2_000_000)
def _curve(N, sigma):
    u = (sigma*sigma - 5) % N; v = (4*sigma) % N
    x = pow(u, 3, N); z = pow(v, 3, N)
    den = (16 * pow(u, 3, N) * v) % N
    g = math.gcd(den, N)
    if g != 1: return None, g
    a24 = (pow(v - u, 3, N) * (3*u + v) % N) * pow(den, -1, N) % N
    return (x, z, a24), 1
def _xdbl(x, z, a24, N):
    s = (x + z) * (x + z) % N; d = (x - z) * (x - z) % N; t = (s - d) % N
    return s * d % N, t * ((d + a24 * t) % N) % N
def _xadd(x1, z1, x2, z2, xd, zd, N):
    u = (x1 - z1) * (x2 + z2) % N; v = (x1 + z1) * (x2 - z2) % N
    s = (u + v) % N; d = (u - v) % N
    return zd * s * s % N, xd * d * d % N
def _ladder(x, z, k, a24, N):
    if k == 1: return x, z
    x1, z1 = x, z; x2, z2 = _xdbl(x, z, a24, N)
    for bit in bin(k)[3:]:
        if bit == '1':
            x1, z1 = _xadd(x1, z1, x2, z2, x, z, N); x2, z2 = _xdbl(x2, z2, a24, N)
        else:
            x2, z2 = _xadd(x1, z1, x2, z2, x, z, N); x1, z1 = _xdbl(x1, z1, a24, N)
    return x1, z1
def _stage1_bundles(B1):
    """producten van priemmachten <= B1, gebundeld tot < 2^62"""
    out = []; acc = 1
    for l in _PR:
        if l > B1: break
        pe = l
        while pe * l <= B1: pe *= l
        if acc * pe >= 1 << 62: out.append(acc); acc = pe
        else: acc *= pe
    if acc > 1: out.append(acc)
    return out
_BUNDLES = {}
def ecm_curve(N, B1, B2, sigma, D=None):
    """1 kromme; geeft (factor of None, muls-schatting). factor == N: mislukt (ggd = N)."""
    cv, g = _curve(N, sigma)
    if cv is None: return (g if g != N else None), 0
    x, z, a24 = cv
    if B1 not in _BUNDLES: _BUNDLES[B1] = _stage1_bundles(B1)
    for k in _BUNDLES[B1]: x, z = _ladder(x, z, k, a24, N)
    g = math.gcd(z, N)
    if g == N: return None, 1
    if g > 1: return g, 1
    if B2 <= B1: return None, 1
    if D is None: D = 2310 if B2 > 200000 else 210
    # baby steps j < D, oneven, ggd(j, D) = 1
    baby = {}
    for j in range(1, D, 2):
        if math.gcd(j, D) == 1: baby[j] = _ladder(x, z, j, a24, N)
    xD, zD = _ladder(x, z, D, a24, N)
    k0 = max(2, B1 // D)
    xkm, zkm = _ladder(x, z, (k0 - 1) * D, a24, N); xk, zk = _ladder(x, z, k0 * D, a24, N)
    acc = 1; k = k0
    # priemen in (B1, B2] als kD +- j
    import bisect
    lo = bisect.bisect_right(_PR, B1); hi = bisect.bisect_right(_PR, B2)
    want = set(_PR[lo:hi])
    while k * D <= B2 + D:
        kD = k * D
        for j, (xj, zj) in baby.items():
            if (kD + j) in want or (kD - j) in want:
                acc = acc * ((xk * zj - xj * zk) % N) % N
        xk, zk, xkm, zkm = *_xadd(xk, zk, xD, zD, xkm, zkm, N), xk, zk
        k += 1
    g = math.gcd(acc, N)
    if g == N or g == 1: return None, 2
    return g, 2
def ecm(N, B1, B2, maxc, rnd):
    """probeert tot maxc krommen; geeft (factor of None, krommen gebruikt)"""
    for c in range(1, maxc + 1):
        f, _ = ecm_curve(N, B1, B2, rnd.randrange(6, 1 << 31))
        if f and 1 < f < N: return f, c
    return None, maxc
def pm1(N, B1, B2=0):
    a = 3
    if B1 not in _BUNDLES: _BUNDLES[B1] = _stage1_bundles(B1)
    for k in _BUNDLES[B1]: a = pow(a, k, N)
    g = math.gcd(a - 1, N)
    if 1 < g < N: return g
    if g == N or B2 <= B1: return None
    # eenvoudige stage 2: priemen in (B1, B2], a^q via verschillen
    import bisect
    lo = bisect.bisect_right(_PR, B1); hi = bisect.bisect_right(_PR, B2)
    ps = _PR[lo:hi]
    if not ps: return None
    cache = {}; acc = 1; aq = pow(a, ps[0], N); prev = ps[0]
    for q in ps:
        d = q - prev
        if d:
            if d not in cache: cache[d] = pow(a, d, N)
            aq = aq * cache[d] % N; prev = q
        acc = acc * (aq - 1) % N
    g = math.gcd(acc, N)
    return g if 1 < g < N else None
def rho_brent(N, budget, c=1, x0=2):
    """Brent-rho met batch-ggd (100); geeft (factor of None, iteraties)"""
    y = x0; r = 1; q = 1; it = 0; g = 1
    f = lambda v: (v * v + c) % N
    while g == 1 and it < budget:
        x = y
        for _ in range(r): y = f(y)
        k = 0
        while k < r and g == 1:
            ys = y
            for _ in range(min(100, r - k)):
                y = f(y); q = q * abs(x - y) % N
            it += min(100, r - k)
            g = math.gcd(q, N); k += 100
        r *= 2
    if g == N:
        while True:
            ys = f(ys); g = math.gcd(abs(x - ys), N)
            if g > 1: break
    return (g if 1 < g < N else None), it
def nextprime(n):
    n |= 1
    while not miller_rabin(n, 12): n += 2
    return n
