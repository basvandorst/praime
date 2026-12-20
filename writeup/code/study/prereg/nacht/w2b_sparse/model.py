from tri_lib import *
import math
DMAX = 10
_info = []
for g in small_irreducibles(DMAX):
    d = g.bit_length() - 1
    if d < 2: continue
    e = order_t(g)
    _info.append((d, e, [powt(i, g) for i in range(e)]))
_ordp = {}
def ordp(p):
    if p not in _ordp:
        o, x = 1, 2 % p
        while x != 1:
            x = x * 2 % p; o += 1
        _ordp[p] = o
    return _ordp[p]
def wloc(n, k):
    w = 1.0
    for d, e, pw in _info:
        if d >= n: continue
        if pw[n % e] ^ pw[k % e] ^ 1 == 0: return 0.0
        w /= 1 - 2.0 ** -d
    return w
def EB(n, k):
    if n % 2 == 0 and k % 2 == 0: return 0.0
    if not swan_odd(n, k): return 0.0
    d = math.gcd(n, k); m = n // d; kk = k // d
    if m < 2: return 0.0
    if not swan_odd(m, kk): return 0.0
    w = 8.0 / m * wloc(m, kk)
    for p in (prime_factors(d) if d > 1 else []):
        if m % ordp(p): return 0.0
        w *= 1 - 1 / p
    return w
def E_n(n):
    return sum(EB(n, k) for k in range(1, n))
def EC(n, k, irr_lookup):
    if n % 2 == 0 and k % 2 == 0: return 0.0
    if not swan_odd(n, k): return 0.0
    d = math.gcd(n, k)
    if d == 1:
        return 8.0 / n * wloc(n, k)
    m = n // d; kk = k // d
    if m < 2: return 0.0
    if not irr_lookup(m, kk): return 0.0
    w = 1.0
    for p in prime_factors(d):
        if m % ordp(p): return 0.0
        w *= 1 - 1 / p
    return w
