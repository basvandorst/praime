"""Parity of pi(x; k, a) (primes <= x congruent to a mod k, gcd(a,k)=1) by class-restricted
lattice counts: Theorem A (repo parity/README.md identities 1-2) with every count restricted to a
residue class of the product.  Pure arithmetic; no primes are read above the x^(1/2) leaf.

Chain (all exact or mod 2, see DERIVATION.md):
  PP(x;k,a) = #{p^e <= x : p^e = a mod k}
  V_a(x)    = #{u < v coprime : uv <= x, uv = a mod k} = sum_{1<n<=x, n=a} 2^(omega(n)-1)  ==  PP  (mod 2)
  V_a(x)    = sum_{g coprime to k} mu(g) D_half(x/g^2 ; a g^-2)                                (exact)
            == sum over tuples (t2,t3,...) coprime to k of G(x/(t2^4 t3^8 ...); a (t2^4 t3^8...)^-1)  (mod 2)
  G(Z;c)    = #{(u,v,m): u<v, u v m^2 <= Z, u v m^2 = c mod k} = sum_m D_half(Z/m^2; c m^-2)
  D_half(Y;c) = (D(Y;c) - Sq(Y;c))/2,  D = ordered pairs with uv <= Y, uv = c;  Sq = squares u^2 <= Y, u^2 = c.
  D(Y;c) by the hyperbola symmetry and k hull walks (curve b = (Y/u + k - s)/k over u = k t + r).
"""
import sys
from math import isqrt, gcd
sys.path.insert(0, '/home/bas/praime/writeup/code/study/parity')
from hull import hull_count, Stat

def inv(r, k):
    return pow(r, -1, k)

def count_class_upto(M, s, k):
    """#{1 <= b <= M : b = s mod k}, 1 <= s <= k."""
    return (M + k - s) // k if M >= 0 else 0

def D_class(Y, c, k, use_hull=True):
    """#{(u, v) >= 1 : uv <= Y, uv = c mod k}, gcd(c, k) = 1."""
    if Y < 1:
        return 0
    N = isqrt(Y)
    total = 0
    for r in range(1, k + 1):
        if gcd(r, k) != 1:
            continue
        s = (c * inv(r, k)) % k
        if s == 0:
            s = k
        # u = k t + r <= N, t in [0, tmax]
        tmax = (N - r) // k
        if tmax < 0:
            continue
        cst = k - s
        if use_hull and tmax >= 8:
            fl = lambda t, r=r, cst=cst: (Y + cst * (k * t + r)) // (k * (k * t + r))
            inside = lambda t, y, r=r, cst=cst: (k * t + r) * (y * k - cst) <= Y
            steeper = lambda t, dx, dy, r=r: Y * dx > dy * (k * t + r) ** 2
            first = hull_count(0, tmax, fl, inside, steeper)
        else:
            first = 0
            for t in range(tmax + 1):
                u = k * t + r
                first += (Y + cst * u) // (k * u)
                Stat.ops += 1
        # #{v <= N : v = s} for each u = k t + r <= N (overlap square u, v <= N)
        overlap = (tmax + 1) * count_class_upto(N, s, k)
        total += 2 * first - overlap
    return total

def Sq_class(Y, c, k):
    N = isqrt(Y)
    tot = 0
    for r in range(1, k + 1):
        if (r * r - c) % k == 0:
            tot += count_class_upto(N, r, k)
    return tot

def D_half_class(Y, c, k):
    d = D_class(Y, c, k) - Sq_class(Y, c, k)
    assert d % 2 == 0
    return d // 2

def G_class(Z, c, k):
    tot = 0
    m = 1
    while m * m <= Z:
        if gcd(m, k) == 1:
            cm = (c * inv(m * m % k, k)) % k
            tot += D_half_class(Z // (m * m), cm, k)
        m += 1
    return tot

def V_parity(x, a, k):
    """V_a(x) mod 2 by the tower: sum over tuples (t2, t3, ...) coprime to k of G(x/(t2^4 t3^8...); ...)."""
    tot = 0
    def rec(Z, c, e):
        nonlocal tot
        # exponent 2^e: t^(2^e) <= Z
        t = 1
        while True:
            te = t ** (2 ** e)
            if te > Z:
                break
            if gcd(t, k) == 1:
                Z2 = Z // te
                c2 = (c * inv(pow(te, 1, k) if te % k else 1, k)) % k if te % k else None
                # te coprime to k since gcd(t,k)=1
                c2 = (c * inv(te % k, k)) % k
                if t == 1:
                    tot += G_class(Z2, c2, k)
                else:
                    tot += G_class(Z2, c2, k)
                    rec(Z2, c2, e + 1)
            t += 1
    # tuples: t2 >= 1 with exponent 4, then t3 exponent 8 only when t2 > 1 ... implement as nested sum properly:
    # sum over all tuples = sum_{t2} [ G(x/t2^4) if deeper all 1 ] ... simpler: enumerate tuples recursively.
    tot = 0
    def tuples(Z, c, e):
        nonlocal tot
        # choose t_e (exponent 2^e); all later t = 1 gives G(Z,c) once per prefix: handle by: for t_e = 1: either stop (G) or continue? Avoid double counting:
        # the sum over tuples (t2,t3,...) with almost all 1 equals: sum_{t2>=1} sum_{t3>=1} ... G(...) with finitely many effective terms.
        # Implement: tuples(Z,c,e) = sum_{t>=1, t^(2^e)<=Z, (t,k)=1} tuples(Z/t^(2^e), c t^(-2^e), e+1) with base case when 2^(2^e) > Z: return G(Z,c).
        if 2 ** (2 ** e) > Z:
            return G_class(Z, c, k)
        s = 0
        t = 1
        while t ** (2 ** e) <= Z:
            if gcd(t, k) == 1:
                te = t ** (2 ** e)
                s += tuples(Z // te, (c * inv(te % k, k)) % k, e + 1)
            t += 1
        return s
    return tuples(x, a % k, 2) % 2

def sieve(n):
    import numpy as np
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = False
    return s

def pi_class_parity(x, a, k):
    """pi(x; k, a) mod 2 from V_a(x) mod 2 and the prime powers with e >= 2 (leaf: sieve up to sqrt x)."""
    v = V_parity(x, a, k)
    # PP(x;k,a) = pi(x;k,a) + sum_{e>=2} #{p <= x^(1/e): p^e = a mod k}
    import numpy as np
    y = isqrt(x)
    s = sieve(y)
    ps = np.nonzero(s)[0]
    extra = 0
    e = 2
    while 2 ** e <= x:
        lim = int(round(x ** (1.0 / e)))
        while lim ** e > x: lim -= 1
        while (lim + 1) ** e <= x: lim += 1
        pe = ps[ps <= lim]
        extra += int(np.sum((pe.astype(object) ** e) % k == a % k)) if len(pe) else 0
        e += 1
    return (v - extra) % 2

if __name__ == "__main__":
    print(pi_class_parity(10**4, 1, 4))
