"""Part 3: Pollard-Strassen deterministic factorisation, per window number and CRT-batched.
Polynomials over Z/NZ as lists of Python ints (low degree first); multiplication by Kronecker substitution
(one big-integer multiply), division by Newton inversion of the reversed monic divisor (valid over any ring
for monic divisors).  F(X) = prod_{j=1}^{M} (X + j) evaluated at kM, k < M, by a remainder tree gives
gcd(N, prod_{j in block k} j) for every block; hit blocks are scanned.  M = ceil(N^(1/4)) covers primes <= sqrt N."""
import sys, time, math
from math import isqrt, gcd
import gmpy2
from gmpy2 import mpz

class Cnt:
    kmul = 0      # Kronecker multiplications
    kbits = 0     # total bit-size of the big-int operands multiplied (sum of both)

def pmul(f, g, N, nb):
    """product of polynomials mod N; nb = bits of N."""
    if not f or not g: return []
    if len(f) < 8 or len(g) < 8:
        r = [0] * (len(f) + len(g) - 1)
        for i, a in enumerate(f):
            if a:
                for j, b in enumerate(g):
                    r[i + j] += a * b
        Cnt.kmul += 1
        return [c % N for c in r]
    W = (2 * nb + (min(len(f), len(g))).bit_length() + 8) // 8   # bytes per slot
    F = int.from_bytes(b''.join(int(c).to_bytes(W, 'little') for c in f), 'little')
    G = int.from_bytes(b''.join(int(c).to_bytes(W, 'little') for c in g), 'little')
    Cnt.kmul += 1; Cnt.kbits += F.bit_length() + G.bit_length()
    P = F * G
    n = len(f) + len(g) - 1
    pb = P.to_bytes(n * W, 'little')
    return [int.from_bytes(pb[i * W:(i + 1) * W], 'little') % N for i in range(n)]

def pinv(a, k, N, nb):
    """inverse of a (a[0] == 1) modulo X^k."""
    inv = [1]; prec = 1
    while prec < k:
        prec2 = min(2 * prec, k)
        t = pmul(a[:prec2], inv, N, nb)[:prec2]
        t = [(-c) % N for c in t]; t[0] = (t[0] + 2) % N
        inv = pmul(inv, t, N, nb)[:prec2]
        prec = prec2
    return inv

def pmod(f, g, N, nb):
    """f mod g for monic g."""
    n, m = len(f) - 1, len(g) - 1
    if n < m: return f + [0] * (m - len(f)) if len(f) < m else f
    rf = f[::-1]; rg = g[::-1]
    ig = pinv(rg, n - m + 1, N, nb)
    rq = pmul(rf[:n - m + 1], ig, N, nb)[:n - m + 1]
    q = rq[::-1]
    qg = pmul(q, g, N, nb)
    r = [(f[i] - qg[i]) % N for i in range(m)]
    return r

def prod_tree(leaves, N, nb):
    tree = [leaves]
    while len(tree[-1]) > 1:
        lvl = tree[-1]; nxt = []
        for i in range(0, len(lvl) - 1, 2):
            nxt.append(pmul(lvl[i], lvl[i + 1], N, nb))
        if len(lvl) % 2: nxt.append(lvl[-1])
        tree.append(nxt)
    return tree

def multieval(F, points, N, nb):
    leaves = [[(-x) % N, 1] for x in points]
    tree = prod_tree(leaves, N, nb)
    rems = [pmod(F, tree[-1][0], N, nb)]
    for lvl in range(len(tree) - 2, -1, -1):
        nxt = []
        for i, g in enumerate(tree[lvl]):
            nxt.append(pmod(rems[i // 2], g, N, nb))
        rems = nxt
    return [r[0] % N if r else 0 for r in rems]

def ps_small_factors(N, B):
    """all prime factors p <= B of N (with multiplicity removed from N), deterministic PS.  Returns (factors, cofactor)."""
    nb = N.bit_length()
    M = isqrt(B) + 1
    F = prod_tree([[j % N, 1] for j in range(1, M + 1)], N, nb)[-1][0]     # prod (X + j)
    vals = multieval(F, [k * M for k in range(M)], N, nb)
    facs = []; rem = N
    for k, v in enumerate(vals):
        g = gcd(int(v), rem)
        if g > 1:
            for j in range(k * M + 1, (k + 1) * M + 1):
                if j > 1 and rem % j == 0:
                    while rem % j == 0:
                        rem //= j; facs.append(j)
    return facs, rem, M

def divisors_in_band(N, z, A):
    """all divisors of N in (z, A], A <= sqrt N, by PS factorisation."""
    facs, rem, M = ps_small_factors(N, isqrt(N))
    if rem > 1: facs.append(rem)
    from collections import Counter
    c = Counter(facs)
    divs = [1]
    for q, e in c.items():
        divs = [d * q ** i for d in divs for i in range(e + 1)]
    return sorted(d for d in divs if z < d <= A), M

def band_shell_per_number(p, h, z, A):
    found = {}
    for t in range(1, h + 1):
        d, M = divisors_in_band(p + t, z, A)
        found[t] = d
    return found

def band_shell_batched(p, h, z, A):
    """CRT-batched: factor Q = prod N_t with one PS run modulo Q over blocks covering primes <= sqrt(p+h)."""
    Ns = [p + t for t in range(1, h + 1)]
    Q = 1
    for n in Ns: Q *= n
    B = isqrt(p + h); nb = Q.bit_length(); M = isqrt(B) + 1
    F = prod_tree([[j % Q, 1] for j in range(1, M + 1)], Q, nb)[-1][0]
    vals = multieval(F, [k * M for k in range(M)], Q, nb)
    small = set()
    for k, v in enumerate(vals):
        g = gcd(int(v), Q)
        if g > 1:
            for j in range(max(2, k * M + 1), (k + 1) * M + 1):
                if g % j == 0: small.add(j)   # j prime or composite; composites are harmless (filtered below)
    small = sorted(q for q in small if gmpy2.is_prime(q))   # deterministic for q < 2^64 (BPSW; here q <= 1e7..1e9, trial would do)
    from collections import Counter
    found = {}
    for t, n in zip(range(1, h + 1), Ns):
        rem = n; c = Counter()
        for q in small:
            if q * q > n: break
            while rem % q == 0: rem //= q; c[q] += 1
        if rem > 1: c[rem] += 1
        divs = [1]
        for q, e in c.items(): divs = [d * q ** i for d in divs for i in range(e + 1)]
        found[t] = sorted(d for d in divs if z < d <= A)
    return found

if __name__ == "__main__":
    # self-test against sympy on random N
    import random, sympy
    rng = random.Random(5); bad = 0
    for i in range(60):
        N = rng.randint(10 ** 6, 10 ** 11)
        facs, rem, M = ps_small_factors(N, isqrt(N))
        got = sorted(facs + ([rem] if rem > 1 else []))
        want = sorted(sympy.factorint(N, multiple=True))
        if got != want: bad += 1; print("FAIL", N, got, want)
    print("self-test: %d failures in 60" % bad)
