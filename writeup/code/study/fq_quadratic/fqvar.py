"""Exact variance of quadratic-character sums over irreducibles in F_q[t].
V(q; n, d) = mean over monic squarefree g of degree d of S_g(n)^2, divided by I_n,
S_g(n) = sum over monic irreducible f of degree n, f coprime to g, of the Jacobi symbol (f/g).
Polynomials over F_q: tuples of coefficients, low degree first, no trailing zeros, monic unless stated.
The Jacobi symbol is computed by the Euclidean algorithm with quadratic reciprocity:
  (a/g) with a = c * a' (c leading coefficient, a' monic): (c/g) = chi2(c)^deg g, chi2(c) = c^((q-1)/2);
  (a'/g) = (g/a') * (-1)^(((q-1)/2) deg a' deg g).
Checks: reciprocity on random pairs; orthogonality sum over all monic f of degree n of (f/g) = 0 for n >= d (g non-square);
Euler criterion (f/P) = f^((|P|-1)/2) mod P for irreducible P on random pairs.
"""
import sys, itertools, random, math
from fractions import Fraction

def trim(a):
    a = list(a)
    while a and a[-1] == 0: a.pop()
    return tuple(a)

def deg(a): return len(a) - 1

def pmod(a, b, q):
    a = list(a); db = deg(b); inv = pow(b[-1], q - 2, q)
    while len(a) - 1 >= db and a:
        if a[-1] == 0: a.pop(); continue
        c = a[-1] * inv % q; sh = len(a) - 1 - db
        for i, bi in enumerate(b):
            a[sh + i] = (a[sh + i] - c * bi) % q
        a.pop()
    return trim(a)

def pmul(a, b, q):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i + j] = (r[i + j] + x * y) % q
    return trim(r)

def pmulmod(a, b, m, q): return pmod(pmul(a, b, q), m, q)

def ppowmod(a, e, m, q):
    r = (1,); a = pmod(a, m, q)
    while e:
        if e & 1: r = pmulmod(r, a, m, q)
        a = pmulmod(a, a, m, q); e >>= 1
    return r

def pgcd(a, b, q):
    while b:
        a, b = b, pmod(a, b, q)
    return a

def deriv(a, q): return trim([(i * a[i]) % q for i in range(1, len(a))])

def monics(d, q):
    for c in itertools.product(range(q), repeat=d):
        yield tuple(c) + (1,)

def chi2(c, q): return 1 if pow(c, (q - 1) // 2, q) == 1 else -1

def jacobi(a, g, q):
    """(a/g), g monic of positive degree, a any polynomial."""
    s = 1
    a = pmod(a, g, q)
    while True:
        if not a: return 0
        if deg(a) == 0:                    # constant
            return s * (chi2(a[0], q) ** deg(g) if deg(g) % 2 else 1)
        c = a[-1]
        if c != 1:
            if deg(g) % 2 and chi2(c, q) == -1: s = -s
            inv = pow(c, q - 2, q); a = tuple(x * inv % q for x in a)
        if ((q - 1) // 2) * deg(a) * deg(g) % 2: s = -s
        a, g = pmod(g, a, q), a

def irreducibles(n, q):
    out = []
    for f in monics(n, q):
        ok = True
        # trial division by all monic polys of degree <= n//2 (cheap for small n): use x^(q^k) - x gcd test instead
        x = (0, 1); xp = x
        for k in range(1, n // 2 + 1):
            xp = ppowmod(xp, q, f, q)
            if deg(pgcd(f, trim([(xp[i] if i < len(xp) else 0) - (x[i] if i < len(x) else 0) for i in range(max(len(xp), len(x)))]) or (0,), q) if True else (1,)) >= 1 if False else False:
                pass
        out.append(f)
    return out

def irreducibles(n, q):
    """Rabin-style: f irreducible iff gcd(f, x^(q^k) - x) = 1 for k <= n/2."""
    out = []
    x = (0, 1)
    for f in monics(n, q):
        xp = x; ok = True
        for k in range(1, n // 2 + 1):
            xp = ppowmod(xp, q, f, q)
            diff = list(xp) + [0] * (2 - len(xp)); diff[1] = (diff[1] - 1) % q
            diff = trim(diff)
            if diff == () or deg(pgcd(f, diff, q)) >= 1: ok = False; break
        if ok: out.append(f)
    return out

def squarefree_monics(d, q):
    for g in monics(d, q):
        if deg(pgcd(g, deriv(g, q), q)) == 0: yield g

def checks(q, seed=1):
    rnd = random.Random(seed); ok = True
    for _ in range(200):
        da, dg = rnd.randint(1, 5), rnd.randint(1, 5)
        a = tuple(rnd.randrange(q) for _ in range(da)) + (1,); g = tuple(rnd.randrange(q) for _ in range(dg)) + (1,)
        if deg(pgcd(a, g, q)) >= 1: continue
        lhs = jacobi(a, g, q) * jacobi(g, a, q); rhs = (-1) ** (((q - 1) // 2) * da * dg)
        if lhs != rhs: ok = False; print('reciprocity FAIL', a, g, lhs, rhs)
    print('PASS reciprocity (200 pairs)' if ok else 'FAIL reciprocity')
    ok2 = True
    irr = {k: irreducibles(k, q) for k in range(1, 4)}
    for _ in range(100):
        k = rnd.randint(1, 3); P = rnd.choice(irr[k]); a = tuple(rnd.randrange(q) for _ in range(rnd.randint(1, 4))) + (1,)
        if deg(pgcd(a, P, q)) >= 1: continue
        e = ppowmod(a, (q ** k - 1) // 2, P, q)
        euler = 0 if not e else (1 if e == (1,) else -1)
        if euler != jacobi(a, P, q): ok2 = False
    print('PASS Euler criterion (100 pairs)' if ok2 else 'FAIL Euler criterion')
    ok3 = True
    for d in range(1, 4):
        for g in list(squarefree_monics(d, q))[:20]:
            for n in range(d, d + 2):
                s = sum(jacobi(f, g, q) for f in monics(n, q))
                if s != 0: ok3 = False; print('orthogonality FAIL', g, n, s)
    print('PASS orthogonality (squarefree g, n >= d)' if ok3 else 'FAIL orthogonality')
    return ok and ok2 and ok3

def table(q, nmax, dmax):
    irr = {n: irreducibles(n, q) for n in range(1, nmax + 1)}
    print('q = %d; I_n = %s' % (q, [len(irr[n]) for n in range(1, nmax + 1)]))
    print('%3s %3s %7s %12s %12s %10s' % ('n', 'd', '#g', 'V exact', 'V float', 'mean S'))
    res = {}
    for d in range(1, dmax + 1):
        G = list(squarefree_monics(d, q))
        for n in range(1, nmax + 1):
            tot2 = 0; tot1 = 0
            for g in G:
                s = sum(jacobi(f, g, q) for f in irr[n])
                tot2 += s * s; tot1 += s
            V = Fraction(tot2, len(G) * len(irr[n])); m = Fraction(tot1, len(G))
            res[(n, d)] = (V, m)
            print('%3d %3d %7d %12s %12.5f %10.4f' % (n, d, len(G), str(V) if V.denominator < 10**6 else '-', float(V), float(m)), flush=True)
    return res

if __name__ == '__main__':
    q = int(sys.argv[1]); nmax = int(sys.argv[2]); dmax = int(sys.argv[3])
    if not checks(q): sys.exit(1)
    table(q, nmax, dmax)
