import random, math, statistics
from fractions import Fraction as F
from sympy import symbols, Poly, factorint, isprime, nextprime, prevprime, primerange, discriminant, real_roots, n_order, primitive_root, randprime
from sympy import sqrt as ssqrt
from sympy.polys.numberfields.galoisgroups import galois_group
from sympy.ntheory import legendre_symbol
from sympy.ntheory.factor_ import core
from sympy.ntheory.qs import qs
x = symbols('x')

records = [
 ("Euler 40 (d2)",        x**2 + x + 41,                                              0, 39),
 ("Legendre 29 (d2)",     2*x**2 + 29,                                                0, 28),
 ("Ruby 45 (d2)",         36*x**2 - 810*x + 2753,                                     0, 44),
 ("Kazmenko-Trofimov 46 (d3)", -66*x**3 + 3845*x**2 - 60897*x + 251831,              0, 45),
 ("DL 49 A (d4)",         F(3,4)*x**4 + F(1,2)*x**3 - F(4323,4)*x**2 + F(34415,2)*x - 62099, -16, 32),
 ("DL 49 B (d4)",         F(9,4)*x**4 + F(5,2)*x**3 - F(5077,4)*x**2 - F(24951,2)*x - 347,   -35, 13),
 ("DL 57 (d5)",           (x**5 - 133*x**4 + 6729*x**3 - 158379*x**2 + 1720294*x - 6823316)/4, 0, 56),
 ("DL 58 (d6)",           F(1,72)*x**6 - F(5,24)*x**5 - F(1493,72)*x**4 + F(1027,8)*x**3 + F(100471,18)*x**2 - F(11971,6)*x - 57347, -42, 15),
 ("Rebert 29 (d2, puzzle 1230)", 740*x**2 - 100*x + 3943,                           -9, 19),
 ("ours 31 (d2, |P|)",    -1280*x**2 + 35520*x - 185789,                              0, 30),
 ("ours 30 (d4, positive)", 5*x**4 - 330*x**3 + 9395*x**2 - 130510*x + 709337,        0, 29),
]

def binomial_basis(vals):
    row = list(vals); b = []
    while row:
        b.append(row[0]); row = [row[i+1]-row[i] for i in range(len(row)-1)]
    return b

def fac(n):
    n = int(n)
    if n == 0: return "0"
    s = "-" if n < 0 else ""
    n = abs(n)
    if n == 1: return s+"1"
    return s + "*".join(f"{p}^{e}" if e > 1 else f"{p}" for p, e in sorted(factorint(n).items()))

def alternating(n):
    s = str(abs(n)); return all((int(a)+int(b)) % 2 == 1 for a, b in zip(s, s[1:]))

def stats(vals):
    v = [abs(t) for t in vals]
    out = {}
    out["dec_rev_prime"] = sum(1 for t in v if isprime(int(str(t)[::-1])) and int(str(t)[::-1]) != t)
    out["dec_palin"] = sum(1 for t in v if str(t) == str(t)[::-1])
    out["bin_rev_prime"] = sum(1 for t in v if isprime(int(bin(t)[2:][::-1], 2)) and int(bin(t)[2:][::-1], 2) != t)
    out["bin_palin"] = sum(1 for t in v if bin(t)[2:] == bin(t)[2:][::-1])
    out["hex_rev_prime"] = sum(1 for t in v if isprime(int(format(t, 'x')[::-1], 16)) and int(format(t, 'x')[::-1], 16) != t)
    out["twin"] = sum(1 for t in v if isprime(t-2) or isprime(t+2))
    out["sophie_germain"] = sum(1 for t in v if isprime(2*t+1))
    out["safe"] = sum(1 for t in v if isprime((t-1)//2))
    out["full_reptend_10"] = sum(1 for t in v if t not in (2, 5) and n_order(10, t) == t-1)
    out["prim_root_2"] = sum(1 for t in v if t != 2 and n_order(2, t) == t-1)
    out["mod4_is_1"] = sum(1 for t in v if t % 4 == 1)
    out["popcount_mean"] = statistics.mean(bin(t).count('1')/ (len(bin(t))-2) for t in v)
    out["digitsum_mean"] = statistics.mean(sum(map(int, str(t))) for t in v)
    out["nonalternating"] = sum(1 for t in v if not alternating(t))
    out["p-1 smooth<=7"] = sum(1 for t in v if max(factorint(t-1)) <= 7)
    out["consecutive_prime_pairs"] = sum(1 for t in v if nextprime(t) in set(v))
    return out

def baseline(vals, trials=150):
    v = [abs(t) for t in vals]; lo, hi = min(v), max(v); n = len(v)
    keys = None; acc = {}
    for _ in range(trials):
        sample = set()
        while len(sample) < n:
            sample.add(randprime(max(lo, 3), hi+1))
        s = stats(sorted(sample))
        for k, val in s.items(): acc.setdefault(k, []).append(val)
    return {k: (statistics.mean(a), statistics.pstdev(a)) for k, a in acc.items()}

for name, expr, x0, x1 in records:
    print("="*100); print(name); print("P(x) =", expr)
    P = Poly(expr, x, domain='QQ'); d = P.degree()
    coeffs = P.all_coeffs()
    den = 1
    for c in coeffs: den = den * F(c).denominator // math.gcd(den, F(c).denominator)
    num = [int(F(c)*den) for c in coeffs]
    g = 0
    for c in num: g = math.gcd(g, c)
    print(f"degree {d}, common denominator {den}, numerator coefficients {num}, gcd {g}")
    print("  numerator factorizations:", [fac(c) for c in num])
    vals = [int(P.eval(t)) for t in range(x0, x1+1)]
    n = len(vals)
    print(f"window x={x0}..{x1} ({n} values); all prime: {all(isprime(abs(t)) for t in vals)}; distinct: {len(set(map(abs, vals))) == n}; negatives: {sum(1 for t in vals if t < 0)}")
    print(f"  P(x0-1)={int(P.eval(x0-1))} ({fac(int(P.eval(x0-1)))})  P(x1+1)={int(P.eval(x1+1))} ({fac(int(P.eval(x1+1)))})")
    b = binomial_basis(vals)
    print(f"binomial basis on window b_j=Delta^j P(x0): {b}")
    print("  b_j factorizations:", [fac(t) for t in b])
    print("  b_j mod 2,3,5,7:", [(t % 2, t % 3, t % 5, t % 7) for t in b])
    print(f"  leading b_d = {b[d]} = d!*a_d; constant d-th difference")
    c = -F(coeffs[1]) / (d*F(coeffs[0]))
    shifted = Poly(expr.subs(x, x + c), x, domain='QQ')
    print(f"centered at x={c} (root centroid): {shifted.as_expr()}")
    print("  centroid position inside window (0=left,1=right):", float((c - x0)/(x1 - x0)))
    rr = [float(r) for r in real_roots(P)]
    print(f"real roots: {[round(r,3) for r in rr]}  (of {d}); inside window: {sum(1 for r in rr if x0 <= r <= x1)}")
    D = discriminant(P.as_expr() * den, x)
    print(f"discriminant of {den}*P: {D} = {fac(D)}")
    if d == 2:
        a2, a1, a0 = [F(t) for t in coeffs]
        Dq = (a1*a1 - 4*a2*a0); Dn = Dq * den * den
        print(f"  quadratic: 4aP = (2ax+b)^2 - D with D={Dn} = {fac(Dn)}; squarefree core {core(abs(int(Dn)))} sign {'-' if Dn<0 else '+'}")
    try:
        G = galois_group(P.as_expr()*den, x)
        print("Galois group:", G[0], "(order", G[0].order(), ") max transitive:", G[1])
    except Exception as e:
        print("Galois group: n/a", e)
    av = [abs(t) for t in vals]
    print(f"values: min {min(av)}  max {max(av)}  bits {min(av).bit_length()}..{max(av).bit_length()}")
    print("  last decimal digits:", {dgt: sum(1 for t in av if t % 10 == dgt) for dgt in (1,3,7,9)})
    print("  last hex digits:", {h: sum(1 for t in av if t % 16 == h) for h in range(1,16,2)})
    for m in (3,4,5,7,8,9,11,12,13,16,24,40):
        hit = sorted(set(t % m for t in av))
        allowed = [r for r in range(m) if math.gcd(r, m) == 1]
        if len(hit) < len(allowed):
            print(f"  mod {m}: only residues {hit} of allowed {allowed}")
    for p in primerange(3, 70):
        hit = sorted(set(t % p for t in vals))
        if len(hit) <= p//2:
            print(f"  mod {p}: values hit {len(hit)} of {p-1} nonzero residues")
    gaps = [vals[i+1]-vals[i] for i in range(n-1)]
    dd = gaps
    for _ in range(d-1): dd = [dd[i+1]-dd[i] for i in range(len(dd)-1)]
    print(f"  {d}-th difference constant: {set(dd)}")
    s = stats(vals); bl = baseline(vals)
    print("  value statistics vs random primes of the same size (observed | expected +- sd | z):")
    for k in s:
        m, sd = bl[k]; z = (s[k]-m)/sd if sd else float('nan')
        flag = "  <-- notable" if abs(z) >= 2.5 else ""
        print(f"    {k:26s} {s[k]:8.2f} | {m:7.2f} +- {sd:5.2f} | {z:+5.1f}{flag}")
    print("  binary of the first 6 |values|:", [bin(t)[2:] for t in av[:6]])
    print("  hex of the first 6 |values|:", [format(t, 'x') for t in av[:6]])
