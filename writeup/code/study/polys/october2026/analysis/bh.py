from fractions import Fraction as F
from sympy import symbols, Poly, primerange, isprime, mod_inverse
import math
x = symbols('x')
records = [
 ("Euler 40",   x**2 + x + 41, 0, 39),
 ("Ruby 45",    36*x**2 - 810*x + 2753, 0, 44),
 ("KT 46",      -66*x**3 + 3845*x**2 - 60897*x + 251831, 0, 45),
 ("DL49A",      F(3,4)*x**4 + F(1,2)*x**3 - F(4323,4)*x**2 + F(34415,2)*x - 62099, -16, 32),
 ("DL49B",      F(9,4)*x**4 + F(5,2)*x**3 - F(5077,4)*x**2 - F(24951,2)*x - 347, -35, 13),
 ("DL57",       (x**5 - 133*x**4 + 6729*x**3 - 158379*x**2 + 1720294*x - 6823316)/4, 0, 56),
 ("DL58",       F(1,72)*x**6 - F(5,24)*x**5 - F(1493,72)*x**4 + F(1027,8)*x**3 + F(100471,18)*x**2 - F(11971,6)*x - 57347, -42, 15),
 ("Rebert 29",  740*x**2 - 100*x + 3943, -9, 19),
 ("ours 31",    -1280*x**2 + 35520*x - 185789, 0, 30),
 ("ours 30",    5*x**4 - 330*x**3 + 9395*x**2 - 130510*x + 709337, 0, 29),
]
def intpoly(P):
    den = 1
    for c in P.all_coeffs(): den = den*F(c).denominator//math.gcd(den, F(c).denominator)
    return den, [int(F(c)*den) for c in P.all_coeffs()]
def horner(cs, t, m):
    r = 0
    for c in cs: r = (r*t + c) % m
    return r
def value(cs, den, t):
    r = 0
    for c in cs: r = r*t + c
    return r//den
print("BATEMAN-HORN CONSTANT C(P)=prod_{p<3000}(1-w(p)/p)/(1-1/p); zero-free bound; primes among 2000 values around the window")
print(f"{'record':10s} {'n':>3s} {'zero-free<=':>11s} {'C(P)':>6s} {'C/e^g ln(zf)':>13s} {'primes/2000':>11s} {'predicted':>9s}")
for name, expr, x0, x1 in records:
    P = Poly(expr, x, domain='QQ'); n = x1-x0+1
    den, cs = intpoly(P)
    C = 1.0; zf = 1; still = True
    for p in primerange(2, 3000):
        if den % p == 0:
            per = p*p*p if p == 2 else p*p
            w = sum(1 for t in range(per) if value(cs, den, t) % p == 0)/(per//p)
        else:
            w = sum(1 for t in range(p) if horner(cs, t, p) == 0)
        if still and w == 0: zf = p
        elif w > 0: still = False
        C *= (1-w/p)/(1-1/p)
    lo = x0-(2000-n)//2
    vals = [value(cs, den, t) for t in range(lo, lo+2000)]
    primes = sum(1 for v in vals if isprime(abs(v)))
    pred = sum(C/math.log(abs(v)) for v in vals if abs(v) > 2)
    print(f"{name:10s} {n:3d} {zf:11d} {C:6.2f} {C/(1.781*math.log(zf)):13.2f} {primes:11d} {pred:9.0f}")
print("\nPURE-POWER MAPS mod p (P = a(x-c)^d+e mod p), p<=200: (p, image size)")
for name, expr, x0, x1 in records:
    P = Poly(expr, x, domain='QQ'); d = P.degree(); den, cs = intpoly(P); hits = []
    for p in primerange(d+1, 200):
        if den % p == 0: continue
        a = cs[0] % p
        if a == 0: continue
        c = (-cs[1]*mod_inverse(d*a, p)) % p
        vals = [horner(cs, t, p) for t in range(p)]
        e = vals[c % p]
        if all((vals[(t+c) % p]-e-a*pow(t, d, p)) % p == 0 for t in range(p)):
            hits.append((p, len(set(vals))))
    print(f"  {name:10s} {hits}")
