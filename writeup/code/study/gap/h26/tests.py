# gapH26: three quick tests.  (1) Kronecker-Hurwitz relation check; (2) 2^omega(n) = #{x: x^2 = 1 mod n}
# window count as a lattice count on the parabola x^2 = k n, hull vertices vs hyperbola; (3) circle vs hyperbola hull vertices.
import math, sys
from fractions import Fraction
from sympy import divisors, factorint, isprime

def hurwitz(N):
    # H(N): weighted count of positive definite forms of discriminant -N (N>0), N = 0 or 3 mod 4
    if N % 4 not in (0, 3): return Fraction(0)
    tot = Fraction(0)
    a = 1
    while 3*a*a <= N + 1:
        for b in range(-a, a+1):
            num = b*b + N
            if num % (4*a): continue
            c = num // (4*a)
            if c < a: continue
            if abs(b) == a and b < 0: continue
            if a == c and b < 0: continue
            w = Fraction(1)
            if a == c and b == 0: w = Fraction(1, 2)
            if a == c and abs(b) == a: w = Fraction(1, 3)
            tot += w
        a += 1
    return tot

def test_KH(nmax=40):
    bad = 0
    for n in range(1, nmax+1):
        if int(math.isqrt(n))**2 == n: continue   # avoid H(0)
        lhs = sum(hurwitz(4*n - t*t) for t in range(-2*int(math.isqrt(n))-1, 2*int(math.isqrt(n))+2) if 4*n - t*t > 0)
        rhs = 2*sum(divisors(n)) - sum(min(d, n//d) for d in divisors(n))
        if lhs != rhs: bad += 1; print("KH mismatch", n, lhs, rhs)
    print("Kronecker-Hurwitz checked n<=%d non-square: mismatches %d" % (nmax, bad))

def test_roots(p, h):
    # sum_{n in W odd} 2^omega(n) vs #{(x,n): n in W odd, 0<=x<n, x^2 = 1 mod n}
    W = [n for n in range(p+1, p+h+1) if n % 2]
    lhs = sum(2**len(factorint(n)) for n in W)
    rhs = sum(sum(1 for x in range(n) if (x*x-1) % n == 0) for n in W)
    return lhs, rhs

def hull_vertices(pts):
    # upper hull of the points (monotone chain), returns vertex count
    def cross(o, a, b): return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0])
    up = []
    for q in pts:
        while len(up) >= 2 and cross(up[-2], up[-1], q) >= 0: up.pop()
        up.append(q)
    return len(up)

def hulls(p):
    A = math.isqrt(p)
    hyp = [(a, p // a) for a in range(1, A+1)]                    # under ab <= p, a <= sqrt p
    circ = [(a, math.isqrt(p - a*a)) for a in range(0, A+1)]       # under a^2+b^2 <= p
    par = [(k, math.isqrt(k*p)) for k in range(1, p+1)] if p <= 4_000_000 else None   # under x^2 <= k p
    out = {"hyp": hull_vertices(hyp), "circ": hull_vertices(circ)}
    if par: out["par"] = hull_vertices(par)
    return out

if __name__ == "__main__":
    test_KH(40)
    for (p, h) in [(10**5+1, 40), (10**6+3, 40)]:
        print("roots-of-unity identity p=%d h=%d:" % (p, h), test_roots(p, h))
    for p in [10**6, 4*10**6, 10**8, 10**10]:
        r = hulls(p)
        s = "p=%.0e hyperbola vertices %d (p^(1/3) ln sqrt p = %.0f), circle vertices %d (p^(1/3) = %.0f)" % (
            p, r["hyp"], p**(1/3)*math.log(math.sqrt(p)), r["circ"], p**(1/3))
        if "par" in r: s += ", parabola x^2=kp vertices %d (p^(2/3) = %.0f)" % (r["par"], p**(2/3))
        print(s)
