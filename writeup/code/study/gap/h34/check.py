"""Second check: S_W = #{(s,a,b): s squarefree, a<b, s^2 a b in W} counted three ways (slice by s, by a, by n),
and compared with PP(W) mod 2 (prime powers), at Y ~ 1e5 (plain integers, sympy ground truth)."""
import sys, random
from math import isqrt
import sympy

def sqfree(s):
    return all(e == 1 for e in sympy.factorint(s).values()) if s > 1 else True

def by_n(p, h):
    tot = 0
    for n in range(p+1, p+h+1):
        for s in range(1, isqrt(n)+1):
            if n % (s*s) or not sqfree(s): continue
            m = n // (s*s)
            for a in range(1, isqrt(m)+1):
                if m % a == 0 and a < m // a: tot += 1
    return tot

def by_s(p, h):
    def Dh(N):
        return sum(N//a - a for a in range(1, isqrt(N)+1))
    tot = 0
    for s in range(1, isqrt(p+h)+1):
        if not sqfree(s): continue
        tot += Dh((p+h)//(s*s)) - Dh(p//(s*s))
    return tot

def by_a(p, h):
    tot = 0
    for a in range(1, p+h+1):
        # window numbers divisible by a
        lo = (p // a + 1) * a
        for n in range(lo, p+h+1, a):
            m = n // a  # = s^2 b, need b > a, s squarefree
            for s in range(1, isqrt(m)+1):
                if m % (s*s) == 0 and sqfree(s) and m // (s*s) > a: tot += 1
    return tot

def pp(p, h):
    return sum(1 for n in range(p+1, p+h+1) if len(sympy.factorint(n)) == 1)

random.seed(34)
bad = 0; rows = []
for trial in range(12):
    p = random.randint(50_000, 120_000); h = random.choice([1, 5, 20, 50])
    n_, s_, a_ = by_n(p, h), by_s(p, h), by_a(p, h)
    par = pp(p, h) % 2
    ok = (n_ == s_ == a_) and (n_ % 2 == par)
    bad += not ok
    rows.append((p, h, n_, s_, a_, par, ok))
for r in rows: print(r)
print("failures:", bad)
