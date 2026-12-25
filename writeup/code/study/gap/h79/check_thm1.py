# Theorem 1 check: PP(p,p+h] mod 2 vs sum over squarefree s of D_half differences, own code, no hull.
import random, math, numpy as np
from sympy import primerange, isprime, integer_nthroot, factorint
random.seed(79)
def isqrt(n): return math.isqrt(n)
def D(Y):  # sum_{m<=Y} tau(m) by hyperbola, numpy
    if Y <= 0: return 0
    r = isqrt(Y); a = np.arange(1, r+1, dtype=np.int64)
    return int(2*np.sum(Y//a) - r*r)
def Dhalf(Y):  # #{(a,b): a<b, ab<=Y}
    if Y <= 0: return 0
    return (D(Y) - isqrt(Y))//2
def sqfree(s):
    for q in range(2, isqrt(s)+1):
        if s % (q*q) == 0: return False
    return True
def PP(p, h):  # prime powers in (p, p+h]
    c = 0
    for n in range(p+1, p+h+1):
        f = factorint(n)
        if len(f) == 1: c += 1
    return c
def rhs(p, h):
    x = p + h; tot = 0; rows = 0
    for s in range(1, isqrt(x)+1):
        N2, N1 = x//(s*s), p//(s*s)
        if N2 == N1: continue
        if not sqfree(s): continue
        rows += 1
        tot += Dhalf(N2) - Dhalf(N1)
    return tot % 2, rows
mism = 0; tested = 0; rowsum = 0
for t in range(300):
    p = random.randint(10**6, 10**9); h = random.randint(1, 1000)
    L = PP(p, h) % 2; R, rows = rhs(p, h)
    tested += 1; rowsum += rows
    if L != R: mism += 1; print("MISMATCH", p, h, L, R)
print("tested", tested, "mismatches", mism, "mean rows", rowsum/tested)
# small exhaustive check too
m2 = 0
for p in range(1, 400):
    for h in range(1, 40):
        if PP(p,h)%2 != rhs(p,h)[0]: m2 += 1
print("exhaustive p<400,h<40 mismatches", m2)
