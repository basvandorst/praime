import random
from math import isqrt, log
import hull as H
def ops_of(fn):
    H.Stat.ops = 0; v = fn(); return v, H.Stat.ops
def hull_sum_floor(Y, lo, hi):
    fl, inside, steeper = H.hyperbola(Y); return H.hull_count(lo, hi, fl, inside, steeper)
def oo_sum(Y, lo, hi):      # odd a in [lo,hi], odd b, ab<=Y
    t0, t1 = (lo+2)//2, (hi+1)//2
    def fl(t): a = 2*t-1; return (Y + a)//(2*a)
    def inside(t, y): a = 2*t-1; return y*2*a <= Y + a
    def steeper(t, dx, dy): a = 2*t-1; return Y*dx > dy*a*a
    return H.hull_count(t0, t1, fl, inside, steeper)
def shell(Y, V):
    def fl(w): v = V - w; return isqrt(Y + v*v)
    def inside(w, y): v = V - w; return y*y <= Y + v*v
    def steeper(w, dx, dy): v = V - w; return v*v*dx*dx > dy*dy*(Y + v*v)
    return H.hull_count(0, V, fl, inside, steeper)
h = 20
for x in (3*10**11 + 777, 7*10**13 + 333):
    p = x; A2 = isqrt(p+h); A1 = isqrt(p)
    res = {}
    for K in (2, 4, 32):
        A0 = A2 // K
        _, ob = ops_of(lambda: hull_sum_floor(p+h, A0+1, A2) - hull_sum_floor(p, A0+1, A1))
        V = (A2*(K*K-1))//(2*K) + 2
        _, osh = ops_of(lambda: shell(p+h, V) - shell(p, V))
        _, ooo = ops_of(lambda: oo_sum(p+h, A0+1, A2) - oo_sum(p, A0+1, A1))
        res[K] = ob
        print("x=%g K=%d band %d shell/band %.3f oddodd/band %.3f" % (x, K, ob, osh/ob, ooo/ob))
    print("  P1: ops(4)/ops(2) = %.3f  ops(32)/ops(4) = %.3f" % (res[4]/res[2], res[32]/res[4]))
# P4
def P_brute(p, h):
    c = 0
    for n in range(p+1, p+h+1):
        a = 1
        while a*a < n:
            if n % a == 0: c += 1
            a += 1
    return c
def Poo_brute(p, h):
    c = 0
    for n in range(p+1, p+h+1):
        if n % 2 == 0: continue
        a = 1
        while a*a < n:
            if n % a == 0: c += 1
            a += 2
    return c
def sqodd(p, h): return sum(1 for u in range(isqrt(p)+1, isqrt(p+h)+1) if u*u > p and u % 2 == 1)
def P_rec(p, h):
    if h <= 0: return 0
    if p < 64: return P_brute(p, h)
    tot = Poo_brute(p, h); m = 2
    while (p+h)//m > p//m:
        tot += 2*Poo_brute(p//m, (p+h)//m - p//m) + sqodd(p//m, (p+h)//m - p//m); m *= 2
    return tot + P_rec(p//4, (p+h)//4 - p//4)
random.seed(7); bad = 0
for _ in range(300):
    p = random.randrange(10**5, 10**6); hh = random.choice([1, 2, 5, 10, 30, 100])
    if P_rec(p, hh) != P_brute(p, hh): bad += 1
print("P4 recursion failures:", bad, "of 300")
