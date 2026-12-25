# H1: window recursion by parity of a,b (mod 2 form) checked by brute force; ops of odd-odd window hull vs full.
# H2: hull cost of the hyperbola band a in (sqrt x/K, sqrt x] vs the (u,v) shell u = sqrt(p+v^2), v <= V, same pairs.
import sys, random
from math import isqrt
import hull as H

def P_brute(p, h):           # #{a<b: ab in (p,p+h]}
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
def sqodd(p, h):             # odd squares in (p, p+h]
    return sum(1 for u in range(isqrt(p)+1, isqrt(p+h)+1) if u*u > p and u % 2 == 1)

# recursion mod 2: P(W) = Poo(W) + 2 Poo(W/2) + sqodd(W/2) + P(W/4), W/2 = (p/2,(p+h)/2] etc. (exact in integers)
def win_div(p, h, m):        # the integers n with n*m in (p, p+h] : (p//m, (p+h)//m]
    return p//m, (p+h)//m - p//m
def P_rec(p, h):
    lo2, h2 = win_div(p, h, 2); lo4, h4 = win_div(p, h, 4)
    return Poo_brute(p, h) + 2*Poo_brute(lo2, h2) + sqodd(lo2, h2) + (P_rec(lo4, h4) if h4 > 0 and lo4 > 0 else P_brute(lo4, h4))

random.seed(1); bad = 0
for _ in range(300):
    p = random.randrange(10**5, 10**6); h = random.choice([1, 2, 5, 10, 30, 100])
    if P_rec(p, h) != P_brute(p, h): bad += 1
print("H1 recursion exact: 300 windows, failures", bad)

# ops: odd-odd window count via hull (sum over odd a of floor(((p+h)/a + 1)/2) - ... ) vs full pair count via hull
def hull_sum_floor(Y, lo, hi):      # sum_{a=lo}^{hi} floor(Y/a)
    fl, inside, steeper = H.hyperbola(Y)
    return H.hull_count(lo, hi, fl, inside, steeper)
def ops_of(fn):
    H.Stat.ops = 0; v = fn(); return v, H.Stat.ops
for x in (10**8, 10**10, 10**12):
    p = x + 12345; h = 20
    A1, A2 = isqrt(p), isqrt(p+h)
    # full window pair count: F(p+h) - F(p) minus diagonal
    v, o_full = ops_of(lambda: hull_sum_floor(p+h, 1, A2) - hull_sum_floor(p, 1, A1))
    # odd-odd: a odd <= A: #{b odd: ab <= Y} = floor((Y/a + 1)/2) = floor((Y + a)/(2a)); convex in a: use curve g(a) = (Y+a)/(2a) = Y/(2a) + 1/2.
    # sum over odd a = sum over a' with a = 2a'-1: floor((Y + 2a' - 1)/(2(2a'-1))): hyperbola-type in a' : implement via predicates
    def oo_sum(Y, A):
        # count pairs (a odd <= A, b odd, ab <= Y) = sum_{a odd<=A} floor((Y/a+1)/2); write a = 2t-1, t=1..(A+1)//2
        T = (A+1)//2
        def fl(t): a = 2*t-1; return (Y + a)//(2*a)
        def inside(t, y): a = 2*t-1; return y*2*a <= Y + a            # y <= (Y+a)/(2a)
        def steeper(t, dx, dy):                                         # |g'(t)| > dy/dx, g(t) = (Y+2t-1)/(2(2t-1)) = Y/(2(2t-1)) + 1/2; g' = -Y/(2t-1)^2
            a = 2*t-1; return Y*dx > dy*a*a
        return H.hull_count(1, T, fl, inside, steeper)
    v2, o_oo = ops_of(lambda: oo_sum(p+h, A2) - oo_sum(p, A1))
    print("x=%g full-window ops %d  odd-odd-window ops %d  ratio %.2f  (ops/x^(1/3): %.1f, %.1f)" % (x, o_full, o_oo, o_oo/o_full, o_full/x**(1/3), o_oo/x**(1/3)))

# H2: band hull vs (u,v) shell
print("H2")
for x in (10**8, 10**10, 10**12):
    p = x + 12345; h = 20
    for K in (2, 8):
        A2 = isqrt(p+h); A0 = A2 // K
        vb, o_band = ops_of(lambda: hull_sum_floor(p+h, A0+1, A2) - hull_sum_floor(p, A0+1, isqrt(p)))
        # (u,v) shell: pairs a<b with a in (A0, sqrt]: u=(a+b)/2, v=(b-a)/2 (same parity a,b); count #{(u,v): u^2-v^2 in W, v>=1, u-v > A0}
        # = sum over v of [#u: u^2 <= p+h+v^2] - [#u: u^2 <= p+v^2] restricted to u - v > A0 (u >= v + A0 + 1).
        # Use hull on g(w) = sqrt(Y + (V-w)^2) (convex decreasing in w) for w in [0, V]: sum floor(g) counts u <= sqrt(Y+v^2).
        V = (A2*(K*K-1))//(2*K) + 2
        def shell(Y):
            def fl(w): v = V - w; return isqrt(Y + v*v)
            def inside(w, y): v = V - w; return y*y <= Y + v*v
            def steeper(w, dx, dy): v = V - w; return v*v*dx*dx > dy*dy*(Y + v*v)
            return H.hull_count(0, V, fl, inside, steeper)
        vs, o_shell = ops_of(lambda: shell(p+h) - shell(p))
        print("x=%g K=%d band ops %d  (u,v)-shell ops %d  ratio shell/band %.2f  [band count %d]" % (x, K, o_band, o_shell, o_shell/max(o_band,1), vb))
