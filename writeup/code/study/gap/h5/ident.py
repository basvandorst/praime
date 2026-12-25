# Identities, brute force. PP(W) = prime powers in W=(p,p+h].
# (A) PP ≡ C(W) = #{u<v, gcd=1, uv in W} (mod 2)
# (B) C(W) = sum_e mu(e) S_e, S_e = #{a<b : p < e^2 ab <= p+h}; mod 2 also with |mu(e)|
# (C) PP ≡ C_small(p mod u^2, u<=z; h) + C_large (mod 2), C_large = #{(n,u): n in W, z<u<sqrt n, u unitary divisor of n}
import random, math, sys
from sympy import factorint, divisors, isprime, primerange
from sympy.ntheory import mobius
def is_pp(n): return len(factorint(n)) == 1
def unitary_divs(n): return [u for u in divisors(n) if math.gcd(u, n//u) == 1]
def C_direct(p, h): return sum(1 for n in range(p+1, p+h+1) for u in unitary_divs(n) if u*u < n)
def S_e(p, h, e):
    c = 0; e2 = e*e
    a = 1
    while e2*a*a < p + h:
        lo = p // (e2*a); hi = (p+h)//(e2*a)  # b in (p/(e2 a), (p+h)/(e2 a)], b > a
        c += max(0, hi - max(lo, a)); a += 1
    return c
def C_small_res(res, h, z):
    # res[u] = p mod u^2 for u <= z. Count (n=p+d, u): d in 1..h, u<=z, u | n, gcd(u, n/u)=1 (u<sqrt n assumed: z^2 < p)
    c = 0
    for u in range(1, z+1):
        r = res[u]
        for d in range(1, h+1):
            m = (r + d) % (u*u)
            if m % u == 0 and math.gcd(u, m//u) == 1: c += 1
    return c
def C_large(p, h, z): return sum(1 for n in range(p+1, p+h+1) for u in unitary_divs(n) if u > z and u*u < n)
random.seed(1); fails = [0,0,0,0]; N = 0
for _ in range(400):
    p = random.randint(2000, 200000); h = random.randint(1, 60); z = random.randint(1, int(math.isqrt(p))-1)
    PP = sum(1 for n in range(p+1, p+h+1) if is_pp(n))
    C = C_direct(p, h)
    if (PP - C) % 2: fails[0] += 1
    E = math.isqrt(p+h)
    SB = sum(mobius(e) * S_e(p, h, e) for e in range(1, E+1)); SB2 = sum(abs(mobius(e)) * S_e(p, h, e) for e in range(1, E+1))
    if SB != C: fails[1] += 1
    if (SB2 - C) % 2: fails[2] += 1
    res = {u: p % (u*u) for u in range(1, z+1)}
    cs = C_small_res(res, h, z); cl = C_large(p, h, z)
    if (cs + cl - PP) % 2 or cs + cl != C: fails[3] += 1
    N += 1
print("cases", N, "fails: (A) PP≡C", fails[0], "(B) C = sum mu S_e", fails[1], "(B') mod 2 with |mu|", fails[2], "(C) PP ≡ C_small(res)+C_large, and C_small+C_large = C", fails[3])
