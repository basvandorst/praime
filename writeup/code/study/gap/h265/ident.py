# Idea 42, item 1: what IS the parity object, exactly? All integer arithmetic.
import json, sys
from math import isqrt

N = 20000

# smallest prime factor sieve -> exponent patterns
spf = list(range(N+1))
for p in range(2, isqrt(N)+1):
    if spf[p] == p:
        for q in range(p*p, N+1, p):
            if spf[q] == q: spf[q] = p

def expo(n):
    e = {}
    while n > 1:
        p = spf[n]; c = 0
        while n % p == 0: n //= p; c += 1
        e[p] = c
    return e

d = [0]*(N+1); d[0] = 0
for n in range(1, N+1):
    t = 1
    for p, c in expo(n).items(): t *= (c+1)
    d[n] = t

# classification of each n
oneodd = [0]*(N+1)    # exactly one odd exponent  -> counted by A
one1mod4 = [0]*(N+1)  # exactly one exponent = 1 mod 4, rest even -> T increment
one3mod4 = [0]*(N+1)  # exactly one exponent = 3 mod 4, rest even -> B
sq4 = [0]*(N+1)       # square with d(n) = 1 mod 4
for n in range(1, N+1):
    e = expo(n); ex = list(e.values())
    odd = [c for c in ex if c % 2 == 1]
    if len(odd) == 1:
        oneodd[n] = 1
        if odd[0] % 4 == 1: one1mod4[n] = 1
        else: one3mod4[n] = 1
    if all(c % 2 == 0 for c in ex) and d[n] % 4 == 1: sq4[n] = 1

# running sums
def run(v):
    out = [0]*(N+1); s = 0
    for n in range(1, N+1):
        s += v[n]; out[n] = s
    return out
A_cls = run(oneodd); T1 = run(one1mod4); B = run(one3mod4); S4 = run(sq4)

# A(Y) computed independently as #{(q,m): q prime, q m^2 <= Y}
prime = [False]*(N+1)
for n in range(2, N+1):
    prime[n] = (spf[n] == n)
pi = [0]*(N+1); c = 0
for n in range(1, N+1):
    if prime[n]: c += 1
    pi[n] = c
def A_direct(Y):
    s = 0; m = 1
    while m*m <= Y:
        s += pi[Y//(m*m)]; m += 1
    return s

# D, D_half, T
D = run(d)
def Dhalf(Y):
    s = 0; a = 1
    while a*a <= Y:
        s += Y//a; a += 1
    return s
Tv = [0]*(N+1); s = 0
for n in range(1, N+1):
    s += -(-d[n]//2); Tv[n] = s   # ceil(d/2)

res = {}
# A_direct == A_cls (representation lemma: exactly one odd exponent <-> one representation)
f = [Y for Y in range(1, N+1) if A_direct(Y) != A_cls[Y]]
res['A_direct_vs_oneodd_failures'] = len(f)
# hyperbola identity and D mod 2
f = [Y for Y in range(1, N+1) if D[Y] != 2*Dhalf(Y) - isqrt(Y)**2]
res['hyperbola_failures'] = len(f)
f = [Y for Y in range(1, N+1) if (D[Y] - isqrt(Y)) % 2 != 0]
res['D_eq_sqrt_mod2_failures'] = len(f)
# P2(a): D_half - T = s(s-1)/2
f = [Y for Y in range(1, N+1) if Dhalf(Y) - Tv[Y] != isqrt(Y)*(isqrt(Y)-1)//2]
res['P2a_failures'] = len(f); res['P2a_first'] = f[:5]
# P2(b): T = A + B + S4 mod 2
f = [Y for Y in range(1, N+1) if (Tv[Y] - A_cls[Y] - B[Y] - S4[Y]) % 2 != 0]
res['P2b_failures'] = len(f); res['P2b_first'] = f[:5]
# P1: literal identity T = A mod 2 (and D_half = A mod 2)
f1 = [Y for Y in range(1, N+1) if (Tv[Y] - A_cls[Y]) % 2 != 0]
f2 = [Y for Y in range(1, N+1) if (Dhalf(Y) - A_cls[Y]) % 2 != 0]
res['P1_T_vs_A_failures'] = len(f1); res['P1_T_vs_A_first'] = f1[:6]
res['P1_Dhalf_vs_A_failures'] = len(f2); res['P1_Dhalf_vs_A_first'] = f2[:6]
res['P1_T_vs_A_rate'] = f"{len(f1)}/{N}"
# size of the correction terms
for Y in [10**3, 10**4, 20000]:
    res[f'B({Y})'] = B[Y]; res[f'S4({Y})'] = S4[Y]; res[f'A({Y})'] = A_cls[Y]; res[f'pi({Y})'] = pi[Y]
print(json.dumps(res, indent=1))
json.dump(res, open('ident.json','w'), indent=1)
