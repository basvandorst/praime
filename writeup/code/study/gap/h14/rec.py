# 2-adic recursion for D(x) mod 4 and numerical checks of the identities.
import math, sys
def isqrt(n): return math.isqrt(n)
def D(x):            # sum_{n<=x} d(n), hyperbola, O(sqrt x)
    N = isqrt(x); return 2*sum(x//a for a in range(1, N+1)) - N*N
def Doo(x):          # #{a odd, b odd, ab<=x}
    return sum((x//a + 1)//2 for a in range(1, isqrt(x)+1, 2) ) * 0 + sum(((x//a)+1)//2 for a in range(1, x+1, 2))
def Do(x):           # #{a odd, ab<=x}
    return sum(x//a for a in range(1, x+1, 2))
def Do_par(x):       # D_o(x) mod 2 by the trivial recursion: D_o(y) = D_oo(y) + D_o(y/2), D_oo(y) ≡ ceil(N(y)/2)
    s = 0
    while x >= 1:
        N = isqrt(x); s += (N+1)//2; x //= 2
    return s & 1
bad = 0
for x in range(1, 3001):
    # identity: D(x) = D_oo(x) + 2 D_o(x//2) + D(x//4)
    if D(x) != Doo(x) + 2*Do(x//2) + D(x//4): bad += 1
    if Do(x) % 2 != Do_par(x): bad += 1
    N = isqrt(x)
    if Doo(x) % 2 != ((N+1)//2) % 2: bad += 1
    if D(x) % 2 != N % 2: bad += 1
print("identity checks x<=3000, failures:", bad)
# recursion for D mod 4: D(x) ≡ Doo(x) + 2 Do_par(x//2) + D(x//4)  (mod 4); Doo mod 4 needs Soo := #{a<b odd, ab<=x} mod 2
def Soo_par(x):      # #{a<b, both odd, ab<=x} mod 2 : sum over odd a<=N of #{odd b in (a, x/a]}
    N = isqrt(x); s = 0
    for a in range(1, N+1, 2):
        s += (x//a + 1)//2 - (a+1)//2
    return s & 1
def Dmod4_rec(x):
    if x <= 0: return 0
    N = isqrt(x); odd_sq = (N+1)//2
    doo = (2*Soo_par(x) + odd_sq) % 4
    return (doo + 2*Do_par(x//2) + Dmod4_rec(x//4)) % 4
bad = sum(1 for x in range(1, 20001) if Dmod4_rec(x) != D(x) % 4)
print("D mod 4 recursion vs direct, x<=20000, failures:", bad)
