# Second check, plain ints: (1) D mod 4 recursion on random x; (2) exact window identity with the square correction.
import math, random
def d(n):
    c = 0; a = 1
    while a*a <= n:
        if n % a == 0: c += 1 if a*a == n else 2
        a += 1
    return c
def D(x): N = math.isqrt(x); return 2*sum(x//a for a in range(1, N+1)) - N*N
def Do_par(x):
    s = 0
    while x: s += (math.isqrt(x)+1)//2; x //= 2
    return s & 1
def Soo_par(x):
    N = math.isqrt(x); return sum((x//a+1)//2 - (a+1)//2 for a in range(1, N+1, 2)) & 1
def Dmod4(x):
    if x <= 0: return 0
    N = math.isqrt(x); return (2*Soo_par(x) + (N+1)//2 + 2*Do_par(x//2) + Dmod4(x//4)) % 4
random.seed(7); bad = sum(1 for _ in range(200) if Dmod4(x := random.randint(1, 10**6)) != D(x) % 4)
print("D mod 4 recursion, 200 random x <= 1e6, failures:", bad)
bad = 0
for _ in range(300):
    p = random.randint(10**3, 10**5); h = random.randint(1, 40); lhs = 0; rhs = 0
    for n in range(p+1, p+h+1):
        dn = d(n); sq = math.isqrt(n)**2 == n
        lhs += (dn - sq)//2
        rhs += (dn % 4 == 3) if sq else (dn % 4 == 2)
    if (lhs - rhs) % 2: bad += 1
print("window identity (pairs a<b mod 2 = #{d≡2 mod 4, nonsquare} + #{square, d≡3 mod 4} mod 2), 300 windows, failures:", bad)
