# Window identity: #{a<b: ab in (p,p+h]} mod 2 == #{n in (p,p+h] : d(n) ≡ 2 mod 4} mod 2 ; plus the structure of d(n) ≡ 2 mod 4.
import math, random, sympy
def d(n): return sympy.divisor_count(n)
def pairs_lt(p, h):   # a<b, ab in (p, p+h]
    c = 0
    for n in range(p+1, p+h+1):
        dn = d(n); sq = math.isqrt(n)**2 == n
        c += (dn - sq)//2
    return c
def two_mod4(p, h): return sum(1 for n in range(p+1, p+h+1) if d(n) % 4 == 2)
def is_type(n):      # n = q^e m^2, q prime not dividing m, e ≡ 1 mod 4
    f = sympy.factorint(n); odd = [(q,e) for q,e in f.items() if e % 2]
    return len(odd) == 1 and odd[0][1] % 4 == 1
random.seed(1); bad = 0; bad2 = 0
for _ in range(300):
    p = random.randint(10**4, 10**6); h = random.randint(1, 60)
    if (pairs_lt(p,h) - two_mod4(p,h)) % 2: bad += 1
for n in range(2, 20001):
    if (d(n) % 4 == 2) != is_type(n): bad2 += 1
print("window identity failures (300 windows):", bad, "| d(n)≡2 mod 4 <-> q^e m^2 (e≡1 mod 4) failures n<=20000:", bad2)
dens = sum(1 for n in range(2, 10**6+1) if d(n) % 4 == 2)/10**6
print("density of d(n) ≡ 2 mod 4 up to 1e6: %.4f  (1/mean run length 6.778 = %.4f)" % (dens, 1/6.778))
