# (b) density of integers <= x represented by the binary cubic a^3+2b^3 (irreducible), vs x^(2/3); and r_2(45).
import math
x=10**6; M=int(x**(1/3))+2
S=set()
for a in range(-M,M+1):
    for b in range(-M,M+1):
        v=a**3+2*b**3
        if 1<=v<=x: S.add(v)
print("x=1e6: integers represented by a^3+2b^3:",len(S)," x^(2/3)=",round(x**(2/3))," ratio",round(len(S)/x**(2/3),3))
# fraction of window numbers seen: windows (p,p+20] for 1000 random p near 5e5
import random; random.seed(1); seen=0; tot=0
for _ in range(1000):
    p=random.randrange(400000,600000)
    for t in range(1,21):
        tot+=1; seen+= (p+t in S)
print("fraction of window numbers represented:",seen/tot)
def r2(n): return sum(1 for a in range(-math.isqrt(n),math.isqrt(n)+1) for b in range(-math.isqrt(n),math.isqrt(n)+1) if a*a+b*b==n)
print("r_2(45)=",r2(45)," r_2(13)=",r2(13)," r_2(65)=",r2(65), " r_2(117)=",r2(117))
# composites n<=2000, n=1 mod 4, with r_2(n)=8 (same as a prime 1 mod 4)
from sympy import isprime
bad=[n for n in range(5,2001,4) if not isprime(n) and r2(n)==8]
print("composites <=2000, 1 mod 4, with r_2=8:",len(bad),bad[:10])
