from sympy import primerange
from math import gcd
def v(n,p):
    c=0
    while n%p==0: n//=p; c+=1
    return c
N=1; D=1; S=0; worst=99; worstn=None; bad4=0; n=0
for p in primerange(2,2000):
    n+=1
    S += v(p*p+1,5) - v(p-1,5)
    if n>2 and S<worst: worst=S; worstn=(n,p)
    if n<=300:
        N*=p*p+1; D*=p-1; g=gcd(N,D); N//=g; D//=g
        if n>2 and not (N%100==25): print("FAIL ends25 at n",n,N%100)
        if N%4!=1: bad4+=1
print("primes:",n,"min 5-adic excess S(n) for n>2:",worst,"at",worstn,"final S:",S)
print("numerator mod 4 != 1 count (n<=300):",bad4)
