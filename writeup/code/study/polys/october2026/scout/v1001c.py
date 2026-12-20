import time
from gmpy2 import mpz, is_prime, gcd, isqrt
from sympy import factorint, primerange, divisor_sigma
def sad_brute(n):
    return sum(d for d in range(2,n) if n%d and ((d%2==1 and ((2*n-1)%d==0 or (2*n+1)%d==0)) or (d%2==0 and (2*n)%d==0)))
def sad_formula(p): return int(divisor_sigma(2*p-1)+divisor_sigma(2*p+1)-4*p)
from sympy import primerange
ok=all(sad_brute(p)==sad_formula(p) for p in primerange(3,1500))
print('SAD formula matches brute force for odd primes <1500:',ok)
P0=64938795534113; print('Vantieghem example Q=',sad_formula(P0),'ratio',sad_formula(P0)/P0)
Pv=3886751667861900743541032780064866451044590313
fx=factorint(2*Pv+1); Qv=int(divisor_sigma(2*Pv-1)+sum(0 for _ in [0]))
def sigma_from_factors(f):
    r=1
    for p,e in f.items(): r*=(p**(e+1)-1)//(p-1)
    return r
x=isqrt(mpz(2*Pv-1)); fxx={p:2*e for p,e in factorint(int(x)).items()}
Qv=sigma_from_factors(fxx)+sigma_from_factors(fx)-4*Pv
print('van Delden: 2P+1 factors',fx,'Q prime',is_prime(Qv),'Q/P=%.10f'%(Qv/Pv))
# construction
Mprimes=[3,5,7,11,13,17,19,23,29,31,37,41,43,47]
exps={3:3,5:2,7:2}
