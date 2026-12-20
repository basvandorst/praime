import gmpy2
from sympy import primerange
for name,p in [('pal1888529',gmpy2.mpz(10)**1888529-gmpy2.mpz(10)**944264-1),('pal474501',gmpy2.mpz(10)**474500+999*gmpy2.mpz(10)**237249+1)]:
    f=[q for q in primerange(2,300000) if p%q==0]
    print(name,'small factors <3e5:',f)
