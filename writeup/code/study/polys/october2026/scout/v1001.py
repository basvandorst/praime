from sympy import factorint, isprime, divisor_sigma
from gmpy2 import isqrt, mpz
P=3886751667861900743541032780064866451044590313
print('P prime',isprime(P))
a=2*P-1; b=2*P+1
r=isqrt(mpz(a)); print('2P-1 square:',r*r==a,'x=',r)
fx=factorint(int(r)); print('x factors',fx)
import time; t=time.time()
fb=factorint(b,limit=10**6); print('2P+1 partial factors (limit 1e6):',fb, 'time',round(time.time()-t,1))
