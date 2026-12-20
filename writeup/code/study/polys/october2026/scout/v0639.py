from sympy import divisor_sigma, isprime, factorint
N=200000
import numpy as np
s=np.zeros(N+200,dtype=np.int64)
for d in range(1,N+200):
    s[2*d::d]+=d
for m in range(1,6):
    k=12*m
    out=[(n,factorint(n),factorint(n+k)) for n in range(4,N) if not isprime(n) and s[n]==s[n+k]]
    print(m,len(out),out[:6])
