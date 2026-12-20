import gmpy2, time, sys
from gmpy2 import mpz
L=[2208,2816,3168,3189,3912,20909,34350,42294,42665,44685,48150,54792,55182,59973]
def proth(k,n):
    N=k*mpz(2)**n+1
    for a in (3,5,7,11,13,17,19,23):
        if gmpy2.jacobi(a,N)==-1: return gmpy2.powmod(a,(N-1)//2,N)==N-1
for m in L:
    t=time.time()
    r=proth(3,m)
    s=proth(9,m-1) if r else None
    print(m,'3*2^m+1',r,'9*2^(m-1)+1',s,round(time.time()-t,1),flush=True)
