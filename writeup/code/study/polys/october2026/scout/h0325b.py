import gmpy2, time, sys, numpy as np
from gmpy2 import mpz
start,stop=int(sys.argv[1]),int(sys.argv[2])
P=mpz(1); p=2
while p<=7723: P*=p; p=int(gmpy2.next_prime(p))
k=10**21+1245; Y1=k*P; y=Y1+1
small=[q for q in range(2,7724) if gmpy2.is_prime(q)]
import os
C='/tmp/prime/scout/h0325.npz'
if os.path.exists(C):
    D=np.load(C); ds=[int(x) for x in D['ds']]; Q=D['Q']; R=D['R']; R2=D['R2']
else:
    from sympy import factorint
    ds=[]
    for d in range(7724,3000000,2):
        if not gmpy2.is_prime(d+1): continue
        f=factorint(d)
        if max(f)<=7723 and max(f.values())==1: ds.append(d)
    sv=np.ones(10**7,dtype=bool); sv[:2]=False
    for i in range(2,3163):
        if sv[i]: sv[i*i::i]=False
    Q=np.nonzero(sv)[0]; Q=Q[Q>7723].astype(np.int64)
    R=np.array([int(Y1%int(q)) for q in Q],dtype=np.int64)
    R2=(R*R)%Q
    np.savez(C,ds=np.array(ds,dtype=np.int64),Q=Q,R=R,R2=R2)
print('d count',len(ds),'sieve primes',len(Q),flush=True)
t=time.time(); tested=0
for idx in range(start,min(stop,len(ds))):
    d=ds[idx]
    dm=np.int64(d)%Q
    v=(R2-(R*dm)%Q+(dm*dm)%Q+dm)%Q
    if not v.all(): continue
    M=Y1//d; z=(M*M-M+1)*d+1
    tested+=1
    if gmpy2.is_strong_prp(z,3):
        print('FOUND idx',idx,'d',d,'zdigits',len(str(z)),flush=True); break
    if time.time()-t>95: print('stop at idx',idx,'tested',tested); break
else: print('range done',tested)
