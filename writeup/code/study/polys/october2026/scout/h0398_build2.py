import sys,json,time,math
import numpy as np
import gmpy2
from gmpy2 import mpz,powmod,gcd
from sympy import primerange
m=int(sys.argv[1]); t0=int(sys.argv[2]); L=int(sys.argv[3])
ch={int(k):v for k,v in json.load(open('h0398_cover.json')).items()}
P=math.prod(ch); res=[]; mods=[]
for p,b in ch.items():
    res.append(((b-1)*pow(10,-(m+1),p))%p); mods.append(p)
from sympy.ntheory.modular import crt
A0=int(crt(mods,res)[0])
T=10**m; T1=T*10
small=list(primerange(7,1000000))
sieve=np.ones(L,dtype=bool)
for q in small:
    if q in ch: continue
    a=(A0*T+1)%q; d=(P*T)%q
    if d==0: continue
    r=(-a*pow(d,-1,q))%q
    s=(r-t0)%q
    sieve[s::q]=False
SP=mpz(1)
for q in primerange(2,100000): SP*=q
def composite(x):
    g=gcd(x,SP)
    if g>1 and g<x: return True
    return powmod(2,x-1,x)!=1
cov=list(ch.items())
start=time.time(); Tm=mpz(T); T1m=mpz(T1)
for i in np.nonzero(sieve)[0]:
    if time.time()-start>105: print('timeout at t',t0+i); break
    t=t0+int(i); A=mpz(A0+t*P); N=A*Tm+1
    if powmod(2,N-1,N)!=1: continue
    B=A*T1m+1; bad=None
    if not composite(B): bad='c0'
    Bm={p:int(B%p) for p,_ in cov}
    ntest=0
    for k in range(1,m+1):
        if bad: break
        for c in range(1,10):
            if any((Bm[p]+c*pow(10,k,p))%p==0 for p,_ in cov): continue
            ntest+=1
            if not composite(B+c*mpz(10)**k): bad=('zero',k,c); break
    sA=str(A)
    if bad is None:
        for j in range(1,len(sA)):
            for c in '0123456789':
                if not composite(mpz(sA[:j]+c+sA[j:])*Tm+1): bad=('A',j,c); break
            if bad: break
    print('t',t,'digits',len(str(N)),'bad',bad,'ntest',ntest,round(time.time()-start,1),flush=True)
    if bad is None: print('FOUND t=',t); break
