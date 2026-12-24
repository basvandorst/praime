# Column sums for all primes p = 1 mod 4 in [x1,x2): S_k = sum (k/p), E_k = sum (2k/p) for odd k <= NMAX; 16 prime groups; per class counts.
import sys, math, numpy as np; from sympy import primerange
x1=int(sys.argv[1]); x2=int(sys.argv[2]); NMAX=int(float(sys.argv[3])); out=sys.argv[4]
Q=np.array([p for p in primerange(x1,x2) if p%4==1]); N=len(Q); xc=math.sqrt(x1*x2); NG=16
nodd=(NMAX+1)//2
S=np.zeros(nodd,dtype=np.int32); E=np.zeros(nodd,dtype=np.int32)
SG=np.zeros((NG,nodd),dtype=np.int16); EG=np.zeros((NG,nodd),dtype=np.int16); Ng=np.zeros(NG,dtype=np.int64)
cls=np.zeros(N,dtype=np.int8)
L2=2*NMAX+1
for i,p in enumerate(Q):
    p=int(p); g=i%NG; Ng[g]+=1; cls[i]=p%8
    t=-np.ones(p,dtype=np.int8); t[0]=0; t[(np.arange(1,p,dtype=np.int64)**2)%p]=1
    full=np.tile(t,L2//p+1)[:L2]
    so=full[1:NMAX+1:2]          # (k/p), k odd
    se=full[2:L2:4]              # (2k/p), k odd  (index 2k = 2,6,10,...)
    S+=so; E+=se; SG[g]+=so; EG[g]+=se
P=np.full(NMAX+1,N,dtype=np.int16)
for p in Q: P[int(p)::int(p)]-=1
np.savez(out,S=S,E=E,P=P[1::2],SG=SG,EG=EG,Ng=Ng,cls=cls,Q=Q,xc=xc,N=N,NMAX=NMAX)
print('cell [%d,%d): N=%d (N1=%d N5=%d) xc=%.1f NMAX=%d'%(x1,x2,N,(cls==1).sum(),(cls==5).sum(),xc,NMAX))
