# Per-group column sums for the fourth-cumulant profile.
# usage: colsums4.py x1 x2 NMAX out.npz
# Primes p = 1 mod 4 in [x1,x2); 16 groups: groups 0-7 hold the class p = 1 mod 8, 8-15 the class 5 mod 8.
# For odd k <= NMAX: SG[g,k] = sum_{p in g} (k/p) (Legendre, 0 if p | k), PG[g,k] = #{p in g : p does not divide k}.
import sys, math, numpy as np
from sympy import primerange
x1=int(sys.argv[1]); x2=int(sys.argv[2]); NMAX=int(float(sys.argv[3])); out=sys.argv[4]
Q=[p for p in primerange(x1,x2) if p%4==1]; N=len(Q); xc=math.sqrt(x1*x2); NG=16
nodd=(NMAX+1)//2
SG=np.zeros((NG,nodd),dtype=np.int16); Ng=np.zeros(NG,dtype=np.int64)
ZG=np.zeros((NG,nodd),dtype=np.int16)   # zeros (p | k) per group
c1=0; c5=0
for p in Q:
    if p%8==1: g=c1%8; c1+=1
    else: g=8+c5%8; c5+=1
    Ng[g]+=1
    t=-np.ones(p,dtype=np.int8); t[0]=0; t[(np.arange(1,p,dtype=np.int64)**2)%p]=1
    full=np.tile(t,NMAX//p+2)[:NMAX+1]
    so=full[1:NMAX+1:2]
    SG[g]+=so
    # odd multiples of p: k = p, 3p, 5p, ... -> odd index (k-1)//2
    ks=np.arange(p,NMAX+1,2*p); ZG[g,(ks-1)//2]+=1
PG=(Ng[:,None]-ZG).astype(np.int16)
np.savez(out,SG=SG,PG=PG,Ng=Ng,xc=xc,N=N,NMAX=NMAX,N1=c1,N5=c5)
print('cell [%d,%d): N=%d (N1=%d N5=%d) xc=%.1f NMAX=%d'%(x1,x2,N,c1,c5,xc,NMAX))
