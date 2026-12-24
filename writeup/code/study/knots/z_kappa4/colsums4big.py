# Per-group column sums at the four-prime scale: random odd k in [lam_lo, lam_hi] * xc^2 (log-uniform),
# with no square factor p^2 for p <= 1000 (approximately squarefree; the missing fraction is ~ 1e-4).
# usage: colsums4big.py x1 x2 nk seed out.npz
import sys, math, numpy as np
from sympy import primerange
x1=int(sys.argv[1]); x2=int(sys.argv[2]); nk=int(sys.argv[3]); seed=int(sys.argv[4]); out=sys.argv[5]
rng=np.random.default_rng(seed)
Q=[p for p in primerange(x1,x2) if p%4==1]; N=len(Q); xc=math.sqrt(x1*x2); NG=16
lo=0.5*xc*xc; hi=4.0*xc*xc
k=np.exp(rng.uniform(math.log(lo),math.log(hi),size=int(nk*1.6))).astype(np.int64)
k|=1
small=np.array(list(primerange(2,1000)),dtype=np.int64)
ok=np.ones(len(k),dtype=bool)
for q in small: ok&=(k%(q*q)!=0)
k=np.unique(k[ok]); k=np.sort(rng.choice(k,size=min(nk,len(k)),replace=False)); nk=len(k)
SG=np.zeros((NG,nk),dtype=np.int16); ZG=np.zeros((NG,nk),dtype=np.int16); Ng=np.zeros(NG,dtype=np.int64)
c1=0; c5=0
for p in Q:
    if p%8==1: g=c1%8; c1+=1
    else: g=8+c5%8; c5+=1
    Ng[g]+=1
    t=-np.ones(p,dtype=np.int8); t[0]=0; t[(np.arange(1,p,dtype=np.int64)**2)%p]=1
    r=k%p; v=t[r]; SG[g]+=v; ZG[g]+=(r==0)
PG=(Ng[:,None]-ZG).astype(np.int16)
np.savez(out,SG=SG,PG=PG,Ng=Ng,xc=xc,N=N,k=k,N1=c1,N5=c5)
print('cell [%d,%d): N=%d nk=%d lam4 in [%.2f,%.2f]'%(x1,x2,N,nk,k.min()/xc**2,k.max()/xc**2))
