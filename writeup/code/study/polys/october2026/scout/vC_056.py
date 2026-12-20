import numpy as np, math
from sympy import primerange
nmax=3000
Jmax=int(math.floor(nmax**1.5))+1
P=np.array([0]+list(primerange(2,10**7)),dtype=np.int64)[:Jmax+1]
assert len(P)==Jmax+1
Q=P+1
bad=[]
for i in range(1,nmax+1):
    d=int(P[i])-1
    J=np.nonzero(Q[1:]%d==0)[0]+1
    prev=0
    for jb in J:
        if jb<=3: prev=jb; continue
        n0=max(i,int(prev),3)
        if n0<=nmax and n0**1.5<jb:
            bad.append((n0,i,int(P[i]),int(jb))); break
        prev=jb
    else:
        n0=max(i,int(prev),3)
        if n0<=nmax and n0**1.5<Jmax-1: pass
print("nmax",nmax,"Jmax",Jmax,"counterexamples (n,i,p_i,next j):",bad[:10],"count",len(bad))
