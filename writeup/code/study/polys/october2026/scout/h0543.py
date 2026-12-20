import numpy as np, gmpy2
from sympy import primerange
X=10**13
P=np.array(list(primerange(2,int(X**.5)+2)),dtype=np.int64)
Q2=np.concatenate([[0],np.cumsum(P*P)])
pc=[int(p) for p in P if p**3<=X]
S=set()
for i in range(len(pc)):
    s=pc[i]**3
    for j in range(i+1,len(pc)):
        s+=pc[j]**3
        if s>X: break
        if gmpy2.is_prime(s): S.add(s)
S=np.array(sorted(S),dtype=np.int64)
found=[]
L=2
while True:
    D=Q2[L:]-Q2[:-L]
    if D[0]>X: break
    idx=np.searchsorted(D,S)
    ok=idx<len(D)
    m=np.zeros(len(S),bool); m[ok]=D[idx[ok]]==S[ok]
    for k in np.nonzero(m)[0]: found.append((int(S[k]),L,int(P[idx[k]])))
    L+=1
found.sort(); print(len(S), found[:20])
