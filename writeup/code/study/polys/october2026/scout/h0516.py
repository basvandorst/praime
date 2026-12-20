import numpy as np
from math import prod
N=10**7
s=np.ones(2*N+1,dtype=bool);s[:2]=False
for i in range(2,int((2*N)**.5)+1):
    if s[i]: s[i*i::i]=False
pi=np.cumsum(s)
res=[]
for n in range(2,N):
    d=str(n)
    if '0' in d: continue
    P=prod(int(c) for c in d)
    if P+int(pi[P])==n: res.append((n,P))
print(res)
