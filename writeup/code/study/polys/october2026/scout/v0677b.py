import numpy as np
from math import isqrt
N=13_000_000
s=np.ones(N+1,bool); s[:2]=False
for i in range(2,isqrt(N)+1):
    if s[i]: s[i*i::i]=False
pr=np.nonzero(s)[0]
v=np.where(pr==2,1,np.where(pr%4==1,1,np.where(pr%4==3,-1,0)))
dd=np.cumsum(v)
okp=pr[np.abs(dd)<=1]; okc=pr[dd==0]
for lo,hi in ((6e5,7e5),(7e5,1.3e7)):
    m=(okp>=lo)&(okp<hi); c=(okc>=lo)&(okc<hi)
    print(lo,hi,'path-balance',m.sum(),okp[m][:1],okp[m][-1:], 'cycle-balance',c.sum(),okc[c][:3],okc[c][-1:])
