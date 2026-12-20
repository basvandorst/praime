import numpy as np, time
from math import gcd
N=1500000
t=time.time()
s=np.zeros(N+1,dtype=np.int64)
d=np.arange(1,N+1,dtype=np.int64)
for k in range(1,N+1):
    s[k::k]+=k*k*k
vals=s[1:]
order=np.argsort(vals,kind='stable')
sv=vals[order]
dup=np.nonzero(sv[1:]==sv[:-1])[0]
pairs=[]
for i in dup:
    pairs.append((int(order[i])+1,int(order[i+1])+1,int(sv[i])))
print('pairs found',len(pairs),'time',round(time.time()-t,1))
for a,b,y in pairs[:40]: print(a,b,y)
a0,b0=184926,194315
for a,b,y in pairs:
    if all(gcd(x,z)==1 for x in (a0,b0) for z in (a,b)) and (a,b)!=(a0,b0):
        print('coprime pair:',a,b,y,'-> four solutions',a0*a,a0*b,b0*a,b0*b,'y=',y*7401260364550416)
        break
