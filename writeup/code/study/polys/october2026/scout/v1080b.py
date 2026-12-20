import numpy as np, time
from math import gcd
from sympy import factorint
N=6_000_000
t=time.time()
s=np.zeros(N+1,dtype=np.uint64)
for k in range(1,N+1):
    s[k::k]+=np.uint64(k*k*k & 0xFFFFFFFFFFFFFFFF)
vals=s[1:]
order=np.argsort(vals,kind='stable')
sv=vals[order]
dup=np.nonzero(sv[1:]==sv[:-1])[0]
def sig3(n):
    r=1
    for p,e in factorint(n).items(): r*=sum(p**(3*i) for i in range(e+1))
    return r
pairs=[]
for i in dup:
    a,b=int(order[i])+1,int(order[i+1])+1
    if sig3(a)==sig3(b): pairs.append((a,b))
print('time',round(time.time()-t,1),'pairs',len(pairs))
prim=[(a,b) for a,b in pairs if all(not(a%c==0 and b%d==0 and a//c==b//d) for c,d in pairs if (c,d)!=(a,b) and c<a)]
for a,b in prim: print('primitive',a,b,factorint(a),factorint(b),sig3(a))
for i in range(len(prim)):
    for j in range(i+1,len(prim)):
        a,b=prim[i];c,d=prim[j]
        g=[gcd(x,z) for x in (a,b) for z in (c,d)]
        print('pair',i,j,'gcds ac ad bc bd',g, 'y=',sig3(a)*sig3(c) if all(x==1 for x in g) else '')
