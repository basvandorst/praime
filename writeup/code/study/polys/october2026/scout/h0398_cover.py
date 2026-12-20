import sys
from sympy import factorint, divisors, n_order, cyclotomic_poly, isprime
from sympy.abc import x
M=int(sys.argv[1])
P=[]
for e in divisors(M):
    v=int(cyclotomic_poly(e,x).subs(x,10))
    f=factorint(v,limit=10**6)
    for p in f:
        if p in (2,5): continue
        if isprime(p) and p<10**30 and n_order(10,p)==e: P.append((p,e))
P=sorted(set(P),key=lambda t:(t[0]))
print(len(P),'primes', file=sys.stderr)
unc={(c,k) for c in range(1,10) for k in range(M)}
choice={}
def cells(p,e,b):
    s=set()
    for k in range(M):
        r=(-b*pow(10,-k,p))%p
        for c in range(r,10,p):
            if c>=1: s.add((c,k))
    return s
order=sorted(P,key=lambda t:t[1])
improved=True
used=set()
while unc:
    best=None
    for p,e in order:
        if p in used: continue
        for c0 in range(1,10):
            for k0 in range(e):
                b=(-c0*pow(10,k0,p))%p
                if (b+9)%p==0: continue
                n=len(cells(p,e,b)&unc)
                if best is None or n*1.0/len(str(p))>best[0]: best=(n*1.0/len(str(p)),p,e,b)
    if best is None or best[0]==0: break
    _,p,e,b=best; used.add(p); choice[p]=b; unc-=cells(p,e,b)
print('uncovered',len(unc),'of',9*M, file=sys.stderr)
import json; json.dump({str(k):v for k,v in choice.items()},open("h0398_cover.json","w"))
import math
print('digits of prod',len(str(math.prod(choice))), file=sys.stderr)
