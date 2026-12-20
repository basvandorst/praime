from functools import lru_cache
from itertools import product
from fractions import Fraction as F
from np import params

def classes(m,q,d):
    p,r=params(q)
    c=[0]*r
    for e in range(r*d):
        c[e%r]+=(m//p**e)%p
    return tuple(c)

@lru_cache(None)
def mintypes(q,cmax):
    p,r=params(q)
    w=[p**i for i in range(r)]
    ts=[]
    for t in product(*[range(x+1) for x in cmax]):
        s=sum(a*b for a,b in zip(t,w))
        if s==0 or s%(q-1): continue
        ts.append(t)
    def sub(a,b): return all(x<=y for x,y in zip(a,b)) and a!=b
    return tuple(t for t in ts if not any(sub(u,t) for u in ts))

@lru_cache(None)
def pack(q,c):
    best=0
    for t in mintypes(q,c):
        if all(x<=y for x,y in zip(t,c)):
            best=max(best,1+pack(q,tuple(y-x for x,y in zip(t,c))))
    return best

def Gg(m,q,d):
    return pack(q,classes(m,q,d))
