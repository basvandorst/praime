import re
from nc import *
txt=open('test4.txt').read()
bad=set(int(x,2) for x in re.findall(r'TRAIN INCONSISTENT 0b([01]+)',txt))
irr=[f for f in range(2,1<<8) if is_irred(f)]
import random
rng=random.Random(5)
stats={}
cands=list(bad)
while len(cands)<200:
    d=rng.randint(8,12);L=(1<<d)|rng.getrandbits(d)
    if deg(sqrt_(deriv(L)))>=1: cands.append(L)
for L in cands:
    A,R,R2=setup(L)
    rows=[]
    for P in irr:
        v=vec(P,1,R)
        if v is None: continue
        rows.append((v,(1-lam(compose(P,L)))//2))
    ok=solve(rows) is not None
    sqf=deg(gcd(R,deriv(R)))==0
    key=('registered-fail' if L in bad else 'fresh',sqf,ok)
    stats[key]=stats.get(key,0)+1
for k,v in sorted(stats.items()): print("set=%s R_squarefree=%s modR_consistent=%s: %d"%(k[0],k[1],k[2],v))
