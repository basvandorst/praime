import random,sys
from c5 import *
import nc
K=Field(2)
irr=irreducibles(K,4)
rng=random.Random(99)
res={}
for trial in range(60):
    d=rng.randint(3,6)
    L=[rng.randrange(4) for _ in range(d)]+[rng.randrange(1,4)]
    A=sqrtpoly(K,deriv(L))
    if len(A)<2: continue
    for mode in ('R','R2'):
        A,R,M=setup(K,L,mode)
        rows=[]
        for P in irr:
            v=vec(K,P,M)
            if v is None: continue
            rows.append((v,(1-lam(K,compose(K,P,L)))//2))
        ok=nc.solve(rows) is not None
        Rsqf=len(pgcd(K,R,deriv(R)))==1 if deriv(R) else False
        key=(mode,Rsqf,ok);res[key]=res.get(key,0)+1
for k,v in sorted(res.items()): print("q=4 mode=%s R_squarefree=%s consistent=%s: %d"%(k+(v,)))
