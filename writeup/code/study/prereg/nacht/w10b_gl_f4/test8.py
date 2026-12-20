import random
from c5 import *
import nc
K=Field(3);rng=random.Random(20261224)
irr=irreducibles(K,3)
s=[0,0,0,0];nL=0
while nL<12:
    d=rng.randint(5,6)
    L=[rng.randrange(8) for _ in range(d)]+[rng.randrange(1,8)]
    if len(sqrtpoly(K,deriv(L)))<2: continue
    nL+=1
    A,R,M=setup(K,L,'R2rad')
    tests=[]
    while len(tests)<15:
        P=rand_monic(K,rng,4)
        if omega(K,P)==1 and len(pgcd(K,P,R))==1: tests.append(P)
    while len(tests)<20:
        P=rand_monic(K,rng,rng.randint(4,5))
        if len(pgcd(K,P,R))==1: tests.append(P)
    rows=[(vec(K,P,M),(1-lam(K,compose(K,P,L)))//2) for P in irr if len(pgcd(K,P,R))==1]
    piv=nc.solve(rows);s[0]+=1
    if piv is None: s[3]+=1;print("TRAIN INCONSISTENT",L);continue
    for P in tests:
        pr=nc.predict(piv,vec(K,P,M));s[1]+=1
        if pr is None: s[2]+=1;continue
        if pr!=(1-lam(K,compose(K,P,L)))//2: s[3]+=1;print("MISMATCH",L,P)
print(f"C7 q=8: L={s[0]} cases={s[1]} unpredictable={s[2]} mismatches(incl. inconsistent L)={s[3]}")
