import random
from c5 import *
import nc
K=Field(2);rng=random.Random(20261221)
irr=irreducibles(K,4)
st={'C5':[0,0,0,0],'C5c':[0,0,0,0]};nL=0
while nL<20:
    d=rng.randint(6,8)
    L=[rng.randrange(4) for _ in range(d)]+[rng.randrange(1,4)]
    if len(sqrtpoly(K,deriv(L)))<2: continue
    nL+=1
    A,R,M2=setup(K,L,'R2')
    sqf=bool(deriv(R)) and len(pgcd(K,R,deriv(R)))==1
    tests=[]
    while len(tests)<20:
        k=rng.randint(5,6);P=rand_monic(K,rng,k)
        if omega(K,P)==1 and len(pgcd(K,P,R))==1: tests.append(P)
    while len(tests)<30:
        k=rng.randint(5,6);P=rand_monic(K,rng,k)
        if len(pgcd(K,P,R))==1: tests.append(P)
    vals=[(1-lam(K,compose(K,P,L)))//2 for P in tests]
    for name,M,use in (('C5',M2,True),('C5c',R,sqf)):
        if not use: continue
        s=st[name];s[0]+=1
        rows=[(vec(K,P,M),(1-lam(K,compose(K,P,L)))//2) for P in irr if len(pgcd(K,P,R))==1]
        piv=nc.solve(rows)
        if piv is None: s[3]+=1;print(name,"TRAIN INCONSISTENT",L);continue
        for P,v in zip(tests,vals):
            pr=nc.predict(piv,vec(K,P,M));s[1]+=1
            if pr is None: s[2]+=1;continue
            if pr!=v: s[3]+=1;print(name,"MISMATCH",L,P)
    print("done L",nL,flush=True)
for k,s in st.items(): print(f"{k}: L={s[0]} cases={s[1]} unpredictable={s[2]} mismatches(incl. inconsistent L)={s[3]}")
