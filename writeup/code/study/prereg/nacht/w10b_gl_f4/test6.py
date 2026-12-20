import random
from nc import *
rng=random.Random(20261222)
irr_small=[f for f in range(2,1<<8) if is_irred(f)]
st={'C4c':[0,0,0,0],'C4d':[0,0,0,0]}
nL=0
while nL<60:
    d=rng.randint(9,13);L=(1<<d)|rng.getrandbits(d)
    if deg(sqrt_(deriv(L)))<1: continue
    nL+=1
    A,R,R2=setup(L)
    g=gcd(R,deriv(R)) if deriv(R) else R
    sqf=deg(g)==0
    Md=divmod2(R2,divmod2(R,g)[0])[0]
    tests=[]
    while len(tests)<40:
        k=rng.randint(9,12);P=(1<<k)|rng.getrandbits(k)
        if is_irred(P) and deg(gcd(P,R))==0: tests.append(P)
    while len(tests)<60:
        k=rng.randint(9,12);P=(1<<k)|rng.getrandbits(k)
        if deg(gcd(P,R))==0: tests.append(P)
    vals=[(1-lam(compose(P,L)))//2 for P in tests]
    for name,M,use in (('C4c',R,sqf),('C4d',Md,True)):
        if not use: continue
        s=st[name];s[0]+=1
        rows=[(vec(P,1,M),(1-lam(compose(P,L)))//2) for P in irr_small if deg(gcd(P,R))==0]
        piv=solve(rows)
        if piv is None: s[3]+=1;print(name,"TRAIN INCONSISTENT",bin(L));continue
        for P,v in zip(tests,vals):
            pr=predict(piv,vec(P,1,M));s[1]+=1
            if pr is None: s[2]+=1;continue
            if pr!=v: s[3]+=1;print(name,"MISMATCH",bin(L),bin(P))
for k,s in st.items(): print(f"{k}: L={s[0]} cases={s[1]} unpredictable={s[2]} mismatches(incl. inconsistent L)={s[3]}")
