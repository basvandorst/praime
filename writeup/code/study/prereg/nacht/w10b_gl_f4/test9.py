import random
from nc import *
rng=random.Random(20261225)
irr_small=[f for f in range(2,1<<9) if is_irred(f)]
s=[0,0,0,0];nL=0
while nL<30:
    d=rng.randint(14,20);L=(1<<d)|rng.getrandbits(d)
    if deg(sqrt_(deriv(L)))<1: continue
    nL+=1
    A,R,R2=setup(L)
    g=gcd(R,deriv(R)) if deriv(R) else R
    M=divmod2(R2,divmod2(R,g)[0])[0]
    tests=[]
    while len(tests)<20:
        k=rng.randint(9,11);P=(1<<k)|rng.getrandbits(k)
        if is_irred(P) and deg(gcd(P,R))==0: tests.append(P)
    while len(tests)<30:
        k=rng.randint(9,11);P=(1<<k)|rng.getrandbits(k)
        if deg(gcd(P,R))==0: tests.append(P)
    rows=[(vec(P,1,M),(1-lam(compose(P,L)))//2) for P in irr_small if deg(gcd(P,R))==0]
    piv=solve(rows);s[0]+=1
    if piv is None: s[3]+=1;print("TRAIN INCONSISTENT",bin(L));continue
    for P in tests:
        pr=predict(piv,vec(P,1,M));s[1]+=1
        if pr is None: s[2]+=1;continue
        if pr!=(1-lam(compose(P,L)))//2: s[3]+=1;print("MISMATCH",bin(L),bin(P))
print(f"C8 q=2 d=14..20: L={s[0]} cases={s[1]} unpredictable={s[2]} mismatches(incl. inconsistent L)={s[3]}")
