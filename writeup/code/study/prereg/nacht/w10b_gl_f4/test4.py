import random
from nc import *
def run(use_R2):
    rng=random.Random(20261220)
    irr_small=[f for f in range(2,1<<8) if is_irred(f)]
    tot=bad=unpred=0;nL=0
    while nL<40:
        d=rng.randint(8,12)
        L=(1<<d)|rng.getrandbits(d)
        A=sqrt_(deriv(L))
        if deg(A)<1: continue
        nL+=1
        A,R,R2=setup(L)
        M=R2 if use_R2 else R
        rows=[]
        for P in irr_small:
            v=vec(P,1,M)
            if v is None: continue
            rows.append((v,(1-lam(compose(P,L)))//2))
        piv=solve(rows)
        if piv is None: print("TRAIN INCONSISTENT",bin(L));bad+=1;continue
        tests=[]
        while len(tests)<40:
            k=rng.randint(8,11);P=(1<<k)|rng.getrandbits(k)
            if is_irred(P) and vec(P,1,M) is not None: tests.append(P)
        while len(tests)<60:
            k=rng.randint(8,11);P=(1<<k)|rng.getrandbits(k)
            if vec(P,1,M) is not None: tests.append(P)
        for P in tests:
            pr=predict(piv,vec(P,1,M));tot+=1
            if pr is None: unpred+=1;continue
            v=(1-lam(compose(P,L)))//2
            if v!=pr: bad+=1;print("MISMATCH",bin(L),bin(P))
    print(f"C4{'' if use_R2 else 'b'} ({'mod R^2' if use_R2 else 'mod R'}): L={nL} cases={tot} unpredictable={unpred} mismatches={bad}",flush=True)
run(True)
run(False)
