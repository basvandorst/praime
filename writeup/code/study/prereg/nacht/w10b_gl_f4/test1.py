import random
from gf import *
def randL(K,rng,d):
    L=[0]*(d+1)
    for i in range(d+1):
        if i%2==1 and i>=3: continue
        L[i]=rng.randrange(K.q)
    L[d]=rng.randrange(1,K.q); L[1]=rng.randrange(1,K.q)
    return L
def run(r,seed,ds,nL,nF,cap):
    K=Field(r);q=K.q;rng=random.Random(seed)
    tot=bad=0;charok=0;Ls=0;maxdeg=0
    for d in ds:
        for _ in range(nL):
            L=randL(K,rng,d);Ls+=1
            lamL=[lam(K,padd(L,[a])) for a in range(q)]
            ch=[lamL[0]*lamL[a] for a in range(q)]
            if all(ch[a^b]==ch[a]*ch[b] for a in range(q) for b in range(q)): charok+=1
            for _ in range(nF):
                k=rng.randint(1,max(1,cap//d))
                F=rand_monic(K,rng,k)
                v=lam(K,compose(K,F,L));tot+=1;maxdeg=max(maxdeg,k*d)
                pred=lamL[0]**(k+1)*lamL[F[k-1]]
                if v!=pred:
                    bad+=1;print("MISMATCH",q,L,F,v,pred)
    print(f"C1 q={q}: L={Ls} cases={tot} mismatches={bad} max deg F(L)={maxdeg}")
    print(f"C2 q={q}: character property holds for {charok}/{Ls} L",flush=True)
run(2,20261217,(6,8,10,12),10,30,60)
run(3,20261218,(6,8),10,20,40)
