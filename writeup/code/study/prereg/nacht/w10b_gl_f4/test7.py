import random
from gf import *
K=Field(2);rng=random.Random(20261223)
tot=bad=0
for _ in range(10):
    d=rng.choice((14,16))
    L=[0 if (i%2==1 and i>=3) else rng.randrange(4) for i in range(d+1)];L[d]=rng.randrange(1,4);L[1]=rng.randrange(1,4)
    lamL=[lam(K,padd(L,[a])) for a in range(4)]
    for _ in range(8):
        k=rng.randint(1,6);F=rand_monic(K,rng,k)
        v=lam(K,compose(K,F,L));tot+=1
        if v!=lamL[0]**(k+1)*lamL[F[k-1]]: bad+=1;print("MISMATCH",L,F)
print(f"C6a q=4 d in 14,16: cases={tot} mismatches={bad}",flush=True)
tot=bad=0;neg=0
for _ in range(10):
    L=[rng.randrange(4),rng.randrange(1,4),rng.randrange(4),0,rng.randrange(1,4)]
    lamL=[lam(K,padd(L,[a])) for a in range(4)]
    for _ in range(20):
        k=rng.randint(1,8);F=rand_monic(K,rng,k)
        v=lam(K,compose(K,F,L));tot+=1;neg+=(v==-1)
        if v!=lamL[0]**(k+1)*lamL[F[k-1]]: bad+=1;print("MISMATCH",L,F)
print(f"C6b q=4 additive deg 4: cases={tot} mismatches={bad} (lambda=-1 in {neg})")
