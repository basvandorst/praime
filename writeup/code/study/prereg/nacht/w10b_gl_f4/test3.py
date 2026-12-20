import random
from gf import *
def randAdd(K,rng,e,f4lin=False):
    L=[0]*(2**e+1)
    for i in range(e+1):
        L[2**i]=rng.randrange(K.q)
    L[1]=rng.randrange(1,K.q);L[2**e]=rng.randrange(1,K.q);L[0]=rng.randrange(K.q)
    if f4lin: L[2]=0;L[8]=0
    return L
rng=random.Random(20261219)
for r,e,nL,nF,kmax in ((2,3,15,20,6),(2,4,15,10,3),(3,3,10,10,5)):
    K=Field(r);tot=neg=0
    for j in range(nL):
        L=randAdd(K,rng,e,f4lin=(r==2 and e==4 and j<5))
        for _ in range(nF):
            k=rng.randint(1,kmax);F=rand_monic(K,rng,k)
            v=lam(K,compose(K,F,L));tot+=1
            if v!=1: neg+=1;print("NEG",K.q,L,F)
    print(f"C3 q={K.q} e={e} deg L={2**e}: cases={tot} lambda=-1 count={neg}",flush=True)
