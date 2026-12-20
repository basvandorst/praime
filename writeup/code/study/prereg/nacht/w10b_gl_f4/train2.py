import itertools, random
from gf import *
rng=random.Random(11)
for r in (2,3):
    K=Field(r);q=K.q
    for e in (2,3):
        tot=plus=0
        for _ in range(30 if r==2 else 12):
            L=[0]*(2**e+1)
            for i in range(e+1): L[2**i]=rng.randrange(1,q) if i in (0,e) else rng.randrange(q)
            L[0]=rng.randrange(q)
            for k in (1,2):
                for c in itertools.product(range(q),repeat=k):
                    F=list(c)+[1]
                    v=lam(K,compose(K,F,L)); tot+=1; plus+=(v==1)
        print(f"q={q} F2-linearized deg {2**e}: cases={tot} lambda=+1 in {plus}")
    K=Field(2)
    tot=plus=0
    for _ in range(10):
        L=[0]*17; L[16]=rng.randrange(1,4); L[4]=rng.randrange(4); L[1]=rng.randrange(1,4); L[0]=rng.randrange(4)
        for a in range(4):
            v=lam(K,padd(L,[a])); tot+=1; plus+=(v==1)
            v=lam(K,compose(K,[a,rng.randrange(4),1],L)); tot+=1; plus+=(v==1)
    print(f"q=4 F4-linearized deg 16: cases={tot} lambda=+1 in {plus}")
