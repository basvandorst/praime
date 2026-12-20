import random
from berl import *
random.seed(11)
Ls=[(1<<6)|2,(1<<6)|6,(1<<6)|(1<<4)|2,(1<<6)|(1<<4)|6, (1<<10)|2, (1<<10)|(1<<6)|2]
for L in Ls:
    for mtop in (1,2,3,4):
        seen={};conf=0;tot=0
        random.seed(11)
        for _ in range(400):
            k=random.randint(4,18); F=(1<<k)|random.getrandbits(k)
            f=compose(F,L)
            if not squarefree(f): continue
            lam=nfactors_sqfree(f)&1
            key=(k%4,(F>>(k-mtop))&((1<<mtop)-1))
            if key in seen and seen[key]!=lam: conf+=1
            seen.setdefault(key,lam); tot+=1
        print(bin(L)[2:],'top coeffs',mtop,'tested',tot,'conflicts',conf,'keys',len(seen))
