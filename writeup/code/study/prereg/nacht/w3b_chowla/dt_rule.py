import random
from berl import *
Ls=[(1<<6)|2,(1<<6)|6,(1<<6)|(1<<4)|2,(1<<6)|(1<<4)|6,(1<<10)|2,(1<<10)|(1<<6)|2,(1<<4)|(1<<2)|2,(1<<4)|2,(1<<8)|2,(1<<8)|(1<<6)|2, (1<<12)|2, (1<<14)|2, 0b110, 0b111]
for L in Ls:
    random.seed(12); tab={}
    for _ in range(300):
        k=random.randint(3,16); F=(1<<k)|random.getrandbits(k)
        f=compose(F,L)
        if not squarefree(f): continue
        lam=nfactors_sqfree(f)&1
        tab.setdefault((k%4,(F>>(k-1))&1),set()).add(lam)
    print(bin(L)[2:],'deg',L.bit_length()-1,' '.join(f'k%4={a},F[k-1]={b}:{sorted(v)}' for (a,b),v in sorted(tab.items())))
