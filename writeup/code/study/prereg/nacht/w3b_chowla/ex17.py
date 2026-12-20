from lib import *
import math
from collections import defaultdict
ODD=0xAAAAAAAAAAAA; EVEN=0x555555555555
for n in range(16,23):
    C=load('C',n);S=load('S',n);M=1<<n
    g=defaultdict(lambda:[0,0.0]); ge=defaultdict(lambda:[0,0.0])
    for h in range(1<<(n//2+1),M):
        if subst1(h)==h: continue
        z2=C[h]*C[h]/(2*S[h])
        k=min(wt(h&ODD),4); e=g[k]; e[0]+=1; e[1]+=z2
        k2=min(wt(h&EVEN),4); e=ge[k2]; e[0]+=1; e[1]+=z2
    print(n,'by #odd terms:',' '.join(f'{k}:{v[1]/v[0]:.3f}({v[0]})' for k,v in sorted(g.items())),'| by #even terms:',' '.join(f'{k}:{v[1]/v[0]:.3f}({v[0]})' for k,v in sorted(ge.items())))
