from lib import *
from pgl import G,act,fixed_space,span
import math
for n in (18,19,20,21,22):
    C=load('C',n);S=load('S',n);L=load('L',n)
    cand=span(fixed_space(n,G['sigma'])); cand.discard(0)
    hs=[h for h in cand if all(act(h,n,g)!=h for nm,g in G.items() if nm!='sigma')]
    b={}
    for h in hs:
        k='hi' if deg(h)>=n-4 else ('mid' if deg(h)>n//2 else 'lo')
        e=b.setdefault(k,[0,0.0,0.0,[]]); z2=C[h]**2/(2*S[h]); e[0]+=1; e[1]+=z2; e[2]+=L[h]**2/2**(n+1); e[3].append(z2)
    print(n,' '.join(f'{k}: K={v[0]} z2={v[1]/v[0]:.3f} Lz2={v[2]/v[0]:.3f} median(z2/2)={sorted(v[3])[len(v[3])//2]/2:.3f}' for k,v in sorted(b.items())))
