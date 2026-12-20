from lib import *
from pgl import G,act,fixed_space,span
for n in range(14,23):
    L=load('L',n); M=1<<n
    cand=set()
    for nm,g in G.items(): cand|=span(fixed_space(n,g))
    cand.discard(0)
    acc={}
    for h in cand:
        stab='+'.join(nm for nm,g in G.items() if act(h,n,g)==h)
        z2=L[h]*L[h]/2**(n+1); e=acc.setdefault(stab,[0,0.0]); e[0]+=1; e[1]+=z2
    gen=sum(L[h]*L[h] for h in range(1,M))/(M-1)/2**(n+1)
    print(n,'generic',round(gen,3),' '.join(f'{k}:{v[1]/v[0]:.3f}({v[0]})' for k,v in sorted(acc.items())))
