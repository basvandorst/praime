import sys,array,math
from lib import *
from pgl import G,act,fixed_space,span,pre_inf,frac
def zload(n,d='zt'):
    a=array.array('h'); a.frombytes(open(f'{d}/Cz_{n}.bin','rb').read()); return a
for n in map(int,sys.argv[1].split(',')):
    Z=zload(n); M=1<<n
    cand=set()
    for nm,g in G.items(): cand|=span(fixed_space(n,g))
    cand.discard(0)
    acc={}
    for h in cand:
        stab=tuple(nm for nm,g in G.items() if act(h,n,g)==h)
        m=1.0
        for nm in stab:
            p=pre_inf(G[nm]); m+= 1.0 if p is None else frac(h,p)
        key='+'.join(stab); z=Z[h]/4096.0
        e=acc.setdefault(key,[0,0.0,0.0]); e[0]+=1; e[1]+=z*z; e[2]+=m
    for k,v in sorted(acc.items()): print(f'n={n} S1 class={k} K={v[0]} meanz2={v[1]/v[0]:.4f} meanm={v[2]/v[0]:.4f} ratio={v[1]/v[2]:.4f}')
    sq=[0,0.0]
    for g in range(1,1<<((n+1)//2)):
        h=0;i=0;x=g
        while x:
            if x&1: h|=1<<(2*i)
            x>>=1;i+=1
        if h>=M or deg(h)<n//2+1 or h in cand: continue
        z=Z[h]/4096.0; sq[0]+=1; sq[1]+=z*z
    print(f'n={n} S2 squares K={sq[0]} meanz2={sq[1]/sq[0]:.4f}')
