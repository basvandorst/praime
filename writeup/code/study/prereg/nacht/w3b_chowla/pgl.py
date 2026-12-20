from lib import *
import math,sys,itertools
from collections import defaultdict
def pw(p,e):
    r=1
    for _ in range(e): r=clmul(r,p)
    return r
def act(h,n,g):
    a,b,c,d=g
    num=(a and 2 or 0)^(b and 1 or 0); den=(c and 2 or 0)^(d and 1 or 0)
    r=0
    for i in range(n+1):
        if h>>i&1: r^=clmul(pw(num,i),pw(den,n-i))
    return r
G={'sigma':(1,1,0,1),'rho':(0,1,1,0),'tau':(1,0,1,1),'c3a':(0,1,1,1),'c3b':(1,1,1,0)}
PT={'sigma':None,'rho':0,'tau':1,'c3a':None,'c3b':None}
def pre_inf(g):
    a,b,c,d=g
    if c==0: return None
    return 0 if d==0 else 1
def fixed_space(n,g):
    vecs=[act(1<<i,n,g)^(1<<i) for i in range(n)]
    sol=[]
    # brute force over kernel via gaussian elimination
    rows=[(vecs[i],1<<i) for i in range(n)]
    basis=[]; piv={}
    kern=[]
    for v,tag in rows:
        for p,(pv,pt) in piv.items():
            if v>>p&1: v^=pv; tag^=pt
        if v==0: kern.append(tag)
        else:
            p=v.bit_length()-1
            for q in list(piv):
                pv,pt=piv[q]
                if pv>>p&1: piv[q]=(pv^v,pt^tag)
            piv[p]=(v,tag)
    return kern
def span(basis):
    out={0}
    for b in basis: out|={x^b for x in out}
    return out
def frac(h,p):
    P=2 if p==0 else 3
    v=0;x=h
    while x and pmod(x,P)==0:
        v+=1
        q=0;a=x;db=P.bit_length()
        while a and a.bit_length()>=db:
            s=a.bit_length()-db;q|=1<<s;a^=P<<s
        x=q
        if v>=2: break
    return 1.0 if v==1 else 2/3
if __name__=='__main__':
    for n in range(12,23):
        C=load('C',n);S=load('S',n);M=1<<n
        cand=set()
        for nm,g in G.items(): cand|=span(fixed_space(n,g))
        cand.discard(0)
        grp=defaultdict(lambda:[0,0.0,0.0])
        for h in cand:
            stab=tuple(nm for nm,g in G.items() if act(h,n,g)==h)
            m=1.0
            for nm in stab:
                p=pre_inf(G[nm]); m+= 1.0 if p is None else frac(h,p)
            z2=C[h]*C[h]/(2*S[h]); e=grp[stab]; e[0]+=1; e[1]+=z2; e[2]+=m
        print(n,' | '.join(f"{'+'.join(k)}: K={v[0]} z2={v[1]/v[0]:.3f} m={v[2]/v[0]:.3f}" for k,v in sorted(grp.items())))
