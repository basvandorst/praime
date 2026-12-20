import sys
from lf import *
from cert import counts
from collections import Counter
M=7
def red(v):
    v=v[:]+[0]*max(0,M-len(v))
    out=[0]*M
    for i,x in enumerate(v): out[i%M]+=x
    return out
def mul(a,b):
    out=[0]*M
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): out[(i+j)%M]+=x*y
    return out
def iszero(v): return len(set(v))==1
def zeta(a):
    v=[0]*M; v[a%M]=1; return v
eta=[0,1,1,0,1,0,0]
etab=[-1-x if i==0 else -x for i,x in enumerate(eta)]
etab=[a-b for a,b in zip(red([-1]),eta)]
cands=[]
for s in (1,-1):
    for a in range(7):
        for name,base in (("eta",eta),("etabar",etab)):
            cands.append(("%s zeta7^%d %s"%("+" if s>0 else "-",a,name),[s*x for x in mul(zeta(a),base)]))
def hits(S):
    d=len(S)-1; out=[]
    for name,rho in cands:
        acc=[0]*M; pw=[1]+[0]*(M-1); pows=[pw]
        for _ in range(d): pw=mul(pw,rho); pows.append(pw)
        for n,Sn in enumerate(S):
            t=mul(Sn,pows[d-n]); acc=[x+y for x,y in zip(acc,t)]
        if iszero(acc): out.append(name)
    return out
e=int(sys.argv[1]); dist=Counter(); verbose=len(sys.argv)>2
for P in primes(e):
    S=counts(P,logtable(P),M)
    h=hits(S); dist[len(h)]+=1
    if verbose: print(bin(P)[2:],h)
print("degree",e,"m=7: number of exact zeros of the form +-zeta_7^a eta^(+-) per prime:",dict(sorted(dist.items())))
