import time, sys
from sympy import primerange, legendre_symbol, n_order
T0=time.time()
BOUND=1.6e17
def cands(L,pmax=10**7):
    out=[]
    for p in primerange(5,pmax):
        if pow(4,L,p)==1 and legendre_symbol(-6,p)==1:
            out.append((p,n_order(4,p)))
    return sorted(out)
found=[]
def run(L,limit):
    pl=cands(L)
    # class bitmasks
    masks={}
    for p,d in pl:
        for r in range(d):
            m=0
            for x in range(r,L,d): m|=1<<x
            masks[(p,r)]=m
    full=(1<<L)-1
    cnt=[0]
    def rec(cov,used,prod,assign):
        cnt[0]+=1
        if cnt[0]%20000==0 and time.time()-T0>limit: raise TimeoutError
        if cov==full:
            found.append((L,prod,dict(assign)));print("FOUND L",L,prod,assign,flush=True);return
        unc=~cov&full
        m=(unc&-unc).bit_length()-1
        for p,d in pl:
            if p in used: continue
            if prod*p>BOUND: break
            r=m%d
            assign[p]=r
            rec(cov|masks[(p,r)],used|{p},prod*p,assign)
            del assign[p]
    try: rec(0,frozenset(),1,{})
    except TimeoutError: print("timeout L",L,"nodes",cnt[0])
    else: print("exhausted L",L,"nodes",cnt[0],"primes",[p for p,d in pl])
for L in [60,72,120,180,240,360,420,504,630,840,1260,2520]:
    run(L,50)
    if time.time()-T0>50: break
