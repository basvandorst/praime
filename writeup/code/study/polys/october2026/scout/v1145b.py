import sys, time, math
from sympy import primerange, legendre_symbol, n_order
from gmpy2 import mpz, is_prime, invert
T0=time.time()
def primes_for(L, bound=2000000):
    out=[]
    for p in primerange(5,bound):
        if pow(4,L,p)!=1: continue
        if legendre_symbol(-6,p)!=1: continue
        d=n_order(4,p)
        out.append((p,d))
    return out
best={'prod':None,'sol':None,'L':None}
def search(L,plist):
    # DFS: cover residues 0..L-1
    plist=sorted(plist,key=lambda x:x[0])
    sys.setrecursionlimit(10000)
    def rec(uncov,used,prod,assign):
        if time.time()-T0>45: return
        if best['prod'] is not None and prod>=best['prod']: return
        if not uncov:
            best['prod']=prod;best['sol']=dict(assign);best['L']=L
            print("L",L,"prod",prod,assign,flush=True);return
        m=min(uncov)
        for p,d in plist:
            if p in used: continue
            if best['prod'] is not None and prod*p>=best['prod']: break
            r=m%d
            newcov={x for x in uncov if x%d==r}
            assign[p]=r
            rec(uncov-newcov,used|{p},prod*p,assign)
            del assign[p]
    rec(frozenset(range(L)),frozenset(),1,{})
for L in [12,24,36,48,60,72,84,90,96,120,144,180,240,360]:
    pl=primes_for(L)
    print("L",L,"primes",[(p,d) for p,d in pl if p<10**6][:20],flush=True)
    search(L,pl)
    if time.time()-T0>45: break
print("BEST",best)
