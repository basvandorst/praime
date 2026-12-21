import sys
from harness import *
G=np.loadtxt("zeros.txt")
def zsum(ns,T,chunk=2000):
    g=G[G<=T]; out=np.empty(len(ns))
    L=np.log(ns.astype(np.float64))
    for a in range(0,len(ns),chunk):
        out[a:a+chunk]=-np.cos(np.outer(L[a:a+chunk],g)).sum(axis=1)
    return out
def rough_candidates(a,b):
    ns=np.arange(a|1,b,2,dtype=np.int64)
    keep=np.ones(len(ns),bool)
    for q in SMALL[1:]: keep&=(ns%q!=0)
    return ns[keep]
for tag,(a,b) in (("train",TRAIN),("hold",HOLD)):
    ns=rough_candidates(a,b+2000); pr=np.array([isprime(int(n)) for n in ns])
    base=pr.mean()
    for T in (1000,3000,G[-1]):
        D=zsum(ns,T); r=np.corrcoef(D,pr)[0,1]
        order=np.argsort(D); dec=np.array_split(order,10)
        rates=[pr[d].mean() for d in dec]
        print(f"[{tag}] zeros up to {T:7.0f} ({(G<=T).sum():5d}): candidates {len(ns)} base rate {base:.3f} corr {r:+.3f} predicted {math.sqrt(T/(math.pi*a*len(ns)/(b+2000-a))):.3f} | prime rate by decile of the sum: "+" ".join(f"{x:.2f}" for x in rates))
        if T==G[-1]:
            pos={int(n):i for i,n in enumerate(ns)}
            for J in (1,5,20,60):
                def f(p,i,ps,J=J):
                    k=np.searchsorted(ns,p+1); w=slice(k,k+J)
                    return int(ns[w][np.argmax(D[w])]) if k+J<=len(ns) else None
                ps=primes_in(a,b)
                score(f"  Z{J}: best of next {J} sieved candidates [{tag}]",((int(p),f(int(p),i,ps)) for i,p in enumerate(ps)))
