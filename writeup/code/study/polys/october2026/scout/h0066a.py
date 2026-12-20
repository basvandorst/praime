import gmpy2, random, math, sys
from sympy import factorint
S=int(sys.argv[1]); W=int(sys.argv[2]); NP=int(sys.argv[3]); random.seed(int(sys.argv[4]))
sop=[0,0]+[sum(p*e for p,e in factorint(s).items()) for s in range(2,S+1)]
best=(0,None)
for trial in range(NP):
    P=int(gmpy2.next_prime(random.randrange(10**23,2*10**24)))
    beam=[(P,)]  # path from P backward
    allpaths=[]
    while beam:
        nxt={}
        for path in beam:
            T=path[-1]
            for s in range(2,S+1):
                r=T-sop[s]
                if r<=0 or r%(s+1): continue
                q=r//(s+1)
                if q<2 or not gmpy2.is_prime(q): continue
                C=s*q
                if C not in nxt: nxt[C]=path+(C,)
        if not nxt: break
        beam=[nxt[c] for c in sorted(nxt)[:W]]
        for path in beam:
            L=len(path)-1
            rg=(P/path[-1])/L
            if rg>best[0]: best=(rg,path)
print(best[0], len(best[1])-1, best[1][-1], best[1][0])
open('/tmp/prime/scout/h0066_best.txt','w').write(repr(best))
