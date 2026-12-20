import sys
from lf import *
from mob import *
def ordm2(m):
    k=1; x=2%m
    while x!=1: x=x*2%m; k+=1
    return k
e=int(sys.argv[1]); N=(1<<e)-1
ms=[m for m in divisors(N)[1:] if minlift(e,m) or m in (15,9)]
for P in primes(e):
    S=stabilizer(P)
    log=logtable(P)
    out=[]
    for m in ms:
        kk=ordm2(m)
        G=[pi for M,pi in S if len({(pi[s]-s)%kk for s in range(e)})==1]
        H=[pi for pi in G if all((pi[s]-s)%kk==0 for s in range(e))]
        th=zero_angles(P,log,m); rp=ratpairs(th)
        out.append("m%d:G%d,H%d:%s"%(m,len(G),len(H),",".join(sorted({str(r) for _,_,r in rp})) or "-"))
    print(bin(P)[2:],"|S|=%d"%len(S)," ".join(out))
