import sys
from lf import *
from stab import *
from collections import defaultdict
e=int(sys.argv[1]); N=(1<<e)-1
ms=[int(x) for x in sys.argv[2:]] or [m for m in divisors(N)[1:] if minlift(e,m)]
ps=primes(e)
done=set()
for P in ps:
    if P in done: continue
    O=sorted(orbit(P)); done|=set(O)
    tags=set()
    for Q in O: tags|=set(stabinfo(Q))
    row=[]
    for m in ms:
        res=[]
        for Q in O[:1] if False else O:
            log=logtable(Q); th=zero_angles(Q,log,m); rp=ratpairs(th)
            res.append(",".join(sorted({str(r) for _,_,r in rp})) or "-")
        row.append("m%d:%s"%(m,"|".join(res)))
    print(bin(O[0])[2:],len(O),"".join(sorted(tags)) or "free"," ".join(row))
    sys.stdout.flush()
