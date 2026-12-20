import sys
from lf import *
from collections import defaultdict
for e in map(int,sys.argv[1:]):
    N=(1<<e)-1
    stats=defaultdict(lambda:[0,0,defaultdict(int)])
    for P in primes(e):
        log=logtable(P)
        for m in divisors(N)[1:]:
            th=zero_angles(P,log,m)
            rp=ratpairs(th)
            s=stats[m]; s[0]+=1
            if rp: s[1]+=1
            for _,_,r in rp: s[2][r.denominator]+=1
    for m in sorted(stats):
        s=stats[m]
        print(e,m,"k=%s"%minlift(e,m),"primes %d with_pairs %d"%(s[0],s[1]),dict(sorted(s[2].items())))
    sys.stdout.flush()
