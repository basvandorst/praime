import sys
from lf import *
from collections import defaultdict
def order_t(P):
    e=deg(P); N=(1<<e)-1; x=2; n=1
    while x!=1: x=mulmod(x,2,P); n+=1
    return n
e=int(sys.argv[1]); N=(1<<e)-1
ms=[m for m in divisors(N)[1:] if len(sys.argv)<3 or m in map(int,sys.argv[2:])]
st=defaultdict(lambda:[0,0,set()])
for P in primes(e):
    log=logtable(P); n=order_t(P)
    for m in ms:
        th=zero_angles(P,log,m); rp=ratpairs(th)
        s=st[(m,n)]; s[0]+=1
        if rp: s[1]+=1; s[2]|={str(r.denominator) for _,_,r in rp}
for k in sorted(st): print(e,"m=%d ord(t)=%d"%k, "N/ord=%d"%(N//k[1]), st[k][:2], sorted(st[k][2],key=int))
