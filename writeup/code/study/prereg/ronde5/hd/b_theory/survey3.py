import sys
from lf import *
from collections import defaultdict
import lf
def ratapprox2(x,tol=1e-11,qmax=1000):
    fr=Fraction(x).limit_denominator(qmax)
    return fr if abs(float(fr)-x)<tol else None
lf.ratapprox=ratapprox2
e=int(sys.argv[1]); N=(1<<e)-1
ms=[int(x) for x in sys.argv[2:]] or divisors(N)[1:]
st=defaultdict(lambda:[0,0,defaultdict(int),defaultdict(int)])
for P in primes(e):
    log=logtable(P)
    for m in ms:
        th=zero_angles(P,log,m); rp=lf.ratpairs(th)
        s=st[m]; s[0]+=1
        if rp:
            s[1]+=1
            s[2][tuple(sorted({r.denominator for _,_,r in rp}))]+=1
            s[3][len(rp)]+=1
for m in ms:
    s=st[m]
    if s[1] or minlift(e,m): print(e,m,"k=%s"%minlift(e,m),"%d/%d"%(s[1],s[0]),dict(s[2]),"npairs:",dict(s[3]))
