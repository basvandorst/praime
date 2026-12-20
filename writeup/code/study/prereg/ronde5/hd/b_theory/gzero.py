import sys, cmath, math
from fractions import Fraction
from lf import *
import lf
from gauss import gauss_angles
def ratq(x,tol=1e-10,qmax=1000):
    fr=Fraction(x).limit_denominator(qmax)
    return fr if abs(float(fr)-x)<tol else None
lf.ratapprox=ratq
e=int(sys.argv[1]); ms=list(map(int,sys.argv[2:]))
for m in ms:
    ks=[k for k in range(1,e) if e%k==0 and ((1<<k)-1)%m==0]
    gang=set()
    for k in ks:
        for j,(a,t) in gauss_angles(k,m).items(): gang.add(t)
    tot=withg=withp=both=0
    for P in primes(e):
        th=zero_angles(P,logtable(P),m)
        hasg=any(ratq((t-g)%1) is not None for t in th for g in gang)
        hasp=bool(lf.ratpairs(th))
        tot+=1; withg+=hasg; withp+=hasp; both+=hasg and hasp
    print(e,m,"ks",ks,"primes",tot,"gauss-type zero",withg,"rational pair",withp,"both",both)
