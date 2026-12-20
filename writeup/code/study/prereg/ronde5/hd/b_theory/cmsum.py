import sys, cmath, math
from fractions import Fraction
from collections import Counter
from lf import *
import lf
from mob import powmod
def frac(x,qmax=200):
    f=Fraction(x%1).limit_denominator(qmax); return f if abs(float(f)-(x%1))<1e-9 else None
lf.ratapprox=lambda x,tol=1e-10,qmax=1000: (lambda f: f if abs(float(f)-x)<tol else None)(Fraction(x).limit_denominator(qmax))
e=int(sys.argv[1]); m=int(sys.argv[2]); k=int(sys.argv[3]); powr=int(sys.argv[4]) if len(sys.argv)>4 else 1
N=(1<<e)-1; s=N//m; r=e//k; q=1<<k
C=Counter(); dens=Counter()
for P in primes(e):
    log=logtable(P)
    chi=lambda x: cmath.exp(2j*math.pi*((log[x]*s)%N)/N)
    th=zero_angles(P,log,m)
    sub=[x for x in range(1,1<<e) if powmod(x,q,P)==x]
    def tr(z):
        t=0; y=z
        for _ in range(k): t^=y; y=mulmod(y,y,P)
        return t
    pre={}
    for y in range(1,1<<e):
        z=powmod(y,N//(q-1),P)
        if z not in pre: pre[z]=y
    g=sum((-1)**tr(z)*chi(pre[z]) for z in sub)
    ga=(cmath.phase(g)/(2*math.pi))%1
    ng=sum(1 for t in th if frac(powr*t-ga) is not None)
    ngb=sum(1 for t in th if frac(powr*t+ga) is not None)
    rp=lf.ratpairs(th)
    C[(ng,ngb,bool(rp))]+=1
    for _,_,x in rp: dens[x.denominator]+=1
print(e,m,"k=%d"%k,"(#zeros rho^%d ~ zeta*g, #~zeta*gbar, has pair): count"%powr,dict(sorted(C.items())),"dens",dict(dens))
