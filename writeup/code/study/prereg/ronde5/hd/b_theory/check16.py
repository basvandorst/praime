import sys, cmath, math, random
from fractions import Fraction
from collections import Counter
from lf import *
import lf
from mob import powmod
lf.ratapprox=lambda x,tol=1e-10,qmax=1000: (lambda f: f if abs(float(f)-x)<tol else None)(Fraction(x).limit_denominator(qmax))
def frac(x,qmax=420):
    f=Fraction(x%1).limit_denominator(qmax); return f if abs(float(f)-(x%1))<1e-9 else None
def isirr(f):
    e=deg(f)
    x=2
    for i in range(1,e//2+1):
        x=mulmod(x,x,f)
        g=x^2; a,b=f,g
        while b: a,b=b,pmod(a,b)
        if a!=1: return False
    return True
e,m,k,w,c,count,seed=map(int,sys.argv[1:8])
random.seed(seed)
N=(1<<e)-1; s=N//m; q=1<<k
C=Counter(); dens=Counter()
done=0
while done<count:
    P=random.randrange(1<<e,2<<e)|1
    if not isirr(P): continue
    done+=1
    log=logtable(P)
    chi=lambda x: cmath.exp(2j*math.pi*((log[x]*s)%N)/N)
    th=zero_angles(P,log,m)
    gq=powmod(2,(N//(q-1)),P)
    sub=[1]; y=powmod(log and 2,1,P)
    sub=[x for x in [powmod(gen,i,P) for gen in [next(g for g in range(2,1<<e) if len({powmod(g,j,P) for j in range(1)})>0)] for i in range(0)]]
    g0=next(x for x in log if log[x]==1)
    h=powmod(g0,N//(q-1),P)
    sub=[]; z=1
    for i in range(q-1): sub.append((z,i)); z=mulmod(z,h,P)
    def tr(z):
        t=0; y=z
        for _ in range(k): t^=y; y=mulmod(y,y,P)
        return t
    G=sum((-1)**tr(z)*chi(powmod(g0,i,P)) for z,i in sub)
    ng=sum(1 for t in th if frac(w*t-cmath.phase(G/2**c)/(2*math.pi)) is not None)
    rp=lf.ratpairs(th)
    C[(ng,bool(rp))]+=1
    for _,_,x in rp: dens[x.denominator]+=1
    print(bin(P)[2:],ng,[str(x) for _,_,x in rp]); sys.stdout.flush()
print("class",(e,m),"random primes",count,"(#Gauss-type zeros, has pair):",dict(sorted(C.items())),"dens",dict(dens))
