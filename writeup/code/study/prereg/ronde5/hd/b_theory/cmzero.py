import sys, cmath, math
from fractions import Fraction
from lf import *
from mob import powmod
def frac(x): 
    f=Fraction(x%1).limit_denominator(200); return f if abs(float(f)-(x%1))<1e-8 else None
e=int(sys.argv[1]); m=int(sys.argv[2]); k=int(sys.argv[3])
N=(1<<e)-1; s=N//m
for P in primes(e):
    log=logtable(P)
    chi=lambda x: cmath.exp(2j*math.pi*((log[x]*s)%N)/N)
    ang=lambda x: Fraction(((log[x]*s)%N)//s, m)
    th=zero_angles(P,log,m)
    q=1<<k; sub=[x for x in range(1,1<<e) if powmod(x,q,P)==x]
    r=e//k
    def tr(z):
        t=0; y=z
        for _ in range(k): t^=y; y=mulmod(y,y,P)
        return t
    def chip(z):
        y=z
        return None
    g=0
    # chi'(N y)=chi(y) for y in F_q? N(y)=y^r ; chi'(z)=chi(z^{r^{-1} mod (q-1)})
    rinv=pow(r,-1,q-1) if math.gcd(r,q-1)==1 else None
    for z in sub:
        g+=(-1)**tr(z)*chi(powmod(z,rinv,P))
    ga=(cmath.phase(g)/(2*math.pi))%1
    rel=[frac(t-ga) for t in th]; relc=[frac(t+ga) for t in th]
    dP=0
    for i in range(1,e+1,2):
        if P>>i&1: dP^=1<<(i-1)
    dPa=pmod(dP,P)
    print(bin(P)[2:],"|g|=%.3f"%abs(g),"zeros/g:",[str(x) for x in rel if x is not None],"zeros/gbar:",[str(x) for x in relc if x is not None],
          "chi(t)=%s chi(t+1)=%s chi(P'(a))=%s"%(ang(2),ang(3),ang(dPa)))
