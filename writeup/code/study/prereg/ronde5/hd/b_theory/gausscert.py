import sys, cmath, math
from fractions import Fraction
from collections import Counter
from lf import *
from mob import powmod
from cert import counts, primes_1modN, root_of_unity, polygcd_deg
def frac(x,qmax=420):
    f=Fraction(x%1).limit_denominator(qmax); return f if abs(float(f)-(x%1))<1e-9 else None
e,m,k,w,c=map(int,sys.argv[1:6])
N=(1<<e)-1; s=N//m; q=1<<k
stat=Counter()
for P in primes(e):
    log=logtable(P)
    def ex(x): return ((log[x]*s)%N)//s
    def tr(z):
        t=0; y=z
        for _ in range(k): t^=y; y=mulmod(y,y,P)
        return t
    sub=[x for x in range(1,1<<e) if powmod(x,q,P)==x]
    pre={}
    for y in range(1,1<<e):
        z=powmod(y,N//(q-1),P)
        if z not in pre: pre[z]=y
    Gterms=Counter()
    for z in sub: Gterms[(ex(pre[z]), tr(z))]+=1
    Gc=sum(n*(-1)**t*cmath.exp(2j*math.pi*a/m) for (a,t),n in Gterms.items())
    th=zero_angles(P,log,m)
    zetas=[]
    for t in th:
        f=frac(w*t-cmath.phase(Gc/2**c)/(2*math.pi))
        if f is not None: zetas.append(f)
    S=counts(P,log,m)
    ok=0
    for z in zetas:
        qq=z.denominator; NN=m*qq//math.gcd(m,qq)
        good=True
        for p in primes_1modN(NN,12):
            wN=root_of_unity(NN,p)
            for j in range(1,NN):
                if math.gcd(j,NN)!=1: continue
                wj=pow(wN,j,p); zm=pow(wj,NN//m,p); zz=pow(wj,(NN//qq)*z.numerator,p)
                R=[sum(cnt*pow(zm,i,p) for i,cnt in enumerate(v))%p for v in S]
                G=sum(n*(-1)**t*pow(zm,a,p) for (a,t),n in Gterms.items())%p
                X=[pow(2,c,p)]+[0]*(w-1)+[(-zz*G)%p]
                if polygcd_deg(R,X,p)<1: good=False; break
            if not good: break
        ok+=good
    stat[(len(zetas),ok)]+=1
print("class",(e,m),"rho^%d = zeta*G/2^%d: (numeric hits, exactly certified) -> #primes"%(w,c),dict(sorted(stat.items())))
