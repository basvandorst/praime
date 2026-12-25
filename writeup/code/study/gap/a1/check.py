# independent recomputation: plain integers, sympy, no numpy, no lib.py
from sympy import nextprime, primerange, isprime
from fractions import Fraction
import math
SM=list(primerange(2,32)); BIG=list(primerange(3,200000))
def run(a,b,step,z):
    c=1.0
    for l in BIG:
        if l>z: c*=1-1/(l-1)**2
    m=1.0
    for l in SM:
        if l<=z: m*=l/(l-1)
    ps=[]; p=nextprime(a-1)
    while p<b: ps.append(p); p=nextprime(p)
    ll=0;hit=0;n=0
    for p in ps[::step]:
        g=nextprime(p)-p; L=math.log(p)
        surv=1.0; best=(0,0); pt=None
        for d in range(2,g+400,2):
            if any((p+d)%l==0 for l in SM if l<=z): continue
            f=1.0
            for l in primerange(max(z,2)+1,d+1):
                if d%l==0: f*=(l-1)/(l-2)
            q=min(m*c*f/L,0.999); P=q*surv; surv*=1-q
            if P>best[0]: best=(P,d)
            if d==g: pt=P
        ll-=math.log2(pt); hit+=(best[1]==g); n+=1
    print('cell',a,b,'step',step,'z',z,'n',n,'LL %.4f hit %.4f'%(ll/n,hit/n))
run(5000000,5200000,1,7); run(5000000,5200000,1,31)
run(10**9,10**9+2*10**6,20,7); run(10**9,10**9+2*10**6,20,31)
