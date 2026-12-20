import cmath, math
from lf import *
from mob import powmod, finv
for e,m in ((6,7),(8,15),(10,3),(9,7)):
    N=(1<<e)-1; s=N//m; worst=0
    for P in primes(e)[:6]:
        log=logtable(P)
        chi=lambda x: cmath.exp(2j*math.pi*((log[x]*s)%N)/N)
        def tr(z):
            t=0; y=z
            for _ in range(e): t^=y; y=mulmod(y,y,P)
            return t
        g=sum((-1)**tr(x)*chi(x).conjugate() for x in range(1,1<<e))
        dP=0
        for i in range(1,e+1,2):
            if P>>i&1: dP^=1<<(i-1)
        dPa=pmod(dP,P)
        S=[0j]*(e-1); acc=0j
        c=[0j]*e
        for f in range(1,1<<e): c[deg(f)]+=chi(f)
        for n in range(e-1): acc+=c[n]; S[n]=acc
        for n in range(e-1):
            lhs=S[n]; rhs=2**(n+1)*chi(dPa)*S[e-2-n].conjugate()/g
            worst=max(worst,abs(lhs-rhs))
    print(e,m,"max |S_n - 2^(n+1) chi(P'(a)) conj(S_(e-2-n)) / g(conj chi)| =",worst)
