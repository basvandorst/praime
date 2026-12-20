import random,sys
from berl import *
def lam(f):
    if not squarefree(f): return None
    return -1 if nfactors_sqfree(f)&1 else 1
def lam_any(f):
    # Liouville for possibly nonsquarefree f via squarefree decomposition by repeated gcd with derivative
    from lib import clmul
    tot=0
    def sqrt_poly(g):
        r=0;i=0
        while g>>i:
            if (g>>i)&1: r|=1<<(i//2)
            i+=2
        return r
    def omega_par(g):
        if g==1: return 0
        d=deriv(g)
        if d==0: return 0  # g = h^2 -> even
        c=gcd(g,d)
        if c==1: return nfactors_sqfree(g)&1
        # g = c * (g/c): Omega(g)=Omega(c)+Omega(g/c)
        q=0;a=g;db=c.bit_length()
        while a.bit_length()>=db:
            s=a.bit_length()-db;q|=1<<s;a^=c<<s
        return (omega_par(c)+omega_par(q))&1
    return -1 if omega_par(f) else 1
