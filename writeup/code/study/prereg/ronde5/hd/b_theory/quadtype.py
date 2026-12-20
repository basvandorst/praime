import sys, cmath, math
from fractions import Fraction
from lf import *
import lf
from collections import Counter, defaultdict
def ratq(x,tol=1e-10,qmax=1000):
    fr=Fraction(x).limit_denominator(qmax)
    return fr if abs(float(fr)-x)<tol else None
lf.ratapprox=ratq
def sqfree(n):
    s=1 if n>0 else -1; n=abs(n); r=1
    for d in range(2,1000):
        while n%(d*d)==0: n//=d*d
        if n%d==0: r*=d; n//=d
    return s*r*n if n<10**6 else "big"
def quadw(t,wmax=42):
    for w in range(1,wmax+1):
        a=2*2**(w/2)*math.cos(2*math.pi*w*t)
        if abs(a-round(a))<1e-4:
            A=round(a); D=A*A-4*2**w
            return w,(sqfree(D) if D else 0)
    return None
e=int(sys.argv[1])
ms=[int(x) for x in sys.argv[2:]]
for m in ms:
    stat=Counter(); fields=defaultdict(Counter)
    for P in primes(e):
        th=zero_angles(P,logtable(P),m); rp=lf.ratpairs(th)
        inpair={i for i,j,_ in rp}|{j for i,j,_ in rp}
        for i,t in enumerate(th):
            q=quadw(t)
            key=("pair" if i in inpair else "lone", "quad" if q else "nonquad")
            stat[key]+=1
            if q: fields[key[0]][q[1]]+=1
    print(e,m,dict(stat),{k:dict(v) for k,v in fields.items()})
